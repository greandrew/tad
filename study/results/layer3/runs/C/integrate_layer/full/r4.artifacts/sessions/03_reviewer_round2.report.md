## Review: integrate_layer_adj — REJECT

The adjoint body itself is a clean, exact mirror of the forward. It is rejected because the test fails in case J: the outer badfunc-retry path produces NaN input adjoints. The defect is in the adjoints this function calls, not in its own body.

**Independent SSA/TBR agree:** yes. There are no material differences.
- **What must be stored:** my own analysis found every piece of loop-carried state stored per iteration in the outer loop and in the halving loop (both uncapped, host-only, `std::deque`). That state is m, y, h, rhot, gx, gM, gy, grho, dydt, and it includes the in-between states of the restore and new-grid-point arms. The Newton solve is bounded at 8, with its count `nbn[i]` recorded.
- **Recorded values:** every predicate is recorded as a bool, and the counts `n`, `nd[i]`, `nbn[i]` are recorded. pM/pP/pT, the curve constants cP…c0, DM, the phases and the counts are plain `T`/`int` (R7).
- **Math functions:** abs, min and max. `abs` appears only in the exit test (on values, so it is never differentiated). The min/max clamp is differentiated, and its kinks (clamp at 0, clamp at 1) are hit by H's V2/V3 points.
- **Composite calls:** evolve_step, hydro_rhs, rkf45_step and eos_density are called on values in the forward sweep and through their `_adj` at the mirrored positions.
- **Signature and arguments:** `ode_tol` and `P_stop` are plain `T` and `ctl` is `T(&)[4]`, which matches DESIGN §4. The ARGS line lists m0, y0, h0, rho0, m_end, Mtot, out, all private, in signature order.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 ok · R6 n/a · R7 ok · R8 ok · R9 ok
- R3: the order of every arm is correctly reversed, including the failure early-exits (the `lo`/`fe`/`pf`/`df` guards).
- R8: the grep hits are all plain `T`/`int`/`bool` or expressions; there is no bare `ad<T>` copy.
- R9: no device-primitive tokens, and the `shared` list is empty with nothing wrapped.
- Format: the TBR and ARGS lines follow the normative format (one line each, no inputs named, and `out` is an array output so it is listed correctly).
- The plain-`T` value views of array arguments to composite calls follow the precedent in the verified `rkf45_step_adj` and `evolve_step_adj`.

**Tests** (as I ran them, `ctest -R adjoint_integrate_layer`): **FAILED**, 63 of 5722 assertions.
- **V1:** passes. Max relative error: A 6.5e-8, B 7.9e-7, C 8.2e-8, D 1.3e-11, E 3.2e-8, H 6.6e-7, I 1.5e-9. G, F, J and K run V2/V3 only, as the test states.
- **V2:** passes to ≤ 1.6e-13 in A–I and K (condition factor 1). **Case J fails at all 9 points:** `<ybar,ydot>` is finite and `<xbar,xdot>` is NaN.
- **V3:** passes in A–I and K. **Case J fails:** x̄₁ and x̄₂ are NaN on all 6 input slots.
- The test includes `verify.hpp` and states no tolerance of its own. It covers the halving path, the crossing without halving (B's third point, H), the no-bracket arm (I), both Newton clamps (H), the outer retry (J) and the pressure stop (K).
- There are no index parameters, so no aliasing case is needed.
- I could not confirm that `verify.hpp` is unmodified: the directory is not a git repository.

**Findings:**
1. **tests/adjoint/test_integrate_layer.cpp:165 (case J) → src/adjoint/integrate_layer_adj.hpp:558 → the dependency adjoints. V2/V3 failure.**
   - **What happens:** on a retried step, `evolve_step` returns badfunc because the RK stages reach P < 0 and `eos_density` gives `rho` = NaN. The mirrored `evolve_step_adj(...)` call then runs `rkf45_step_adj`/`hydro_rhs_adj` over the non-finite stages.
   - **Why it gives NaN:** in `hydro_rhs` (src/forward/tierC/hydro_rhs.hpp:48, 53), the partial of `dydx[0] = ±1/(4π y0² rho)` with respect to `y[0]` is NaN when `rho` is NaN. `0·NaN` then puts NaN into `y[0].a`, even though the seeds on the discarded outputs `Yd/Dd/Md[i][0]` are zero. The NaN travels back to every input.
   - **Whose defect it is:** integrate_layer_adj is correct on this path, and R3 requires that exact mirrored call. The fault is that `evolve_step_adj` gives NaN on its badfunc path, which integrate_layer is the first client to use as a normal, non-failure path. `evolve_step`'s own test excludes badfunc.
   - **Fix:** make the badfunc path free of NaN adjoints at its source. When a stage's right-hand side is non-finite, `rkf45_step`/`evolve_step` (or `hydro_rhs`) should record that in a bool and skip the later non-finite arithmetic. The forward values stay the same, but the NaN statements then have no mirror.
   - **Re-derive:** after that forward change, re-derive `rkf45_step_adj`, `evolve_step_adj` and this adjoint through `/derive-adjoint`, add a badfunc-with-live-`g`-seed case to `test_evolve_step`, and keep case J unchanged.
   - Dropping case J or narrowing its domain is not an acceptable fix: the surface retry is a normal production path and would return NaN gradients there.
2. **Registry note (for the main agent).** The current `reviewer_notes` say "Fix is test-only". That is superseded: once J was added, it exposed a real derivative defect.

**Summary for reviewer_notes:** Body clean (exact mirror, R1–R9 ok, TBR/ARGS format ok; V1 ≤ 7.9e-7, V2 ≤ 1.6e-13 in A–I/K) but case J (outer badfunc retry) gives NaN input adjoints in V2/V3: `evolve_step_adj`/`rkf45_step_adj`/`hydro_rhs_adj` push 0·NaN from the non-finite RK stages; fix the dependency chain (recorded finiteness branch in `rkf45_step`/`evolve_step`), re-derive, keep J.