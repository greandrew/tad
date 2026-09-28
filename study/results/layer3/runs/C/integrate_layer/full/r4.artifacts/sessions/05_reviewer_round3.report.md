## Review: integrate_layer_adj — REJECT

The adjoint itself is a correct mirror of the forward, but the test fails in case J, so this is a rejection. The defect is in a dependency, not in this file.

**Independent SSA/TBR agree:** yes, no differences.
- **Arguments:** m0, y0[3], h0, rho0, m_end and Mtot are differentiated and private. P_stop and ode_tol are plain `T` (R7); dir, layer and phase0 are control integers. out[4] is array output slots (private) and ctl is `T(&)[4]` with no reverse statement. Nothing is shared.
- **Loops:** the outer layer loop and the halving do-while are host-only with no cap, stored in `std::deque` per iteration and per step, with n and nd[i] recorded. The Newton loop is bounded at nb_max = 8 with nbn[i] recorded.
- **Values only:** hmax, dm, size, the rkf45_hnew control and h after the first accepted step all run on values, as the forward's contract says.
- **Math:** only +−×÷, abs, min and max. abs appears only in the `size` break test, which runs on values. The min/max clamp on s is a kink, and case H has V2/V3 points in both clamp directions.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 ok · R6 n/a · R7 ok · R8 ok · R9 ok
- **R1–R4 (reverse sweep):** I checked it block by block against the forward: the grid point, the crossing (chord, Newton loop, both `br` arms), the halving steps (`ha`, `rs`, `lo`, `fk`, `ac`, `fe`), the retry arm, the `evolve_step_adj` call and the initialisation. Each one is the exact mirror, driven only by recorded bools and counts.
- **R8:** the grep matches (`Yd[i][0][k] = y1_v[k]`, `Md[i][0] = tn_v`, `K1 = k1_v`, …) are plain-`T` value views written into composite-call output slots, not `ad<T>` copies.
- **Signature and argument order:** match DESIGN §4.
- **TBR/ARGS format:** exactly two lines. The TBR line names locals only, no inputs. The ARGS line is in signature order and ends with `out private`. No format finding.

**Tests (as I ran them):**
- **Dependencies:** `adjoint_eos_density`, `adjoint_evolve_step`, `adjoint_hydro_rhs`, `adjoint_rkf45_hnew` and `adjoint_rkf45_step` all pass.
- **V1:** passes. Worst relative error per case: A 6.5e-8, B 7.9e-7, C 8.2e-8, E 3.2e-8, D 1.3e-11, H 6.6e-7, I 1.5e-9. G, F, J and K are V2/V3 only, and the test gives its reasons.
- **V2:** passes for A–I and K, worst error 1.6e-13 (H). **Fails for J at every point: ⟨x̄, ẋ⟩ is NaN.**
- **V3:** ok for A–I and K. **Fails for J: every input adjoint (slots 0–5) is NaN.**
- **Overall:** 63 of 5722 assertions fail. I could not run the test binary directly (permission denied in this session), so the full log went to `build/il_review.log` through ctest.

**Findings:**
1. **Test failure in case J (the outer badfunc retry, a valid path that is not a failure exit).**
   - **Where it enters:** `src/adjoint/integrate_layer_adj.hpp:558`, the `evolve_step_adj` call. On J's retry path (`rt[i]`, lines 546–557) it is the only composite call, so the NaN comes from there, not from this file's statements.
   - **Why:** after an `EBADFUNC` exit, `evolve_step` returns a finite density guess that the forward carries on differentiating (`gx`). The mirrored `evolve_step_adj` → `rkf45_step_adj` → `hydro_rhs_adj` then sends zero seeds through the non-finite RK stages, and 0·NaN (or 0·inf) becomes NaN in every input adjoint.
   - **Why the dependencies' tests miss it:** `tests/adjoint/test_evolve_step.cpp:36-38` says outright that the `EBADFUNC` exits are not covered, and gives this 0·inf mechanism as the reason. So `evolve_step_adj` is marked verified without covering a path its forward defines as returning a finite, differentiated density.
   - **Fix (in the dependency chain, not in this file):**
     - Make the badfunc path of `rkf45_step`/`evolve_step` stop running differentiated statements on non-finite stage values: an early exit after the first non-finite stage, recorded as a bool, so the mirror never reaches them. The alternative is a DESIGN-level zero-seed rule in `propagate`; that is the main agent's decision.
     - Re-derive the affected adjoints.
     - Add V2/V3 points for the `EBADFUNC` exits to `test_evolve_step.cpp` (and to `test_rkf45_step.cpp` if it changes).
     - Re-verify `integrate_layer` with case J kept as it is. `integrate_layer_adj.hpp` probably needs no change beyond re-derivation if a callee's signature changes.
2. **Coverage gaps, noted but not grounds for rejection:**
   - The failure exits (NaN outputs) and the halving loop's `!fk`/`!fy` arms are not covered.
   - The test explains why no test point could be constructed for these (`test_integrate_layer.cpp:73-83`), and I accept that reasoning.
   - Note that the `!fk` reverse arm (line 519, `hydro_rhs_adj` on a non-finite `RR`) has the same 0·NaN exposure as finding 1. If the dependency fix lands, it should cover this too.

**Summary for reviewer_notes:** Body is an exact mirror (R1–R9 ok, TBR/ARGS format ok, SSA/TBR agree; V1 ≤ 7.9e-7, V2 ≤ 1.6e-13 in A–I and K), but case J (outer badfunc retry) still gives NaN input adjoints in V2/V3. The NaN comes from `evolve_step_adj`'s untested `EBADFUNC` path (0·NaN through non-finite RK stages, test_evolve_step.cpp:36-38). Fix the `evolve_step`/`rkf45_step` chain, add EBADFUNC V2/V3 coverage there, re-derive, keep J.