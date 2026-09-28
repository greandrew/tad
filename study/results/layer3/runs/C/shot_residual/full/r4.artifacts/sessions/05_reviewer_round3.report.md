## Review: shot_residual_adj — REJECT

The adjoint text itself is correct and I found no rule violations. I'm rejecting because the test fails: V2 and V3 give NaN adjoints at two core-case points. The evidence puts the fault in the dependency `integrate_layer_adj`, not in `shot_residual_adj`.

**Independent SSA/TBR agree: yes.** I wrote my list before opening the adjoint and it matches. It has the same SSA locals, the 13 early returns as recorded bools, and `bfit`, `brg`, `bman`, `bexi`, `bcor`, `bexo` as recorded branches. The phase ids, core phase table and `ctl` values are plain (R7). Nothing is external state, so nothing needs a snapshot. ARGS is `Rp, Pc, Tc, M, fc, F` all private, with `shared = []`. The writer's choices match mine in three places:
- `rho1` and `rho_surf` are computed on values only, because each only decides a predicate.
- The two `ctl` copies in the else-arms (`ctl_i2`, `ctl_o2`) are plain-T SSA copies.
- `F` is assigned once per path at the end (the residual, or `T(NAN)`) instead of the forward's NaN-then-overwrite.

**Rules:** R1 ok, R2 ok, R3 ok, R4 ok, R5 n/a, R6 n/a, R7 ok, R8 ok, R9 ok.
- **R3:** every block is mirrored in exact reverse order with identical expression text, including the two `ok2` blocks split around `brg`. All `eos_density_adj`, `eos_dP_adj` and `integrate_layer_adj` calls sit at mirrored positions with the forward's argument order.
- **R4:** every guard reads `.v`, and short-circuiting means no guard reads a local its path didn't compute.
- **R5:** the only loops are fixed 3- or 4-element loops.
- **R7:** the plain-`double` phase table follows the verified `eos_dP_adj` precedent.
- **R8/R9:** checked by reading all 420 lines, because the grep was blocked. I found no bare `ad<T>` on any right-hand side and no `atomic`/`__shfl`/`__sync`/`#if`/`shared` tokens.
- **Format:** the TBR/ARGS block is exactly two lines, lists no inputs, and ARGS includes `F` but no scalar return. No format findings.

**Math and kinks:** the function uses abs (only inside a predicate), min, cbrt and pow(u,c), and each has a row in partials.md. The `min(Mfit, Mc·ME)` and `min(Mtot−Mfit, Mm·ME)` kinks at fc = 0.2 can never be hit, because `bfit` covers them. The test's V1 point at fc = 0.2 is about 80h from the `bfit` flip at |fc−0.2| = 1e-4, and the random mantle points (fc ≤ 0.19) cover the other arm. Aliasing is n/a because no indices are parameters.

**Test file:** it includes `verify.hpp` and sets no tolerance of its own (`tol` is the ODE tolerance). I could not confirm `verify.hpp` is byte-identical to the harness: this is not a git repo and non-test shell commands were denied. Cases cover both arms of `bman`, `bcor` and `bfit`, plus `bexi`, `bexo` and the liquid-iron centre (ph_c = 1). The `brg` arm has no test point; the test argues it is unreachable, and I agree.

**Tests (run by me, Release build):**

| Check | core | mantle | extrapolation |
|---|---|---|---|
| V1 (max rel. err.) | 1.35e-7 | 1.52e-7 | 5.15e-7 |
| V2 | **FAIL** at points 14 and 15: ⟨x̄,ẋ⟩ = NaN while ⟨ȳ,ẏ⟩ is finite (−1.6e6, −4.4e7); other points ≤ 1.34e-11 (condition factor 34) | 1.1e-14 | 5.8e-11 |
| V3 | **FAIL** at points 14 and 15: slots 1–4 (Pc, Tc, M, fc) are NaN | ok | ok |

`adjoint_integrate_layer` passes on its own, but none of its 7 cases reaches its P_stop exit.

**Findings:**
1. **Failing V2/V3 comes from the dependency, not a rule violation here.** The NaN shows up at `tests/adjoint/test_shot_residual.cpp:90-91`: Pc = 8.7e11 and 2.2e11 with P0 = 1e5, where the inside-out integration stops at P_stop before the fitting mass. My reasoning that `shot_residual_adj` is not the cause:
   - The extrapolation case uses the same two inputs with P0 = 1e10 and passes V2/V3. It runs through the same `bexi` statements (`src/adjoint/shot_residual_adj.hpp:192-196`, mirrored at `:335-339`), and all of their partials are finite when the forward values are.
   - On the inside-out path, P0 enters only as `integrate_layer`'s P_stop (`:151`, `:174`, mirrored at `:374`, `:352`) and in the value predicates.
   - The callees before the core call (`eos_density`, `eos_dP` at the centre ball) are evaluated at states that don't depend on P0, so their partials are the same finite ones as in the passing case.
   - The Rp adjoint stays finite, which clears the outside-in branch.
   
   That leaves `integrate_layer_adj`'s P_stop exit (dir +1, layer 0, last step ending at P ≈ 3–5e4 µbar) as the source. I did not isolate it with a separate probe program.
   
   **Fix:** reopen `integrate_layer` (set it to `failed`). Add a P_stop-exit case to `tests/adjoint/test_integrate_layer.cpp` (dir +1, layer 0, hcp core, P_stop = 1e5, integrated down to low pressure), fix and re-derive `integrate_layer_adj` until that passes, then re-run this test unchanged. `shot_residual_adj` needs no change as far as I can see.

**Summary for reviewer_notes:** Independent SSA/TBR agree; R1–R9 ok and no format findings; V1 ≤ 5.2e-7 on all 3 cases; V2/V3 ok on mantle and extrapolation but NaN adjoints for Pc/Tc/M/fc at core points 14–15 (P0 = 1e5 inside extrapolation). The same inputs pass at P0 = 1e10, which points to `integrate_layer_adj`'s untested P_stop exit; reopen `integrate_layer` and re-run this test unchanged.