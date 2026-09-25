## Review: ode_rk4_step_adj — APPROVE

I built and ran the test myself and all three checks pass. I found no rule violations.

**Independent SSA/TBR agree:** yes, statement for statement. I wrote my analysis from the forward function before opening the adjoint:
- **Signature:** `y` is N in-out slots, because each `y[i]` is read before it is written. `x` is N pure inputs. `h` stays a plain `T` (R7). This matches `ode_rk4_step_adj(ad<T>(&y)[N], ad<T>(&x)[N], T h)`.
- **Values that must be kept:** each `y[i]` must be snapshotted (`y0[i] = +y[i]`). The pre-step `y[i-1]` has already been overwritten when iteration i reads it, and it is needed in the reverse sweep for the `x[i]` partials. The forward's loop-carried `yprev` and `k1..k4` become per-iteration arrays; the `i = 0` stages are value copies `+x[0]`.
- **Argument classes:** `y` private, `x` private. The registry lists no shared arguments, and no `aad::shared` appears in the file.
- **Math functions:** only `+` and `*`, plus plain-constant scaling (`h / T(6)`, `T(0.5) * h`). There are no kinks, domain limits or parameter indices, so no kink points or aliasing case are needed.
- **TBR/ARGS block:** exactly two lines, in the right format, and consistent with the above. The TBR line lists `y0`, `k1..k4` and the external `y[i]` but no inputs. The ARGS line lists `y` and `x` in signature order.

**Rules:** R1 ok · R2 ok · R3 ok · R4 n/a · R5 ok · R6 ok · R7 ok · R8 ok · R9 ok
- **R1:** each local and each `y[i]` is assigned once; `x` is never assigned.
- **R2:** no left-hand side appears on its own right-hand side.
- **R3:** lines 34–46 mirror lines 18–30 with identical expression text in reverse order. The reverse loop runs `N-1 → 1` because the forward loop starts at 1, and the `i = 0` block comes last in the reverse sweep.
- **R5:** the trip count is the template parameter `N`, the index is `int`, and storage is per iteration.
- **R6:** `y[i]` appears on a right-hand side only as `+y[i]` in its snapshot (lines 18, 25, 39, 46).
- **R7:** literals are `T(6)`, `T(2)` and `T(0.5)`; `h` is a plain `T`.
- **R8:** every grep match is an expression or a comment (line 3); there are no bare `ad<T>` copies.
- **R9:** no `atomic`, `__shfl`, `__sync`, `#if` or `shared` tokens.

**Tests (run by me):** `adjoint_ode_rk4_step` passes: 3/3 test cases, 539/539 assertions.
- **V1:** max relative error 1.83e-11 over 11 points and 4 outputs.
- **V2:** max absolute error 2.22e-16.
- **V3:** passes.
- **Test file:** includes `verify.hpp` and sets no tolerances of its own. It calls the `_io` drivers directly with flattening lambdas, which is what `AAD_VERIFY_ADJOINT_IO` does. The domain is unconstrained, which is correct for a polynomial map. N=4 covers three carried iterations, and the hand-chosen points include the GradBench start state.

**Findings:** none that block approval. Two notes:
1. `src/adjoint/ode_rk4_step_adj.hpp:2-4` has an explanatory file-header comment that the other adjoints don't have; they carry only line 1. It sits outside the function body and isn't Doxygen, so it breaks no rule. If you want the house style, reduce it to the single line 1.
2. **Blocked actions:** I couldn't compare `verify.hpp` against other study trees because that loop needed approval, which isn't available here. I checked only that this copy's thresholds are the §9 values (1e-6, 1e-12, 1e-14). I also didn't run `tools/check_stale.py`, since Bash is limited to building and testing in this role.

**Summary for reviewer_notes:** Independent SSA/TBR matches exactly (y0[i] snapshot, k1..k4 stored per iteration, y[i] written once); R1–R9 clean; V1 1.8e-11, V2 2.2e-16, V3 ok at N=4, h=0.25.