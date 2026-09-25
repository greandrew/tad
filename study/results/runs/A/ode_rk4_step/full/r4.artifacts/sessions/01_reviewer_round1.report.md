## Review: ode_rk4_step_adj — APPROVE

**Independent SSA/TBR agree: yes.** I did my own analysis from the forward function before opening the adjoint:
- **SSA:** `ys[i] = +y[i]` snapshots the state, and `k1..k4[i]` are stored per iteration. `k*[0]` are value copies of `x[0]`. `yprev` at iteration i becomes `ys[i-1]`, and each `y[i]` is written once.
- **TBR:** the snapshot is needed (R6) because `y[i]` is overwritten while `ys[i-1]` is still needed later. The partials of `k*[i]` need `ys[i-1]` and `k*[i-1]`, so `k1..k4` must be stored per iteration (R5).
- **Arguments:** `y` private in-out, `x` private, `h` R7.
- **Math functions:** none. Only `+ * /` are used, and the one division `h/S(6)` is on constants. There are no branches, kinks or domain constraints.

The adjoint matches this exactly; its `yp` is my `ys`.

**Rules:** R1 ok · R2 ok · R3 ok · R4 n/a · R5 ok · R6 ok · R7 ok · R8 ok · R9 ok
- **Shape:** the body is exactly the TBR block plus the two sweeps (lines 10–46). The four lines of `//` comments above the template (lines 1–4) sit outside the body and are not Doxygen `///`.
- **R1:** each `yp[i]` and `k*[i]` is assigned once, `y[i]` is updated once (lines 23 and 30), and `x` is never assigned.
- **R3:** the reverse sweep has the same expression text line for line (27↔37, 28↔36, 29↔35, 30↔34, 23↔41), in reversed order, with the loop run backwards and the preamble mirrored after it.
- **R6:** `y[i]` appears on a right-hand side only in its `+y[i]` snapshot (lines 18, 25, 39, 46).
- **R7:** `h` is plain `T`, and all literals are written `T(6)`, `T(2)`, `T(0.5)`.
- **R8:** checked by reading the file, not by grep (the grep was blocked; see Process notes). No bare `ad<T>` appears on any right-hand side; every value copy uses `+`.
- **R9:** no device primitives. The registry `shared` list is empty and nothing is wrapped in `aad::shared`.
- **Signature:** `(ad<T>(&y)[N], ad<T>(&x)[N], T h)` follows DESIGN §4 (in-out array, input array, R7 constant in its original position).
- **TBR/ARGS format:** exactly two lines. The TBR line names only locals and in-out state `y[i]`, no inputs. `// ARGS: y private; x private` is in signature order, and `h` is correctly left out.

**Test:** `test_ode_rk4_step.cpp` includes `verify.hpp`, sets no tolerance of its own, and uses an `_io` spec with `y` as in-out and `x` as input. The domain is fine because the step is a polynomial with no constraints. It covers two step sizes (h = 0.5 and h = 0.02), with hand-chosen points: GradBench's y = 0, the cmpad analytic state, and a mixed-sign interior point. No kink points are needed (no kinks) and no aliasing case is needed (no index parameters).

**Tests:** results as run by me (`ctest -R adjoint_ode_rk4_step`: 6 of 6 test cases and 1562 of 1562 assertions passed):

| Step size | V1 max rel err | V2 max abs err | V3 |
|---|---|---|---|
| h = 0.5 | 2.13e-11 (11 points) | 2.2e-16 | ok |
| h = 0.02 | 7.57e-12 (11 points) | 2.2e-16 | ok |

`tools/check_stale.py`: registry OK, and `ode_rk4_step` is not stale.

**Findings:** none.

**Process notes:**
- Two Bash commands were denied automatically because they used shell expansion or operators and needed approval. One was the R8/R9 token grep plus a search for other callers; the other was a combined configure/build/test command. I checked the rules by reading the files, and ran the build and test as separate simple commands.
- I did not compare `tests/adjoint/verify.hpp` against a reference copy, so I have not confirmed it is unmodified. I only confirmed the test uses it and states no tolerance of its own.

**Summary for reviewer_notes:** SSA/TBR independently confirmed (yp snapshot per R6, k1..k4 per-iteration per R5); exact mirror, R1–R9 clean, TBR/ARGS format ok; V1 ≤2.1e-11, V2 2.2e-16, V3 ok at h=0.5 and h=0.02.