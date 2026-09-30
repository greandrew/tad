## Review: eos_dP_adj — APPROVE

I verify this adjoint as correct: it follows every rule, and all 24 test cases (12 phases × 2 derivative directions) pass V1, V2 and V3.

**Independent SSA/TBR agree:** yes. I wrote my own analysis from the forward alone before opening the adjoint, and the two match:
- **SSA:** `V` and `x`. On the ∂P/∂ρ path: `eta`, then `e23` (BM3) or `u` and `dPc_du` (Vinet) or nothing extra (Keane), then `dPc_deta`. With Debye it continues through `xb` … `dPth_dx0`, then `dPth_dx1` (a real update on the electronic phase, a `+` copy otherwise), then `out`. On the ∂P/∂T path: `out = T(0)` for the ice phases, else `xb_t` … `Dpy_t`, `result0`, `result1`, `out = +result1`.
- **Liveness:** every `ad<T>` local is live because values are recomputed rather than stored. There are no loops or external state, so nothing is stored or snapshotted.
- **Recorded decisions:** `wrt`, `eqn`, `debye` and `electronic` are recorded once in `b0`–`b4`, all from control ints.
- **Arguments:** `rho` and `Temp` are private; `phase` and `wrt` are R7 control ints; nothing is shared.
- **Math:** `pow(u, c)`, `exp`, `expm1`, arithmetic, and the composite `debye3`. None has a library kink. The only value-dependent switches are debye3's region boundaries at y = Θ/T = 4 and y0 = Θ/T0 = 4 (plus ≈35.35, which the domain never reaches).

**Rules:** R1 ok R2 ok R3 ok R4 ok R5 n/a R6 n/a R7 ok R8 ok R9 ok
- **R1:** each phase-table row assigns every constant once, including the default row, and the values match the forward exactly for all 12 phases.
- **R3:** every reverse statement has the same expression text as its forward counterpart. The Debye arm runs out → `dPth_dx1` (and `C`) → … → `debye3_adj(y0, D0)` → … → `debye3_adj(y, Dy)` → `y` → `Theta` → `gamma` → `xb`, then the cold-curve arms, `eta`, `x` and `V` last.
- **R8:** the only value copies are `+dPth_dx0`, `+result0` and `+result1`.
- **R9:** no atomic, warp-intrinsic, sync or `#if` tokens, and no `aad::shared` (the shared list is empty).
- **Structure and signature:** the body is exactly the TBR block plus the two sweep markers. The signature is `(rho, Temp, phase, wrt, out)`; the rename from `T` to `Temp` is needed because `T` is the template parameter.
- **Declare-then-assign:** `ad<T>` default-constructs with `.a = 0`, so declaring the branch locals first is sound. `adj(out) = T(0)` uses the scalar overload, which just consumes the seed.

**Tests (run by me, Release, `ctest -R adjoint_eos_dP`):** 2496 of 2496 assertions pass, and the build is clean under `-Werror`.

| Check | Result |
|---|---|
| V1, ∂/∂ρ | worst relative error 8.5e-10 (PPv) |
| V1, ∂/∂T | worst relative error 4.2e-12; exactly 0 for the ice phases |
| V2 | worst absolute error 4.3e-14, condition factor 1 |
| V3 | ok for all 24 cases |

The test states no tolerance of its own, and the input domain keeps ρ and T positive. V1 hand points sit on both sides of y0 = 4, far more than 10h away. I spot-checked Fo: y0 = 4 falls at ρ ≈ 4.36, and the V1 points 4.2 and 4.5 are about 0.14 away, against 10h ≈ 4e-4. V2/V3 add points close to that crossing. No aliasing case is needed because there are no index parameters.

**Findings:** none. I'm noting two things that don't count as findings:
1. `src/adjoint/eos_dP_adj.hpp:88-90`: the arm-local constants `c`, `a` and `Kinfp` are moved ahead of the branches. They are plain `double` R7 constants with no side effects, so the numbers are unchanged.
2. `src/adjoint/eos_dP_adj.hpp:21`: the TBR line is long and its items carry short qualifiers ("live on the b1 arm", "one per arm"). It is still one `;`-separated item per local, so it follows the format.

**Summary for reviewer_notes:** Twelve-phase ∂P/∂ρ and ∂P/∂T adjoint mirrors the forward exactly (phase table single-assignment, branches recorded in b0–b4, debye3_adj at mirrored positions for y, y0 and y_t); V1/V2/V3 pass on all 24 cases, with V1 hand points far from the y0 = Θ/T0 = 4 region boundary; no findings.

Two checks from my instructions weren't done:
- I couldn't confirm `tests/adjoint/verify.hpp` is unmodified. The repo isn't a git checkout, so there was nothing to diff against. The test includes it and states no tolerance of its own.
- My grep for the R8/R9 patterns was blocked by the session's permissions (the first try used `cd` with relative paths, the second a multi-command pipe), and there's nobody to approve it here. Since Bash is limited to building and running tests anyway, I did those checks by reading the whole file instead.