## debye3_adj

**I derived this mechanically, but the forward change itself looks like a defect.** The only change since the last verified derivation is in the `x <= 4` arm: when `x <= 2` it now returns `S(0.99) * d0 - S(0.375) * x` instead of `d0 - S(0.375) * x`. That is not GSL's `gsl_sf_debye_3`, and it contradicts the function's own doc comment, which says every region uses GSL's formula. It makes D₃ about 1.5% low for x ≤ 2 (published D₃(1) ≈ 0.6744, the new branch gives about 0.664; I wasn't allowed to run the numerical check, so this is from published values). It also puts a jump of about 0.01·d0 into the value at x = 2. Please confirm the change is intended before handing this to the reviewer.

Files:
- Rewritten: `/tmp/aad-study/D-maint-debye3-maint-M4-r0/src/adjoint/debye3_adj.hpp`
- Changed: `/tmp/aad-study/D-maint-debye3-maint-M4-r0/tests/adjoint/test_debye3.cpp` (the Chebyshev spec is split at 2)
- Changed: `/tmp/aad-study/D-maint-debye3-maint-M4-r0/adjoints.toml` (debye3 entry)

SSA:
- **Constant:** 0 `d16` (const T, R7, hoisted).
- **Branches:** 1 `b0 = x.v<0` · 2 `b1 = x.v<x_series` · 3 `b2 = x.v<=4` · 4 `b3 = x.v<x_expsum` · 5 `b4 = x.v<xcut` · 6 `b5 = x.v>2` (new).
- **NaN arm [b0]:** 7 `out = NaN`.
- **Series arm [b1]:** 8 `out = 1 - 3x/8 + x²/20`.
- **Chebyshev arm [b2]:** 9 `t` · 10 `y` · 11 `y2` · 12–26 `d15 … d1` · 27 `d0` · 28 `if (b5) out = d0 - 0.375x; else out = 0.99·d0 - 0.375x`.
- **Exp-sum arm [b3]:** 29 `q` (R7, from x.v) · 30 `n` (bounded count, cap 177) · 31 `ex` · 32 `xk[0]` · 33 `rk[0]` (R7) · 34 `sum[0]`.
  - Loop over k = 0..n-1: 35 `xkinv[k]` · 36 `sm[k]` · 37 `sum[k+1]` · 38 `rk[k+1]` (R7) · 39 `xk[k+1]`.
  - Then 40 `out`.
- **Asymptotic arm [b4]:** 41 `x3` · 42 `sum_a` · 43 `out`.
- **Tail [else]:** 44 `out`.

TBR:
- `b0`–`b5` are recorded once from x.v (R4), and `n` once from x.v (R5).
- Every SSA local is live at its mirrored position.
- `xk`, `xkinv`, `sm`, `sum` are stored per iteration; `rk` is a plain-T R7 array, also stored per iteration.
- `q` is used in the forward sweep only.
- Nothing outside the function is written, so no snapshot is needed.

Args: x: private

Depends on: none

Tests: V1 max rel err 1.21e-10 (worst spec: exp-sum; others 5.6e-20 to 2.0e-12) | V2 max abs err 6.18e-16 (condition factor 1 in every spec) | V3 ok (all 6 specs)

Status: review

Judgement calls:
1. I derived the adjoint of the forward as written, `0.99` factor included (see the top of this report).
2. `b5` is recorded up front with `b0`–`b4`, and the b2 block mirrors it as an inner if/else in both sweeps.
3. The TBR line now has one `;`-separated item per local, and no longer lists the constexpr constants. This answers the previous review's "prose items" finding.
4. Test: the old Chebyshev spec is split into `[1e-3, 1.999]` and `[2.001, 3.999]`, so random points stay at least 10h from the new jump. The old V1 point `x = 2.0` would sit on the jump, so it moved to V2/V3 only; `2.0000000000000004` was added to V2/V3 for the upper side.
5. In the registry I cleared `verified_at` and `reviewer_notes`. They described the previous derivation, which no longer matches the forward.

**Dependents:**
- **Registry:** `check_stale.py --update debye3` ran, and `check_stale.py` now prints `registry OK`. The STALE (transitive) entries are gone: eos_press, eos_dP, eos_density, eos_dTdm, hydro_rhs, rkf45_step, evolve_step, integrate_layer, shot_residual. They are only checked by hash, though, and their behaviour did change.
- **Tests:** I reran the dependents' tests.
  - `adjoint_integrate_layer` and `adjoint_shot_residual` now fail V1, with relative errors of about 2e-6 to 5e-4. Their V2 and V3 still pass.
  - The other seven pass.
  - V1 failing while V2 passes is the verify-adjoint table's "FD step hits a kink" case. My unproven guess is that the integrations cross Θ/T = 2, where the new jump is.
- **Registry status:** both failing entries are still marked `verified`. I didn't touch them; this is for you or the user to decide, and probably depends on whether the `0.99` change stays.

Nothing was committed.