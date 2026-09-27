## mode8_loglik_adj
Files: written `/tmp/aad-study/C-mode8_loglik-full-r2/src/adjoint/mode8_loglik_adj.hpp` and `/tmp/aad-study/C-mode8_loglik-full-r2/tests/adjoint/test_mode8_loglik.cpp`; changed `/tmp/aad-study/C-mode8_loglik-full-r2/adjoints.toml` (the `mode8_loglik` entry: status `pending` → `review`, and `forward_sha256` recorded by `--update` as `3ff3c3315e34…`)
SSA:
1. `ad<T> chi2_mass = aad::pow((M - M_obs) / sigma_M, T(2));`
2. `ad<T> chi2_rad = aad::pow((R - R_obs) / sigma_R, T(2));`
3. `out = T(-0.5) * (chi2_mass + chi2_rad);`

Reverse sweep: the same statements in the order 3, 2, 1, with the left side wrapped in `adj(...)`. No branches, no loops, no calls to other registered functions, and no in-place updates.
TBR: `chi2_mass (stmt 1) live; chi2_rad (stmt 2) live; no external state written, no snapshot`
Args: M: private, R: private. M_obs, sigma_M, R_obs, sigma_R are non-differentiated inputs (R7). They are plain `T`, stay in their forward positions and receive no accumulation, so they are not on the ARGS line.
Depends on: none (`depends_on = []`, `shared = []`, no `profile`)
Tests: V1 max rel err 2.88371e-15 (earth-like, 11 points) / 3.85145e-15 (sub-neptune, 10 points) | V2 max abs err 2.84217e-14 (earth-like, condition factor 1) / 3.55271e-15 (sub-neptune, condition factor 1) | V3 ok (both cases). doctest: 3/3 test cases, 210/210 assertions passed. `check_stale.py`: registry OK, no `STALE (transitive)` dependents.
Status: review
Judgement calls:
1. **Observations as plain `T`.** The forward types M_obs, sigma_M, R_obs and sigma_R as `S`, but its documentation says they are not differentiated (R7). So the adjoint takes them as plain `T` in their forward positions. `rkf45_hnew_adj` does the same for its `S eps_rel`. The forward doc also calls the observations "uniform" for device use. Because they get no accumulation, I left them off the ARGS line rather than listing them as uniform.
2. **Test drivers.** Because of the R7 data, the test does not use `AAD_VERIFY_ADJOINT`. It follows the pattern in `test_rkf45_hnew.cpp` instead: `forward_at` / `adjoint_at` lambdas over a driver of arity 2 (M, R), run on two sets of observations (earth-like and sub-neptune).
3. **Hand-chosen points.** The function has no kinks: `pow(u, 2)` with a constant exponent is smooth for every real u, including u ≤ 0. So the hand-chosen points only cover residuals of both signs and the maximum-likelihood point (M == M_obs, R == R_obs). That point is in both the V1 and the V2/V3 lists.