## mode8_loglik_adj
Files: written `/tmp/aad-study/C-mode8_loglik-full-r2/src/adjoint/mode8_loglik_adj.hpp` and `/tmp/aad-study/C-mode8_loglik-full-r2/tests/adjoint/test_mode8_loglik.cpp`; changed `/tmp/aad-study/C-mode8_loglik-full-r2/adjoints.toml` (entry set to `status = "review"`, forward hash stored by `--update`).
SSA: 1. `chi2_mass = pow((M - M_obs) / sigma_M, T(2))`  2. `chi2_rad = pow((R - R_obs) / sigma_R, T(2))`  3. `out = T(-0.5) * (chi2_mass + chi2_rad)`. There are no branches, loops, composite calls or in-place updates. The reverse sweep is statements 3, 2, 1 with `adj(...)` on the left-hand side and the same expression text.
TBR: `chi2_mass (stmt 1) live; chi2_rad (stmt 2) live`. Nothing needs storing or snapshotting. Statements 1–2 read only the inputs and constants, and the `pow(u, c)` partial `2u` is finite for u < 0.
Args: M: private, R: private. `M_obs`, `sigma_M`, `R_obs` and `sigma_R` are not differentiated (R7), so they stay plain `T` in their forward positions and are not in the ARGS line.
Depends on: none
Tests: V1 max rel err 6.25e-12 | V2 max abs err 1.42e-14 | V3 ok (3 observation cases × 13 points, 390/390 assertions passed)
Status: review
Judgement calls:
- **Observations not treated as uniform:** the forward's doc comment says "the observations uniform", but its `@param` lines mark them "not differentiated (R7)". I followed R7. So they get no accumulation, they are not in ARGS, and the registry `shared` list is `[]`. If they should be calibrated (uniform), they would need to become `ad<T>&` and this adjoint would have to be derived again.
- **Observations fixed in the test wrappers:** the harness hands every driver argument to the adjoint as `ad<double>&`. So the test's driver arity is 2 (M, R), and wrapper lambdas fix the four constants for each of three cases (Earth-like, super-Earth, sub-Earth). `test_llsq_term.cpp` handles its non-differentiated `t` the same way.
- **Hand-chosen points:** the function is a smooth quadratic with no kinks. For each case the extra points are the maximum (M = M_obs, R = R_obs, where the gradient is 0) and the four domain corners, which cover every sign combination of the two residuals.

`check_stale.py` prints "registry OK" with no stale or transitive-stale dependents; the other tierC entries are still pending, as before. Nothing committed.