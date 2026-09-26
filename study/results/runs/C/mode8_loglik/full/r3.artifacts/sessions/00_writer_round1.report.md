## mode8_loglik_adj
Files: written `/tmp/aad-study/C-mode8_loglik-full-r3/src/adjoint/mode8_loglik_adj.hpp` and `/tmp/aad-study/C-mode8_loglik-full-r3/tests/adjoint/test_mode8_loglik.cpp`; changed `/tmp/aad-study/C-mode8_loglik-full-r3/adjoints.toml` (the `mode8_loglik` entry now has status `review`, and `--update` recorded its hash `3ff3c331…`)
SSA:
1. `ad<T> chi2_mass = aad::pow((M - M_obs) / sigma_M, T(2));`
2. `ad<T> chi2_rad = aad::pow((R - R_obs) / sigma_R, T(2));`
3. `out = T(-0.5) * (chi2_mass + chi2_rad);`

The reverse sweep is statements 3, 2, 1 with `adj(...)` on the left-hand side and the same expression text.
TBR: `chi2_mass (stmt 1) live; chi2_rad (stmt 2) live`. There are no branches, loops, external state or snapshots. Statements 1 and 2 need only the inputs and the R7 constants. Statement 3 is linear in two locals, and each is assigned only once.
Args: M: private, R: private. `M_obs`, `sigma_M`, `R_obs` and `sigma_R` are R7 plain `T` in their forward positions and get no adjoint, so they are not listed.
Depends on: none
Tests: V1 max rel err 2.06e-11 | V2 max abs err 3.41e-13 | V3 ok
- These are the worst values across 3 sets of observations: earth, super-earth and mini-neptune. Each set has 8 random points plus 3 hand-chosen ones.
- Per set, V1 was 2.06e-11 / 4.16e-12 / 9.50e-12 and V2 was 3.41e-13 / 1.42e-14 / 1.42e-14. V3 was ok in all three.
- The V2 figure passes the harness bound `1e-12·scale`. Scale is large for the earth set because σ_R = 0.02 makes the gradient about 10³.

`ctest -R adjoint_mode8_loglik` passes. `check_stale.py` prints "registry OK" with no STALE (transitive) dependents; only the pending Tier C entries are listed.
Status: review
Judgement calls:
- **Observations passed as fixed data:** The forward's doc comment calls the observations "uniform" for device use, but its `@param` lines mark them "not differentiated (R7)". I followed R7: they are plain `T` constants, so they collect no adjoint and are left out of the ARGS line.
- **Test layout:** Because the observations are data rather than driver arguments, the test follows the `llsq_term` pattern instead of the one-line `AAD_VERIFY_ADJOINT` macro. It fixes each set of observations in wrapper lambdas, gives the driver 2 arguments (M, R), and uses the three TEST_CASEs with the harness's `v1`/`v2`/`v3`. No tolerances are restated.
- **Hand-chosen test points:** The function has no kinks. The extra points are the zero-residual point (M = M_obs, R = R_obs, where both `pow` bases are 0) plus residuals of both signs. Each goes in both the V1 and the V2/V3 lists.

Nothing was committed.