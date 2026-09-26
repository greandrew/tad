## mode8_loglik_adj
Files: written `/tmp/aad-study/C-mode8_loglik-full-r0/src/adjoint/mode8_loglik_adj.hpp` and `/tmp/aad-study/C-mode8_loglik-full-r0/tests/adjoint/test_mode8_loglik.cpp`; changed `/tmp/aad-study/C-mode8_loglik-full-r0/adjoints.toml` (entry set to `status = "review"`, hash recorded with `--update`)
SSA:
1. `chi2_mass = aad::pow((M - M_obs) / sigma_M, T(2))`
2. `chi2_rad = aad::pow((R - R_obs) / sigma_R, T(2))`
3. `out = T(-0.5) * (chi2_mass + chi2_rad)`

No branches, loops, in-place updates or calls to other registered functions. The exponent is a constant, so the partial is `2·u`, which also holds for u < 0, and there are no kinks.
TBR: `// TBR: chi2_mass (stmt 1) live; chi2_rad (stmt 2) live`. Each local is assigned once and there is no external state, so nothing is snapshotted. The partials of statements 1 and 2 read only the inputs and the R7 constants.
Args: M: private, R: private. M_obs, sigma_M, R_obs and sigma_R are plain `T` in their forward positions (R7) and receive no accumulation. The scalar output is not listed.
Depends on: none
Tests: V1 max rel err 7.41e-12 / 7.62e-11 / 3.95e-11 | V2 max abs err 2.27e-13 / 1.42e-14 / 5.55e-17 | V3 ok (all three cases; 3/3 test cases and 330/330 assertions passed)
Status: review
Judgement calls:
- **Observations treated as data (R7):** the forward's doc says the four observation parameters are "not differentiated (R7)", so they are plain `T` in the adjoint signature. Its device note also calls the observations "uniform". I left them off the ARGS line anyway, because the rule for that line covers only arguments that receive an accumulation.
- **Test fixes the observations per case:** because the observations are R7 data, the test sets them in wrapper lambdas for each case and the driver arity is 2 (M, R), the same pattern as `test_llsq_term.cpp`. There are three cases: Earth-like, super-Earth, and wide sigma. Each adds hand-chosen points at the observation (the maximum, where the gradient is zero) and on either side of it.

`check_stale.py` reports "registry OK", with no STALE (transitive) dependents. The other lines are only PENDING entries for other tierC functions. Nothing was committed.