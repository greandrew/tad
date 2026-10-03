## mode8_loglik_adj
Files: written `/tmp/aad-study/C-mode8_loglik-full-r4/src/adjoint/mode8_loglik_adj.hpp` and `/tmp/aad-study/C-mode8_loglik-full-r4/tests/adjoint/test_mode8_loglik.cpp`; changed `/tmp/aad-study/C-mode8_loglik-full-r4/adjoints.toml` (the `mode8_loglik` entry went from `pending` to `review`, and `--update` recorded the hash `3ff3c3315e34…`)
SSA:
1. `ad<T> chi2_mass = aad::pow((M - M_obs) / sigma_M, T(2));`
2. `ad<T> chi2_rad = aad::pow((R - R_obs) / sigma_R, T(2));`
3. `out = T(-0.5) * (chi2_mass + chi2_rad);`
The reverse sweep is the same three lines in the order 3, 2, 1, with `adj(...)` around the left-hand side.
TBR: `chi2_mass (stmt 1) live; chi2_rad (stmt 2) live`. There is no external state, no branch and no loop, so nothing needs a snapshot. Statement 3's partials are the constant −0.5. Statements 1 and 2 read only inputs and R7 constants, and `pow(u, c)` never evaluates the partial for its scalar exponent.
Args: M: private, R: private. M_obs, sigma_M, R_obs and sigma_R are R7 data: they stay plain `T` in their forward positions, get no accumulation and are not on the ARGS line.
Depends on: none (shared = [])
Tests: V1 max rel err 1.19e-11 (earth) / 1.47e-11 (sub-neptune) | V2 max abs err 2.27e-13 (earth, within 1e-12·scale because |⟨ȳ,ẏ⟩| is large when σ_R = 0.02) / 7.11e-15 (sub-neptune) | V3 ok (both cases). `ctest -R adjoint_mode8_loglik`: 1/1 passed.
Status: review
Judgement calls:
- **Observations classed as R7, not uniform.** The forward's doc comment says "the observations uniform", but its `@param` lines and `@brief` say they are not differentiated (R7). I followed R7: they stay plain `T` with no adjoint, so they are absent from ARGS and from the registry's `shared` list. If they should ever be calibrated, the signature changes to `ad<T>&` and they would be listed as uniform.
- **Test wrapper lambdas.** The R7 parameters sit in the middle of the forward signature, so the test cannot use `AAD_VERIFY_ADJOINT`. Instead it wraps the forward and the adjoint in lambdas per case, with the observations fixed, and drives V1/V2/V3 directly with arity 2. This follows the existing `test_llsq_term.cpp` pattern.
- **Test data.** Two observation cases: Earth-like (M_obs 1, σ_M 0.1, R_obs 1, σ_R 0.02) and a sub-Neptune (M_obs 5, σ_M 0.8, R_obs 2.2, σ_R 0.1). The domain is M ∈ [0.1, 10] and R ∈ [0.3, 3]. The hand-chosen points are exactly at the observation, and with each residual zero on its own; each goes in both the V1 and the V2/V3 lists. The function is quadratic, so there are no kinks.
- **Registry.** `check_stale.py` reports "registry OK" with no STALE (transitive) dependents; only the other tierC functions are listed as PENDING. Nothing was committed.