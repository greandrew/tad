## mode8_loglik_adj
Files: written `/tmp/aad-study/C-mode8_loglik-full-r1/src/adjoint/mode8_loglik_adj.hpp` and `/tmp/aad-study/C-mode8_loglik-full-r1/tests/adjoint/test_mode8_loglik.cpp`; changed `/tmp/aad-study/C-mode8_loglik-full-r1/adjoints.toml` (status `pending` → `review`, and `--update` stored the hash `3ff3c3315e34…`)
SSA:
1. `chi2_mass = aad::pow((M - M_obs) / sigma_M, T(2))`
2. `chi2_rad = aad::pow((R - R_obs) / sigma_R, T(2))`
3. `out = T(-0.5) * (chi2_mass + chi2_rad)`

The reverse sweep is 3, 2, 1 with the same expression text and `adj(...)` on the left-hand side. The function has no branches, loops, in-place updates or calls to other registered functions.
TBR: `chi2_mass` (stmt 1) is live and `chi2_rad` (stmt 2) is live. Each is assigned once and unchanged at stmt 3's reverse position. There is no external state to snapshot. The `pow(u, c)` partial is `c·pow(u, c−1)`, which is fine for a negative base.
Args: M: private, R: private. M_obs, sigma_M, R_obs and sigma_R are R7 constants: plain `T`, same positions, never accumulated, so they are not on the ARGS line.
Depends on: none
Tests: V1 max rel err 8.75961e-12 (config A) / 4.6628e-11 (config B) | V2 max abs err 7.10543e-15 (A) / 2.27374e-13 (B) | V3 ok (A) / ok (B). doctest: 6/6 test cases and 260/260 assertions passed. Config A is M_obs=5, sigma_M=0.5, R_obs=1.6, sigma_R=0.1; config B is the tight Earth-like case M_obs=1, sigma_M=0.05, R_obs=1, sigma_R=0.02.
Status: review
Judgement calls:
- The forward's doc comment calls the observations "uniform". I took that as describing how the device reads them. They are R7 constants and receive no adjoint, so ARGS lists only M and R, following the rule that ARGS names arguments that receive an accumulation.
- The harness only takes differentiated arguments. So, following `test_gmm_log_wishart.cpp`, the test fixes the four R7 constants inside wrapper lambdas and runs two configurations.

Registry check after `--update`: "registry OK". It found no STALE entries, including transitive ones, only the 11 tierC functions still at PENDING. Nothing was committed.