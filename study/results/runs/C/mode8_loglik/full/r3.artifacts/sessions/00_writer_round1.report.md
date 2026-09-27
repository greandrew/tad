## mode8_loglik_adj
Files: written `/tmp/aad-study/C-mode8_loglik-full-r3/src/adjoint/mode8_loglik_adj.hpp` and `/tmp/aad-study/C-mode8_loglik-full-r3/tests/adjoint/test_mode8_loglik.cpp`; changed `/tmp/aad-study/C-mode8_loglik-full-r3/adjoints.toml` (the `mode8_loglik` entry: status `pending` → `review`, `forward_sha256` recorded by `check_stale.py --update`)
SSA:
1. `chi2_mass = aad::pow((M - M_obs) / sigma_M, T(2));`
2. `chi2_rad = aad::pow((R - R_obs) / sigma_R, T(2));`
3. `out = T(-0.5) * (chi2_mass + chi2_rad);`

The reverse sweep is statements 3, 2, 1 with `adj(...)` on the left-hand side and the same expression text. There are no branches, loops, composite calls or external-state writes.
TBR: `// TBR: chi2_mass (stmt 1) live; chi2_rad (stmt 2) live; no external state written, no snapshot`. Statements 1 and 2 read only inputs and R7 constants, and nothing is written in place, so no snapshot (R6) is needed.
Args: M: private, R: private. M_obs, sigma_M, R_obs and sigma_R are R7 constants: plain `T` in their forward positions, no accumulation, so they are not on the ARGS line. The trailing output `out` is not listed.
Depends on: none
Tests: V1 max rel err 2.61e-15 / 2.86e-15 / 7.82e-16 | V2 max abs err 3.55e-15 / 1.78e-15 / 2.84e-14 (condition factor 1 in all three) | V3 ok (all three cases). The three cases are Earth-like, super-Earth and tight; 390 of 390 assertions pass.
Status: review
Judgement calls:
- **Adjoint signature:** the forward types the four observation parameters as `S` but documents them "not differentiated (R7)". The adjoint makes them `T M_obs, T sigma_M, T R_obs, T sigma_R` in their forward positions. This follows the verified precedents `rkf45_hnew_adj` (`T eps_rel`) and `llsq_term_adj` (`T t`).
- **Test drivers:** the drivers take only (M, R). Each case fixes the observations in the wrapper lambdas, as `test_rkf45_hnew.cpp` and `test_llsq_term.cpp` do.
- **No kink points:** the function is a smooth quadratic with no kink, so the V1 and V2/V3 hand-chosen points are the same list. It includes zero residuals (M == M_obs, R == R_obs, alone and together), points either side of the observation, and 4σ tails.
- **Doc comment wording:** the forward's comment says "the observations uniform". That doesn't apply to the adjoint as written, because under R7 the observations receive no adjoint. If someone later wants to calibrate the observations, the forward would have to change to mark them differentiated.

`check_stale.py` reports "registry OK" with no STALE (transitive) dependents; only the existing PENDING entries (eos_dP, eos_density and others) are listed. Nothing committed.