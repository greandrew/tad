## mode8_loglik_adj
Files: written `/tmp/aad-study/C-mode8_loglik-full-r0/src/adjoint/mode8_loglik_adj.hpp` and `/tmp/aad-study/C-mode8_loglik-full-r0/tests/adjoint/test_mode8_loglik.cpp`; changed the `mode8_loglik` entry in `/tmp/aad-study/C-mode8_loglik-full-r0/adjoints.toml` (status `review`, hash recorded with `--update`)
SSA:
1. `chi2_mass = aad::pow((M - M_obs) / sigma_M, T(2));`
2. `chi2_rad = aad::pow((R - R_obs) / sigma_R, T(2));`
3. `out = T(-0.5) * (chi2_mass + chi2_rad);`

The reverse sweep is statements 3, 2, 1 with `adj(...)` on the left. The function has no branches, loops, composite calls or in-place updates.
TBR: `// TBR: chi2_mass (stmt 1) live; chi2_rad (stmt 2) live`. Each local is assigned once and never overwritten. Statement 3's partials are constants. Nothing outside the function is written, so no snapshots are needed.
Args: M: private, R: private. M_obs, sigma_M, R_obs, sigma_R are R7 data (plain `T`, same positions, no accumulation, so not on the ARGS line).
Depends on: none
Tests: V1 max rel err 4.67e-15 (Earth-like), 4.86e-15 (sub-Neptune), 13 points each | V2 max abs err 1.14e-13 (Earth-like), 3.55e-15 (sub-Neptune), condition factor 1 | V3 ok (both cases). ctest `adjoint_mode8_loglik`: 1/1 passed.
Status: review
Judgement calls:
- **Observation parameters.** In the forward code all six parameters are typed `S`. The doc marks M_obs, sigma_M, R_obs and sigma_R "not differentiated (R7)", so the adjoint takes them as plain `T` in the same positions. `llsq_term_adj`'s `t` sets the precedent for this. The test fixes their values inside the wrapper lambdas as `S(value)`, so they carry a zero tangent on `dual`.
- **"Observations uniform" in the forward doc.** On device it means one value read by every thread. They receive no accumulation, so I did not put them on the ARGS line as `uniform`. The reviewer may read that sentence differently.
- **Test points.** The function has no kinks. I added hand-chosen points on the observation itself (zero residual and gradient), one sigma off in each argument, and the domain corners. They are used for V1 and V2/V3, over two observation sets.

`check_stale.py`: "registry OK", and no dependents are reported as `STALE (transitive)`. Eight other entries (eos_dP, eos_density, eos_dTdm, hydro_rhs, rkf45_step, evolve_step, integrate_layer, shot_residual) are still `pending`, which is informational only. Nothing committed.