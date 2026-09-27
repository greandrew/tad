## Review: mode8_loglik_adj — APPROVE

**Independent SSA/TBR agree:** yes, no differences. My SSA before reading the adjoint was `chi2_mass = pow((M-M_obs)/sigma_M, T(2))`; `chi2_rad = pow((R-R_obs)/sigma_R, T(2))`; `out = T(-0.5)*(chi2_mass+chi2_rad)`. The only partials needed are the constant −0.5 and `2u`, which uses only the inputs and R7 constants, so nothing has to be stored or snapshotted. M and R are private; `M_obs`, `sigma_M`, `R_obs` and `sigma_R` are R7 constants with no accumulation. The registry `shared` list is empty. The only math function is `pow(u, c)`, whose `partials.md` row has no kink or domain note. `op_pow::dl` computes `b·pow(a, b−1)`, which is well-defined at u = 0 and for negative u.

**Rules:** R1 ok · R2 ok · R3 ok · R4 n/a · R5 n/a · R6 n/a · R7 ok · R8 ok · R9 ok
- **R1:** each local and `out` is assigned once, and M and R are never assigned.
- **R3:** the reverse statements at lines 15–17 repeat the text of lines 11–13 exactly, in reverse order.
- **R7:** the constants are plain `T` in their forward positions, and the literals are written `T(2)` and `T(-0.5)`.
- **R8 and R9:** the greps for `= [a-z_]*;`, `= [a-z_]*\[`, `atomic`, `__shfl`, `__sync` and `#if` found nothing.
- **R9 shared list:** it is empty and nothing is wrapped in `aad::shared`.
- **Signature (§4):** `(ad<T>& M, ad<T>& R, T M_obs, T sigma_M, T R_obs, T sigma_R, ad<T>& out)`, which is correct.
- **Body shape:** the TBR block, `// ---- forward sweep ----` and `// ---- reverse sweep ----`, with nothing else.
- **TBR block:** exactly two lines. The TBR line lists only the locals. The ARGS line reads `M private; R private`: inputs in order, no R7 constants, no scalar output.

**Tests:** I ran `ctest -R adjoint_mode8_loglik$ -V` after a fresh build. All 6 test cases and all 260 assertions passed.

| Configuration | V1 max rel err (13 points) | V2 max abs err | V3 |
|---|---|---|---|
| A (`M_obs=5`, `sigma_M=0.5`, `R_obs=1.6`, `sigma_R=0.1`) | 8.76e-12 | 7.1e-15 | ok |
| B, tight (`M_obs=1`, `sigma_M=0.05`, `R_obs=1`, `sigma_R=0.02`) | 4.66e-11 | 2.3e-13 (within 1e-12·scale) | ok |

- **Test file:** it includes `verify.hpp` unmodified and sets no tolerances of its own. `verify.hpp` predates the test, and its constants match §9.
- **Domain and points:** σ > 0 throughout. The hand-chosen points include u = 0 (the observation itself) and residuals of both signs. There are no kinks and no index parameters, so no aliasing case is needed.
- **Registry:** `check_stale.py` reports `registry OK`.
- **V4:** not run. No CUDA build tree is configured, and the only device test that mentions this function (`tests/cuda/test_device_tierC_primal.cu`) exercises the forward function, not the adjoint.

**Findings:** none.

**Summary for reviewer_notes:** Straight-line SSA matches an independent derivation; M and R private, 4 R7 constants as plain T; R1–R9 clean, TBR/ARGS format ok; V1 ≤ 4.7e-11, V2 ≤ 2.3e-13, V3 ok on 2 configs incl. u=0 points; V4 not run (no CUDA tree).