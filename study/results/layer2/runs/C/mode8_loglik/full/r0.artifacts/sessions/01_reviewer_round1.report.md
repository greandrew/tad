## Review: mode8_loglik_adj — APPROVE

I approve the adjoint. It matches my independent derivation line for line and passes V1, V2 and V3. There is one minor test issue, which is not grounds for rejection.

**Independent SSA/TBR agree:** yes. No differences.
- **SSA:** (1) `chi2_mass = pow((M−M_obs)/sigma_M, T(2))`; (2) `chi2_rad = pow((R−R_obs)/sigma_R, T(2))`; (3) `out = T(-0.5)*(chi2_mass+chi2_rad)`.
- **TBR:** The two chi2 locals are assigned once and live. The reverse sweep needs only M.v and R.v, which are inputs and live by R1. Nothing needs storing or snapshotting.
- **Args:** M and R are private. M_obs, sigma_M, R_obs and sigma_R are R7 constants: plain `T`, in place, not accumulated and not on the ARGS line. The registry's empty `shared = []` is correct.
- **Math:** `pow(u, c)` with c constant has partial c·u^(c−1). Its partials.md row has no kink or domain note, so no kink test points are required. The only domain constraint is σ > 0, and the test keeps σ fixed and positive.

**Rules:** R1 ok · R2 ok · R3 ok · R4 n/a · R5 n/a · R6 n/a · R7 ok · R8 ok · R9 ok
- **Structure:** The body is exactly the TBR/ARGS lines, the forward-sweep marker, 3 statements, the reverse-sweep marker and 3 statements. Each reverse statement has the same expression text as its forward counterpart, in reverse order, with `adj()` on the LHS (`src/adjoint/mode8_loglik_adj.hpp:11-17`).
- **Signature:** `(ad<T>& M, ad<T>& R, T M_obs, T sigma_M, T R_obs, T sigma_R, ad<T>& out)` follows the §4 mapping and order.
- **Constants:** The literals are `T(2)` and `T(-0.5)`.
- **Greps:** The R8 patterns (`= [a-z_]*;`, `= [a-z_]*\[`) found nothing. There are no `atomic`, `__shfl`, `__sync` or `#if` tokens, no `aad::shared` wrapping, and no bare `std::`.
- **Format:** The TBR line (`chi2_mass (stmt 1) live; chi2_rad (stmt 2) live`) and ARGS line (`M private; R private`) are exactly two lines, list no inputs on the TBR line and leave the scalar output off the ARGS line.

**Test file:** It includes `verify.hpp`, which looks intact: tolerances exist only in `tol::`. The test states no tolerance of its own. It calls the `v1`/`v2`/`v3` drivers through wrapper lambdas that fix the R7 observations. That is the right approach, because the macro form would treat every argument as differentiated. It covers 3 observation cases and hand-chosen points on both sides of the observation (u < 0 and u > 0) plus u = 0. No kinks exist and no index parameters exist, so no aliasing case is needed.

**Tests (my run, `ctest -R adjoint_mode8_loglik -V`):** 330/330 assertions passed; `check_stale.py`: registry OK.

| Check | Earth-like | super-Earth | wide sigma |
|---|---|---|---|
| V1 max rel err (11 points each) | 7.4e-12 | 7.6e-11 | 4.0e-11 |
| V2 max abs err | 2.3e-13 (relative to scale) | 1.4e-14 | 5.6e-17 |
| V3 | ok | ok | ok |

V4 is n/a in this host build.

**Findings:**
1. **Some hand-chosen test points fall outside the declared domain.** This is a test finding, not a rule violation, and it does not affect correctness.
   - **Where:** `tests/adjoint/test_mode8_loglik.cpp:42-43,55`, "wide sigma" case (M_obs=3.0, σ_M=2.0, R_obs=1.4, σ_R=0.5).
   - **What:** `m_lo_r_hi` gives M = 0.0 (the domain is [0.3, 12]) and R = 3.4 (the domain is [0.5, 2.5]). `m_hi_r_lo` gives R = 0.4.
   - **Impact:** The function has no constraint on M or R, and the FD step comes from the domain magnitude, so results are unaffected. But the declared domain and the hand-chosen points disagree.
   - **Fix:** Scale the offsets per case so every point stays inside the domain, e.g. `clamp` to the domain or use σ multiples that fit. Alternatively, widen the declared domain to cover them.

**Summary for reviewer_notes:** SSA/TBR/ARGS match my independent derivation; R1–R9 and signature ok; V1 ≤7.6e-11, V2 ≤2.3e-13, V3 ok on 3 cases; minor: "wide sigma" test points (M=0, R=0.4/3.4) lie outside the declared domain.