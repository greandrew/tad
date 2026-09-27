## Review: mode8_loglik_adj — APPROVE

**Independent SSA/TBR agree:** yes, no differences. I wrote down my own SSA, TBR and ARGS before opening the adjoint:
- **SSA:** `chi2_mass = pow((M - M_obs)/sigma_M, T(2))`, then `chi2_rad = pow((R - R_obs)/sigma_R, T(2))`, then `out = T(-0.5)*(chi2_mass + chi2_rad)`.
- **TBR:** the two chi2 locals must exist for the reverse sweep. Nothing needs to be stored or snapshotted, since the pow partials only read the inputs M and R.
- **ARGS:** M private; R private. The observations and sigmas are plain `T` under R7, so they get no accumulation. The scalar return is not listed.
- **Math functions:** only `pow(u, c)` with c = 2. Its row in partials.md has no kink or domain note. The partial `2u` is fine for u ≤ 0.

The adjoint matches all of this exactly.

**Rules:** R1 ok · R2 ok · R3 ok · R4 n/a · R5 n/a · R6 n/a · R7 ok · R8 ok · R9 ok
- **R3:** the reverse lines 15–17 of `src/adjoint/mode8_loglik_adj.hpp` use the same expression text as forward lines 11–13, in reversed order, with `adj()` on the left-hand side.
- **R7:** the literals are `T(2)` and `T(-0.5)`, and the four observation arguments are plain `T` in their forward positions.
- **R8:** there is no bare `ad<T>` on any right-hand side.
- **R9:** the registry's `shared` list is `[]`, and the file has no `aad::shared`, atomics, warp intrinsics or `#if`.
- **Signature (DESIGN §4):** `(ad& M, ad& R, T M_obs, T sigma_M, T R_obs, T sigma_R, ad& out)` is correct.
- **Body format:** exactly the TBR block, then `// ---- forward sweep ----`, then `// ---- reverse sweep ----`. The TBR and ARGS lines follow the normative format: two lines, locals only on TBR, inputs in signature order on ARGS, no output listed. The two `//` header comments sit above `#pragma once`, outside the body, and are not Doxygen.

**Test (`tests/adjoint/test_mode8_loglik.cpp`):**
- It includes `verify.hpp` and sets no tolerance of its own.
- The domain is M ∈ [0.1, 20] and R ∈ [0.3, 4]. The sigmas are positive constants, which meets σ > 0.
- The hand-chosen points cover a zero residual (the pow base u = 0) and residuals of both signs, all inside the domain, for three sets of observations.
- There are no kinks, and no index parameters, so no aliasing case is needed.

**Tests, as run by me (host tree `build`, after a full rebuild):**
- **V1** (11 points per case): max relative error 2.1e-11 (earth), 4.2e-12 (super-earth), 9.5e-12 (mini-neptune). Pass.
- **V2:** max absolute error 3.4e-13, 1.4e-14 and 1.4e-14. Pass.
- **V3:** ok for all 3 cases. Overall 330/330 assertions passed.
- **V4** (device) was not run: this tree has no CUDA configuration.

**Blocked:**
- A `find … -exec` command was denied automatically, because this session has no way to answer a permission prompt. I located the files by other means.
- I couldn't check `verify.hpp` against a pinned copy. There is no git repository here, and the checksum command was denied because Bash is limited to building and running tests. On reading, it contains the standard drivers with the §9 tolerances hard-coded.

**Findings:** none.

**Summary for reviewer_notes:** Mirror of the 3-statement SSA is exact (two pow(u,T(2)) plus a constant-scaled sum). Observations are R7 plain T, TBR/ARGS format is correct, no rule violations. V1 max 2.1e-11, V2 max 3.4e-13, V3 ok; V4 not run.