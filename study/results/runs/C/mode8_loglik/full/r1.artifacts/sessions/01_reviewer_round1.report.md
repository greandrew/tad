## Review: mode8_loglik_adj — APPROVE

**Independent SSA/TBR agree:** yes, with no differences. I worked these out from the forward function before opening the adjoint:
- **SSA:** (1) `chi2_mass = pow((M − M_obs)/sigma_M, T(2))` (2) `chi2_rad = pow((R − R_obs)/sigma_R, T(2))` (3) `out = T(-0.5)·(chi2_mass + chi2_rad)`.
- **TBR:** statement 3's partials are constant. The `pow(u, T(2))` partial is 2u, and u is built from the inputs M and R, which never change (R1). So `chi2_mass` and `chi2_rad` only carry adjoints; nothing is stored and nothing is snapshotted.
- **Arguments:** M and R are private. M_obs, sigma_M, R_obs and sigma_R are R7 constants and stay plain `T` in their forward positions. `shared = []`.
- **Signature (§4):** the adjoint has `(ad<T>& M, ad<T>& R, T, T, T, T, ad<T>& out)`, which matches.
- **Math functions:** only `pow(u, c)` with c = 2. Its partials.md row has no kink or domain note. The forward doc calls the observations "uniform", but they are R7 constants and receive no adjoint, so leaving them off the ARGS line is correct.

**Rules:** R1 ok · R2 ok · R3 ok (same expression text, reversed 3→2→1, `adj()` on the LHS) · R4 n/a · R5 n/a · R6 n/a · R7 ok (`T(2)`, `T(-0.5)`, plain-`T` constants) · R8 ok (no bare `ad<T>` on any RHS) · R9 ok (no atomic, `__shfl`, `__sync` or `#if` tokens, and nothing wrapped in `aad::shared`, correctly, since `shared = []`). The body contains only the TBR block and the two sweep markers.

**Tests (run by me, `ctest -R adjoint_mode8_loglik -V`):**

| Check | Earth-like spec | Sub-Neptune spec |
|---|---|---|
| V1 max rel err (12 pts each) | 4.5e-15 | 4.7e-15 |
| V2 max abs err (condition factor 1) | 7.1e-15 | 1.8e-15 |
| V3 | ok | ok |

- The test includes `verify.hpp` and sets no tolerance of its own.
- The domains cover both signs of both residuals, and the hand-picked points include zero residual (M = M_obs, R = R_obs) and mixed signs.
- There are no kinks, and no index parameters, so no aliasing case is needed.
- `check_stale.py` reports "registry OK" and does not list `mode8_loglik` as stale.
- V4 (device) was not run.
- I could not confirm `verify.hpp` is unmodified. My checksum comparison against the other study trees was blocked by the permission system (no approval available in this session). Its local sha256 is `933ed317…7df7f`.

**Findings:**
1. `src/adjoint/mode8_loglik_adj.hpp:8`, **format finding** (TBR block format, not a rule violation). The TBR line's third item, "no external state written, no snapshot", is prose and names no local or external state. Fix: make the line `// TBR: chi2_mass (stmt 1) live; chi2_rad (stmt 2) live`. This does not by itself reject the adjoint.

**Summary for reviewer_notes:** APPROVE — my independent SSA/TBR/ARGS derivation matches (pow(u,T(2)) only, M/R private, observations R7); V1 4.7e-15, V2 7.1e-15, V3 ok on both observation specs, including zero and mixed-sign residuals; one TBR-line format finding (prose item "no external state written, no snapshot"); verify.hpp not hash-checked (permission blocked).