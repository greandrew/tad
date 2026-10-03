## Review: mode8_loglik_adj — APPROVE

The adjoint matches my own derivation statement for statement, all three verification checks pass, and there are no rule violations. There is one minor format issue in the TBR comment (below). I could not confirm that `tests/adjoint/verify.hpp` is unmodified, because the command that would have compared it with other copies needed approval and none is available in this session.

**Independent SSA/TBR agree:** yes (no differences)
- My SSA:
  1. `chi2_mass = pow((M − M_obs)/sigma_M, T(2))`
  2. `chi2_rad = pow((R − R_obs)/sigma_R, T(2))`
  3. `out = T(-0.5)*(chi2_mass + chi2_rad)`
- TBR: `chi2_mass` and `chi2_rad` are live. The only other values the reverse sweep needs are the inputs `M` and `R`, which are never reassigned (R1). No external state is written, so nothing needs storing or snapshotting.
- Arguments: `M` and `R` are private. `M_obs`, `sigma_M`, `R_obs` and `sigma_R` are R7 constants (plain `T`, kept in their forward positions), so they get no adjoint and are not on the ARGS line. Nothing is shared, which matches the registry's `shared = []`.
- Math functions: only `pow(u, c)`. Its row exists in partials.md and has no kink note. The implementation's partial `dl = c·pow(u, c−1)` is well defined at u = 0 and for u < 0, so no kink test points are needed.

**Rules:** R1 ok · R2 ok · R3 ok · R4 n/a · R5 n/a · R6 n/a · R7 ok · R8 ok · R9 ok
- R3: reverse lines 16–18 have the same expression text as forward lines 12–14, in reverse order.
- R7: literals are written `T(2)` and `T(-0.5)`; the constants are plain `T`.
- R8: there is no bare `ad<T>` on any RHS.
- R9: there are no device primitives, and nothing is wrapped in `aad::shared` (correct, since `shared = []`).
- The signature follows DESIGN §4: `(ad<T>& M, ad<T>& R, T M_obs, T sigma_M, T R_obs, T sigma_R, ad<T>& out)`.
- The body contains exactly the TBR block and the two sweep markers.

**Tests (as I ran them):** `cmake --build build -j` was up to date and the test target was rebuilt. `ctest -R adjoint_mode8_loglik -V` gave 3 test cases and 390 assertions, all passing:
- **V1:** max relative error 2.6e-15 (Earth-like), 2.9e-15 (super-Earth), 7.8e-16 (tight), 13 points each.
- **V2:** max absolute error 3.6e-15, 1.8e-15, 2.8e-14, condition factor 1.
- **V3:** ok for all 3 cases.
- **Test file:** it includes `verify.hpp` and sets no tolerance of its own. The constants in `verify.hpp` (1e-6, 1e-12, 1e-14, 1e-14) match DESIGN §9.
- **Domain and hand-chosen points:** every σ > 0. Each case has hand-chosen points with zero residual (M = M_obs and/or R = R_obs), points on both sides of the observation, and 4σ tails, all inside the declared ranges. There are no kinks, and no index arguments, so no aliasing case is needed.
- **Registry:** `tools/check_stale.py` reports "registry OK".

**Findings:**
1. `src/adjoint/mode8_loglik_adj.hpp:9` — TBR-block format (normative format, `aad-semantics`). The item "no external state written, no snapshot" is prose, not a local or external-state item. Fix: `// TBR: chi2_mass (stmt 1) live; chi2_rad (stmt 2) live`. This alone does not reject the adjoint.

**Summary for reviewer_notes:** APPROVE — SSA/TBR/ARGS agree with independent derivation (R7 observations as plain T, M/R private); V1 2.9e-15, V2 2.8e-14, V3 ok on 3 observation cases incl. zero-residual points; minor TBR-line format finding (prose item); verify.hpp not hash-checked (permission blocked).