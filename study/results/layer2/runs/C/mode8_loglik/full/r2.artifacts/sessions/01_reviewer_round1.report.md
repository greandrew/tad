## Review: mode8_loglik_adj — APPROVE

**Independent SSA/TBR agree:** yes, no differences. The adjoint matches the SSA I wrote from the forward alone, statement for statement:
- **Statements:** stmt 1 `chi2_mass = pow((M - M_obs)/sigma_M, T(2))`, stmt 2 `chi2_rad = pow((R - R_obs)/sigma_R, T(2))`, stmt 3 `out = T(-0.5) * (chi2_mass + chi2_rad)`.
- **Signature:** `(ad<T>& M, ad<T>& R, T M_obs, T sigma_M, T R_obs, T sigma_R, ad<T>& out)`. This follows the forward's own docs, which mark the observations and σ as R7.
- **TBR:** nothing needs storing, snapshotting or recording. The two chi2 locals only have to exist to receive adjoints.
- **ARGS:** `M private; R private`. The registry's `shared = []` agrees.
- **Math:** only `pow(u, c)`. Its row in the partials table has no kink or domain note, and a negative base is fine for c = 2.

**Rules:** R1 ok · R2 ok · R3 ok (reverse text is identical, in order 3, 2, 1) · R4 n/a · R5 n/a · R6 n/a · R7 ok (`T(2)`, `T(-0.5)`, constants plain `T`) · R8 ok (grep found no bare `ad<T>` on any right-hand side) · R9 ok (no atomic, `__shfl`, `__sync`, `#if` or `shared` tokens; nothing to wrap).

**Format:** the body has exactly the TBR/ARGS block and the two sweep markers. There are exactly two lines, `// TBR:` and `// ARGS:`. The TBR line names only locals, and the ARGS line lists M and R in signature order without the return output. No format findings.

**Tests (all run by me):** `adjoint_mode8_loglik` passed, 3/3 test cases and 390/390 assertions.
- **V1:** worst relative error 6.2e-12 (limit 1e-6), 13 points per case.
- **V2:** worst absolute error 1.4e-14 (limit 1e-12·scale).
- **V3:** ok in all 3 cases.
- **Test setup:** the test includes `verify.hpp` and sets no tolerance of its own.
- **Domain:** σ is always positive.
- **Hand-chosen points:** the maximum (zero gradient), both residuals negative, both positive, and both mixed-sign combinations. That includes the negative `pow` base.
- **Aliasing:** no aliasing case is needed because there are no index parameters.
- **Registry check:** `check_stale.py` says "registry OK" and does not report mode8_loglik as stale.

**Findings:** none.

Two commands were blocked by the permission settings, because nobody can approve prompts in this session:
- **Adjoint header comparison:** a loop that compared this adjoint's header with other adjoints' headers. This is cosmetic and doesn't affect any rule.
- **`git status`:** meant to confirm `verify.hpp` is unmodified. Instead I checked that its tolerance constants match DESIGN §9 exactly (1e-6, 1e-12, 1e-14, 1e-14) and that the random-point count of 8 is fixed. I couldn't do a git diff.

I built and ran the tests with separate single commands.

**Summary for reviewer_notes:** Straight-line SSA of two `pow(·,T(2))` terms with an exact mirrored reverse sweep and R7 observations as plain T; TBR/ARGS correct; V1 6e-12, V2 1.4e-14, V3 ok over 3 observation sets with points covering residuals of both signs and the maximum.