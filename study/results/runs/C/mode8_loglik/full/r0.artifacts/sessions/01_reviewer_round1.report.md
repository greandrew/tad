## Review: mode8_loglik_adj — APPROVE

I'm approving it: the adjoint matches my own derivation statement for statement, breaks no rule, and passes V1, V2 and V3 as I ran them.

Two tool calls were denied by the permission system: a directory listing / registry grep, and a timestamp listing of `verify.hpp`. I got what I needed by reading the files directly. The one thing I couldn't do was prove `verify.hpp` is unmodified, because this directory isn't a git repository. I read its header and driver code instead; they match DESIGN.md §9 exactly (tolerances 1e-6 / 1e-12 / 10·d / 1e-14, 8 random points), and the test includes it without changes.

Independent SSA/TBR agree: **yes**, no differences. Before opening the adjoint I derived the same three forward statements, the same mirrored reverse sweep, and the same result: nothing to store or snapshot. The pow partials `2·u` are recomputed from M and R, which are never reassigned. The y statement's partials are the constant −0.5, so chi2_mass and chi2_rad only carry adjoints. Arguments: M and R private; M_obs, sigma_M, R_obs, sigma_R are plain `T` constants, as the forward's own doc says. The only math function is `pow(u, c)`, whose partials.md row has no kink or domain note.

Rules: R1 ok · R2 ok · R3 ok · R4 n/a · R5 n/a · R6 n/a · R7 ok · R8 ok · R9 ok
- **Body:** the TBR line, the ARGS line, `// ---- forward sweep ----` (3 statements), `// ---- reverse sweep ----` (3 statements), and nothing else.
- **Mirror (R3):** each reverse statement uses the same expression text as its forward statement, in reverse order, with `adj()` on the left.
- **Constants (R7):** the literals are written `T(2)` and `T(-0.5)`.
- **R8 / R9:** nothing on any right-hand side is a bare `ad<T>`, and there are no atomics, warp intrinsics or `#if`. The registry's `shared = []` matches: nothing is wrapped in `aad::shared`.
- **Signature (§4):** `(ad<T>& M, ad<T>& R, T M_obs, T sigma_M, T R_obs, T sigma_R, ad<T>& out)`. Positions are kept and the output is last.
- **TBR / ARGS format:** exactly two lines. The TBR line names only locals; the ARGS line reads `M private; R private` and correctly leaves out `out`.

Tests (my run, `ctest -R adjoint_mode8_loglik -V`, Release build):
- **V1:** max relative error 4.67e-15 (Earth-like case), 4.86e-15 (sub-Neptune), 13 points each.
- **V2:** max absolute error 1.14e-13 (Earth-like), 3.55e-15 (sub-Neptune), condition factor 1.
- **V3:** ok for both cases.
- 260/260 assertions passed.
- **Test coverage:**
  - The σ values are fixed and positive.
  - There are no kinks, so no V1 kink points are needed.
  - The random points include masses and radii on both sides of the observed values, so the pow base is sometimes negative.
  - The hand-chosen points include the observation itself, where the gradient is zero.
  - No indices are parameters, so no aliasing case is needed.

Findings: none.

One thing outside the adjoint: the forward's doc comment (`src/forward/tierC/mode8_loglik.hpp:16`) says "the observations uniform". Under §8, "uniform" is a class for arguments that receive an adjoint. The same comment (lines 21–24) calls the observations R7 constants, which is how the adjoint treats them. Consider changing line 16 to "the observations are R7 constants (plain `T`, no adjoint)". Doc comments sit above the `AAD-FORWARD-BEGIN` marker, so this won't change the hash.

Summary for reviewer_notes: Matches my independent SSA/TBR exactly (two pow locals, nothing stored); R1–R9 clean, TBR/ARGS in format; V1 4.9e-15, V2 1.1e-13 (factor 1), V3 ok on both observation sets.