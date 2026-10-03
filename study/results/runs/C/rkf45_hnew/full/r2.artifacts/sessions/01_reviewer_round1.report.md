## Review: rkf45_hnew_adj — APPROVE

**Independent SSA/TBR agree:** yes. I wrote my analysis before reading the adjoint. The one difference is harmless: I split the running maximum into intermediate locals, while the adjoint keeps it as one nested `aad::max(...)` expression. The ties are resolved inside each node and re-evaluated on unchanged values, so the result is the same.
- **SSA:** D0–D2, then r0–r2, then rmax.
- **Recorded bools:** `b1 = rmax.v > 1.1` and `b2 = rmax.v < 0.5`.
- **Arms:** `rdec` feeds `out` in the shrink arm, `rinc` feeds `out` in the growth arm, and `out = +h` otherwise.
- **TBR:** nothing is overwritten and there is no external state, so no snapshot or storage is needed.
- **ARGS:** h, y and err are private; eps_rel is R7.
- **Math functions:** abs, max, min, pow(u,c), `/`, `*`, `+` all have rows in partials.md.
- **Kinks:**
  - abs at y_i = 0 and err_i = 0.
  - Ties in the maximum.
  - The branch jumps at rmax = 1.1 and 0.5.
  - The shrink limit at rmax = 4.5⁵ ≈ 1845.3.
  - The growth limit at rmax = 0.18⁶ ≈ 3.40e-5.
  - The floor at 1 is never reached.
  - abs(D_i) never changes arm, because D_i > 0.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 n/a · R6 n/a · R7 ok · R8 ok · R9 ok
- **R1:** `rdec` and `rinc` are declared before the branch and assigned only in their own arm. `ad<T>{}` starts with `.a = 0` (`ad.hpp:24-25`), so this is safe.
- **R3:** the arms are mirrored as blocks under the same b1/b2, and every expression is copied exactly.
- **R4:** b1 and b2 are computed from `.v` and never re-evaluated.
- **R8:** nothing bare appears on a right-hand side; the else arm uses `out = +h`.
- **R9:** registry `shared = []`, and there is no `aad::shared` in the file.
- **Signature (§4):** `(ad<T>& h, ad<T> (&y)[3], ad<T> (&err)[3], T eps_rel, ad<T>& out)` is correct.

**Tests:** I built and ran `ctest -R adjoint_rkf45_hnew -V`. All 3 test cases (1649 assertions) passed.
- **V1:** max relative error 2.85e-10 across the 7 cases (0 in "unchanged").
- **V2:** absolute errors are at most 2.3e-10 in the unit-scale cases. They are 2.6e5 and 4.1e11 in the cgs cases; that is only because h ≈ 1e21–1e22 makes the scale huge, it is about 1e-16 relative, and the harness passes it. The condition factor is 1 everywhere.
- **V3:** ok in all 7 cases.
- **Test file:** it includes `verify.hpp` and states no tolerance of its own. The harness constants match DESIGN §9.
- **Domains:** each case keeps one r_i dominant and keeps eps_rel > 0.
- **Hand-chosen V1 points:** they sit on both sides of 1.1, 0.5, 1845.3 and 3.40e-5, with each r_i dominant in turn and both signs of abs covered. With the harness step h = cbrt(ε)·max(|x|, |lo|, |hi|), each is at least about 8× the 10h limit from its kink.
- **Exact boundaries:** ties, exact thresholds and all-zero errors (rmax = DBL_MIN) are tested in V2/V3 only, which is correct.
- **Aliasing case:** not needed, because no index is a parameter.

**Findings:**
1. `src/adjoint/rkf45_hnew_adj.hpp:11`, format finding (TBR block format): the TBR line ends with a prose item, "no external state written, no snapshot", that names no local or external state. It also lists the constexpr constants eps_abs, safety, dbl_min and ord, which have no liveness to record. **Fix:** delete the prose item and the constants item, so the line reads `// TBR: D0, D1, D2 (stmts 1-3) live; r0, r1, r2 (stmts 4-6) live; rmax (stmt 7) live; b1, b2 recorded from rmax.v (R4); rdec (stmt 10, b1 arm) live; rinc (stmt 12, b2 arm) live`. This does not by itself justify a rejection.
2. `src/adjoint/rkf45_hnew_adj.hpp:2-5`: there is a four-line explanatory comment above the template. It is outside the body, so it breaks no rule, but it goes beyond the one-line header used by other adjoints (e.g. `clamp_pow_adj.hpp:1`). Optional: trim it to one line.

**Blocked checks:** I could not confirm that `tests/adjoint/verify.hpp` is byte-for-byte unmodified. My commands to checksum it and compare timestamps were denied by the permission policy, and there is no git history to diff against. I checked its tolerance constants against DESIGN §9 instead, and they match. My first combined configure/build/test command was also denied; I re-ran the build and the test as separate commands, and both succeeded.

**Summary for reviewer_notes:** Independent SSA/TBR agree; R1–R9 clean (branch chain b1/b2 recorded from rmax.v, arms mirrored as blocks, `out = +h`); V1 ≤ 2.9e-10, V2 passes (cgs absolute errors come from the 1e22 scale), V3 ok in 7 cases with points around every threshold and limit; one TBR-line format finding (a prose item and the constexpr constants listed).