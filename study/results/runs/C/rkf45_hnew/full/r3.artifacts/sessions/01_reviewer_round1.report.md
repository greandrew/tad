## Review: rkf45_hnew_adj — APPROVE

I had to try building and testing twice: the first combined command was blocked by the permission system, so I ran `cmake --build build -j` and `ctest` separately. Both ran and all results below are from my own run.

Independent SSA/TBR agree: yes (no differences). My SSA before opening the adjoint:
- `D0..D2` = `eps_rel*abs(y[i]) + T(eps_abs)`, then `r0..r2` = `abs(err[i]) / abs(D_i)`.
- `rmax` = `max(max(max(T(dbl_min), r0), r1), r2)`.
- Two recorded bools on `rmax.v` (`> 1.1`, `< 0.5`), and three arms: shrink with `max(r, 0.2)*h`, grow with `max(min(r, 5), 1)*h`, or `+h`.
- Nothing needs storing or snapshotting, there is no loop and no external state; all locals stay live.
- h, y and err are private. eps_rel is a non-differentiated R7 constant. `out` is the scalar return, so it is not listed.
- Math used: abs, max, min, pow(u,c), `/`, `*`. All have rows in partials.md.
- Kinks: y_i = 0 and err_i = 0; ties between r_i; the branch jumps at 1.1 and 0.5; the shrink clamp at rmax = 4.5⁵ ≈ 1845.3; the grow clamp at 0.18⁶ ≈ 3.40e-5. `max(·,1)` can never be active inside the grow arm (r ≥ 1.01).

The adjoint matches this exactly:
- **Branches:** b1/b2 are computed once from `.v`. b2 is computed unconditionally, which gives the same result because b1 excludes it.
- **Arm locals:** `r_dec` and `r_inc` are declared ahead of the branch chain, as in the verified `piecewise_mix_adj`, and are only assigned and read on their own arm.
- **Reverse sweep:** each line uses the same expression text as its forward line, in reversed order.
- **Signature:** `(ad<T>& h, ad<T>(&y)[3], ad<T>(&err)[3], T eps_rel, ad<T>& out)` follows DESIGN §4.
- **Constants:** the constexpr scalars are allowed by §8 and only used as `T(...)`.

Rules: R1 ok R2 ok R3 ok R4 ok R5 n/a R6 n/a R7 ok R8 ok (grep clean) R9 ok (no device primitives; registry `shared = []` and nothing is wrapped)

Tests (my run): `adjoint_rkf45_hnew` passed, 1315/1315 assertions.
- The test includes `verify.hpp` only and sets no tolerance of its own.
- There are five specs (shrink, shrink clamped, grow, grow clamped, keep h). Each spec's domain keeps rmax inside its arm, with the dominant r_i at least 2× the others.
- V1 points exercise both abs arms (negative y1/e1 and e2 carry the derivative) and all sit well over 10h from every kink. Ties, the thresholds, y_i = 0, err_i = 0 and all-zero errors are covered by V2/V3 points. No aliasing case is needed because no argument is an index.

| Spec | V1 max rel err | V2 max abs err | V3 |
|---|---|---|---|
| shrink | 1.12e-7 | 2.98e-8 | ok |
| shrink clamped | 7.95e-13 | 2.8e-17 | ok |
| grow | 2.83e-9 | 0.03125 | ok |
| grow clamped | 4.3e-15 | 4.4e-16 | ok |
| keep h | 0 | 0 | ok |

The grow spec's V2 error of 0.03125 is against a scale of about 1e12–1e13 (the gradient in err goes like 1/err near err ≈ 1e-13), so it is about 1e-15 relative. Condition factor is 1 for every spec. `check_stale.py`: registry OK, rkf45_hnew not stale.

Findings:
1. `src/adjoint/rkf45_hnew_adj.hpp:11`, TBR format finding (not a rejection, but it needs fixing). The TBR line contains the item "no external state written, no snapshot", which is prose that names no local or external state. It also lists the constexpr constants `eps_abs, safety, dbl_min, ord`, which are not TBR items. Fix: `// TBR: D0, D1, D2 (stmts 1-3) live; r0, r1, r2 (stmts 4-6) live; rmax (stmt 7) live; b1, b2 recorded (R4); r_dec (stmt 8) live; r_inc (stmt 10) live`. The ARGS line is correct.
2. Note on the forward function, not the adjoint (no action for this review): with `S = float`, `S(dbl_min)` underflows to 0. So if all three errors are exactly zero, rmax is 0 and both the `dual<float>` tangent and the adjoint become NaN (0·inf inside pow and the division). The adjoint only mirrors the forward here; this only matters if a float device instantiation can ever see all-zero errors. In double, rmax is DBL_MIN and the result is finite (tested).

Summary for reviewer_notes: Mirror, recorded bools and signature correct, V1/V2/V3 pass on all five branch/clamp specs; one format finding: the TBR line has a prose item and lists the constexpr constants (line 11).