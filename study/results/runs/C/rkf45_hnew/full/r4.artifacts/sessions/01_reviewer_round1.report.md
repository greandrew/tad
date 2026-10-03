## Review: rkf45_hnew_adj — APPROVE

**Independent SSA/TBR agree:** yes. Before opening the adjoint I derived it myself from the forward:
- **SSA:** `D0..D2 = eps_rel·abs(y_i) + T(1e-15)`, then `r_i = abs(err_i)/abs(D_i)`, then `rmax` as a chain of `max` starting from `T(dbl_min)`.
- **Branches:** two recorded bools from `rmax.v`, `> 1.1` and `< 0.5`.
- **Arms:** the decrease arm is `r = safety/pow(rmax, 1/5)` then `out = max(r, 0.2)·h`. The increase arm is `r = safety/pow(rmax, 1/6)` then `out = max(min(r, 5), 1)·h`. Otherwise `out = +h`.
- **TBR:** every local stays live and is single-assignment. No external state is written, nothing needs storing or snapshotting, and there are no loops.
- **Arguments:** `h`, `y` and `err` are private. `eps_rel` is not differentiated (R7). The registry's `shared` list is empty, which is correct.
- **Math functions:** `abs`, `max`, `min`, `pow(u, c)` and `/` all have rows in `partials.md`.
- **Kinks I expected tests for:** `y_i = 0` and `err_i = 0` (abs), ties between the `r_i`, all `err = 0` (`rmax = DBL_MIN`), the branch points `rmax = 1.1` and `0.5`, the decrease clamp at `rmax = 4.5^5 ≈ 1845.28`, and the increase clamp at `rmax = 0.18^6 ≈ 3.40e-5`. The `max(·, 1)` limit can never be active, because `r ≥ 0.9·0.5^(-1/6) ≈ 1.01`.

The adjoint matches all of this.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 n/a · R6 n/a · R7 ok · R8 ok · R9 ok
- **R1:** `r` is declared once before the branch chain and assigned exactly once in the two arms that use it. `ad<T>` sets `.a` to 0 on construction (`include/aad/ad.hpp:24-27`), so `r` starts clean. `out` is assigned once on every path, and no input is assigned.
- **R3:** The reverse sweep (lines 38–53) mirrors the forward sweep with identical expression text in reversed order, including the order inside each arm. `return h` becomes `out = +h` ↔ `adj(out) = +h`.
- **R4:** `b1` and `b2` are computed once from `rmax.v` and reused in the reverse sweep, not recomputed. A NaN `rmax` takes the "unchanged" path, as in the forward.
- **R7 / R8 / R9:** constants are written `T(...)`; there is no bare `ad<T>` on any right-hand side; there are no device primitives and no `aad::shared` calls.
- **Signature:** `(ad& h, ad (&y)[3], ad (&err)[3], T eps_rel, ad& out)` matches DESIGN §4.
- **ARGS line:** `h private; y private; err private` is in signature order, leaves out `eps_rel` and the return output, and is correct.

**Tests (run by me, `ctest -R adjoint_rkf45_hnew -V`):** passed, 1546/1546 assertions.
- **V1:** largest relative error per regime: decrease 1.1e-9, decrease clamped 5.6e-10, unchanged 0, increase 6.2e-9, increase clamped 1.2e-11, eps_abs 7.6e-11.
- **V2:** passed in every regime with condition factor 1. The absolute error of 1 in the eps_abs regime is relative to gradients of order 1/1e-15, so it is well inside the scaled bound.
- **V3:** ok in all six regimes.
- **Registry check** (`tools/check_stale.py`): "registry OK".
- **Test file:** it includes `verify.hpp` and sets no tolerance of its own. The domains keep `h > 0`, and each regime has its own spec so random points stay clear of the thresholds.
- **Kink coverage:** V1 has hand-chosen points on both sides of every threshold, at least 10h away: 1.2 / 1.05, 0.55 / 0.45, 1700 / 2000 and 2.5e-5 / 5e-5, plus sign flips. V2/V3 points sit on the kinks themselves: `y = 0`, `e = 0`, all `e = 0`, exact two- and three-way ties, and `rmax` at about 1.1, 0.5, 1845.28 and 3.4e-5.
- **Aliasing case:** n/a, since no index is a parameter.
- **V4:** not run; this review covers the host tests only.
- **Not checked:** I couldn't confirm that `verify.hpp` is unmodified. The command comparing file timestamps needed approval and was blocked, and the directory is not a git repository, so there's nothing to diff against.

**Findings:**
1. **`src/adjoint/rkf45_hnew_adj.hpp:11`, TBR-line format finding (does not by itself reject).** The line has two items that don't name live locals or external state:
   - "eps_abs, safety, dbl_min, ord R7 constexpr constants": these are compile-time constants, not values the reverse sweep needs.
   - "no external state written, no snapshot": this is prose.

   **Fix:** reduce the line to `// TBR: D0, D1, D2 (stmts 1-3) live; r0, r1, r2 (stmts 4-6) live; rmax (stmt 7) live; b1, b2 recorded once from rmax.v (R4); r (stmt 8, one assignment per arm) live`.

**Summary for reviewer_notes:** APPROVE — the adjoint mirrors the forward exactly (recorded branches b1/b2, arm-local r assigned once per path, +h copy); V1/V2/V3 pass in all 6 regimes with every threshold and clamp kink covered. One non-blocking format finding: the TBR line lists constexpr constants and a prose item.