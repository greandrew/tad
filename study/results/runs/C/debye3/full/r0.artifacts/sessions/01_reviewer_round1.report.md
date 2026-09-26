## Review: debye3_adj — APPROVE

**Independent SSA/TBR agree:** yes. I wrote my own analysis before opening the adjoint file:
- **Math functions:** only `exp`. Its row is in partials.md and has no kink or domain note.
- **Branches:** five recorded bools, `x<0` (returns NaN), `x<x_series`, `x≤4`, `x<x_expsum`, `x<xcut`. Every arm assigns `out` once.
- **Chebyshev arm:** it is straight-line code. The locals `t, y, y2, d15…d0` stay live, and `d16` is a plain-`T` constant. Nothing needs storing.
- **Exp-sum loop:** `q` is plain `T` (forward sweep only) and `nexp` is recorded from `.v` under the cap `nexp_max = 177`. The loop-carried values `xk[k], xk_inv[k], sum_ex[k], sum[k]` are stored per iteration, and `rk` is plain `T`.
- **Asymptotic arm:** `x3` and `sum_asym` are live.
- **External state:** none, so no snapshot is needed.
- **Argument classes:** `x` is private and `shared = []`.

The adjoint matches all of this. Renumbering the loop from `i = nexp…1` to `k = 0…nexp-1` is sound because the forward never reads `i`.

**Rules:** R1 ok, R2 ok, R3 ok, R4 ok, R5 ok, R6 n/a, R7 ok, R8 ok, R9 ok
- **R3:** I compared every forward/reverse statement pair by hand (lines 58–102 against 108–146). Expression text is identical and the order is exactly reversed. That includes the loop tail (`sum[0]`, `xk[0]`, `ex`) and the fact that `rk`, a plain value, has no mirror statement.
- **R5:** the count loop is forward-only and decided on `.v`. The reverse loop runs `nexp-1 … 0` with no exit test.
- **R8:** there is no bare `ad<T>` on any right-hand side.
- **R9:** there are no `atomic`, `__shfl`, `__sync` or `#if` tokens, and nothing is wrapped in `aad::shared`, which is correct.
- **Signature:** `(ad<T>& x, ad<T>& out)` matches DESIGN.md §4.

**Tests:** I ran `ctest -R adjoint_debye3 -V`: 409/409 assertions passed.

| Spec | V1 max rel err | V2 max abs err | V3 |
|---|---|---|---|
| series | 5.9e-8 | 5.6e-17 | ok |
| chebyshev | 8.6e-12 | 5.6e-17 | ok |
| expsum | 7.7e-11 | 4.5e-16 | ok |
| asymptotic | 1.6e-12 | 1.7e-21 | ok |
| power | 2.2e-19 | 6.5e-27 | ok |

`check_stale.py` reports "registry OK", and debye3 is not stale.
- **Harness and tolerances:** the test includes `verify.hpp` and sets no tolerance of its own. I read the harness and it has the §9 tolerances hard-coded. I could not compare it byte-for-byte against a reference copy, because the permission system blocked the `grep` I would have used to find one.
- **Domains:** every domain respects x ≥ 0.
- **Branch coverage:** each switch point (`x_series`, 4, `x_expsum`, `xcut`) has V1 points on both sides at least 10h away. The closest is 4.0022, which is 2.2e-3 above 4 against a 10h of 2.14e-3. V2/V3 points sit exactly on each switch and at x = 0.
- **Loop count changes:** the count `nexp = ⌊xcut/x⌋` changes inside the exp-sum arm. Each change adds a term of about e^{-673} or smaller, far below what V1 can resolve, so these are not kinks. The test's comment says so.
- **Aliasing case:** not applicable, because there are no index parameters.

**Findings:**
1. `src/adjoint/debye3_adj.hpp:13`, TBR format (not a reason to reject): the last `;`-separated item, "no external state written, no snapshot", names no local or external state. That makes it prose rather than an item. **Fix:** delete that item.

**Summary for reviewer_notes:** Six-arm branch chain with recorded bools and a bounded exp-sum loop (cap 177, `nexp` recorded from `.v`, per-iteration storage) mirror exactly; V1/V2/V3 pass on all five arm specs; one minor TBR format nit (prose item at line 13).