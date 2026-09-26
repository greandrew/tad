## Review: debye3_adj — APPROVE

**Independent SSA/TBR agree:** yes. Before opening the adjoint I worked out the forward myself:
- **Branches:** five recorded bools from `x.v` (x < 0 → NaN, series, Chebyshev, exp-sum, asymptotic, else 1/x³).
- **Chebyshev locals:** `d16` is a constant, so it stays plain `T` and has no mirror. `t`, `y`, `y2` and `d15…d0` are live `ad<T>` locals.
- **Exp-sum loop:** it is a bounded loop. The count is decided from `q = xcut/x.v` (plain `T`), capped at 177 and recorded once in `n`. `sum` and `xk` carry state between iterations, so they need per-iteration storage, along with `xk_inv`. `rk` is plain `T` stored per iteration and has no mirror. `ex` is one live local.
- **Asymptotic branch:** `x3` and `sum` are live.
- **Arguments:** `x` private. The return value `out` is seeded, so it is not listed.
- **Math functions:** only `exp`. Its row in partials.md has no kink or domain note.

The adjoint's one structural difference is that it pulls the first loop iteration out ahead of the loop, so the constant starting sum is a plain `T sum0` rather than an `ad<T>` holding a constant. This is valid because n ≥ 20 whenever x < x_expsum (xcut/35.35 ≈ 20.04), and the reverse sweep mirrors it exactly. I accept it.

**Rules:** R1 ok, R2 ok, R3 ok, R4 ok, R5 ok, R6 n/a, R7 ok, R8 ok, R9 ok
- **R3:** checked statement by statement. The expression text is the same in both sweeps, in reversed order, and the bools are reused, not re-evaluated.
- **R5:** `n` is recorded once from `.v` under the cap `nexp_max`, the reverse loop runs `n-1 … 1` and then the pulled-out iteration 0 with no exit test, and the arrays are sized to the cap.
- **R8 and R9:** I checked these by reading the file, not with the grep commands (I kept Bash to building and testing). I found no bare `ad<T>` on any right-hand side, and no atomics, warp intrinsics or `#if`. The registry's `shared` list is empty and nothing is wrapped in `aad::shared`.
- **Signature:** `(ad<T>& x, ad<T>& out)` matches DESIGN.md §4.

**Tests (run by me):** `ctest -R adjoint_debye3` passed, 313 of 313 assertions.
- **V1 max relative error:** Chebyshev 4.5e-12, exp-sum 2.2e-11, asymptotic 1.7e-12, far 5.6e-18.
- **V2 max absolute error:** ≤ 2.6e-16 in every region.
- **V3:** ok in all four regions.
- **Registry:** `check_stale.py` reports OK.

**Test review:**
- **Harness and tolerances:** the test includes `verify.hpp` and states no tolerance of its own. The harness content matches the canonical copy (tolerances only in `tol::`). I couldn't compare checksums against other study trees because that command was denied.
- **Domain:** all four regions stay within x ≥ 0.
- **Distance from branch points:** I recomputed the spacing and every V1 point is at least 10h from each branch threshold.
- **Points on the branch points:** V2/V3 points sit exactly on x_series, 4, x_expsum and xcut, and on a loop-count change (xcut/100).
- **Loop-count changes:** these are correctly treated as not being kinks, since the term that appears or drops out is about 1e-307.
- **Aliasing case:** not applicable, because there are no index parameters.

**Findings:**
1. **src/adjoint/debye3_adj.hpp:14, TBR format finding.** The last item, `no external state written, no snapshot`, is a note, not a local or external state. It is prose beyond the `;`-separated items. **Fix:** delete that item. The line should end at `x3, sum5 (stmts 46-47) live`.
2. **tests/adjoint/test_debye3.cpp:10, informational.** The comment gives `x_series = 2.107e-8`, but the actual value is 2·√2·2⁻²⁶ ≈ 4.215e-8. The code uses the correct `k_x_series`, and the point 1e-8 is still in the series region. **Fix:** correct the comment.
3. **tests/adjoint/test_debye3.cpp:19–20, informational.** The comment says V1 can't be used below x_series because "h ≥ x would step below 0". That's not the reason: with a domain of [0, 2e-8], h would be about 1.2e-13. The real reason is cancellation — rounding error of about 1e-16 divided by 2h gives about 5e-4, far above V1's 1e-6. The conclusion is still right, and V2 at x = 0 and x = 1e-8 does check that branch's adjoint against the dual-number tangent. **Fix:** correct the reason given in the comment.

None of these findings is a rule violation.

**Summary for reviewer_notes:** Independent SSA/TBR agree; R1–R9 ok (bounded exp-sum loop with first iteration pulled out ahead of the loop, n recorded from xcut/x.v, cap 177); V1 ≤ 2.2e-11, V2 ≤ 2.6e-16, V3 ok in all four regions; format finding: remove the non-local item "no external state written, no snapshot" from the TBR line; test comment says x_series 2.107e-8, actual 4.215e-8.