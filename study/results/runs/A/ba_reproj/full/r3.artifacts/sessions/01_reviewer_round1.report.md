## Review: ba_reproj_adj — APPROVE

I recommend setting `ba_reproj` to `verified`. I found no rule violations and all three tests pass on my run.

**Independent SSA/TBR agree:** yes. The adjoint matches my own derivation from the forward function:
- **SSA:** 19 statements, with `b1 = (theta2.v > T(0))` recorded once. The branch-only locals (`theta, c, s, v0, v1, v2, vp`) and `y0..y2` are declared before the branch. That is safe because `ad<T>` starts with `.a == 0` (`ad.hpp:25`).
- **TBR:** every local is SSA and live, so nothing is stored per iteration and nothing is snapshotted. `err` is a pure output array.
- **ARGS:** `cam` and `X` are shared-scattered, `w` is private, `err` is private. `feat` is R7 data (`const T (&)[2]`, no adjoint). This matches the registry's `shared = ["cam", "X"]` list.
- **Math functions:** sqrt, cos, sin all have rows in `partials.md`. sqrt's infinite partial at 0 can't be reached because the `theta2 > 0` branch guards it.

**Rules:** R1 ok R2 ok R3 ok R4 ok R5 n/a R6 n/a R7 ok R8 ok R9 ok
- **R3:** the reverse order is `err1, err0, dist, rsq, u1, u0`, then the branch (`y2, y1, y0, vp, v2, v1, v0, s, c, theta` or `y2, y1, y0`), then `theta2, p2, p1, p0`. Every expression is textually identical to its forward line, and the same `b1` is used.
- **R8:** the grep for bare `ad<T>` on a right-hand side found nothing.
- **R9:** no atomic, warp-intrinsic or `#if` tokens. All 54 `cam`/`X` element uses in code are wrapped in `aad::shared(...)` (the other 2 grep matches are in a header comment), and `w`, `err`, `feat` and the locals are not wrapped.
- **Signature:** `(cam, X, w, const T (&feat)[2], err)` keeps the forward order.
- **TBR/ARGS format:** exactly two lines; the TBR line names no inputs, and the ARGS line lists `cam, X, w, err` in signature order.

**Tests (my run):**
- V1: max relative error 1.68e-10 over 11 points, 2 outputs.
- V2: max absolute error 3.55e-15.
- V3: ok.
- 829/829 assertions passed, and `check_stale.py` reports the registry OK.
- The test sets no tolerance of its own.
- The domain keeps `y2 > 2` (depth from X in [5,10] minus centre in [-1,1], rotation ≤ 0.52 rad), so the division by `y2` never nears zero.
- The branch is covered: V1 uses a small rotation (|r|≈1e-3, well over 10h≈2e-5 from the branch point), and V2/V3 run at r == 0 exactly (the else arm) and at θ = 1e-8.
- No aliasing case is needed because all indices are constants.

**Findings:** none. Three things to note:
- The TBR line has an item for `err[0], err[1]` as pure output slots. That's an output, not a local, but the same wording was accepted in the verified `ring_fractions` entry, so I'm not flagging it.
- I couldn't confirm `tests/adjoint/verify.hpp` is unmodified. There's no git history, and the permission system blocked my search for a stored hash. The test includes it, and the tolerances it reports match DESIGN §9.
- I ran the host tests only; the CUDA (V4) device tests were not run.

**Summary for reviewer_notes:** Rodrigues/first-order branch mirrored with recorded b1, branch locals declared before the branch (a starts at 0), cam/X shared at all 54 uses, w/err private, feat R7; SSA/TBR agree with independent derivation; R1-R9 ok; V1 1.7e-10, V2 3.6e-15, V3 ok (r==0 else arm covered in V2/V3).