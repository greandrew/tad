## Review: piecewise_mix_adj — APPROVE

I'm approving it. The adjoint matches my own derivation statement for statement, R1–R9 all hold, and V1, V2 and V3 pass. The only finding is a small format issue on the TBR comment line, which doesn't block approval.

**Independent SSA/TBR agree:** yes. Differences: none that matter. The writer numbers the recorded bools as their own statements (b1 is stmt 6, lo2 is stmt 7); I folded each bool into its branch statement. The SSA list, TBR (all eight locals live for the `out` statement, three recorded bools, nothing stored or snapshotted), ARGS (x, y, z private; nothing shared or uniform) and signature `(x, y, z, out)` are all the same as mine.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 n/a · R6 n/a · R7 ok · R8 ok · R9 ok
- **R1:** `lo2`, `hi2` and `e` are declared first, then assigned exactly once in each branch arm. Inputs are never assigned, and `out` is assigned once (line 24).
- **R3:** line 26 has exactly the same text as line 24. Lines 27–29 mirror lines 23/20/17 with the same b3/b2/b1, and lines 30–34 mirror lines 14–10 in reverse order. Nothing extra appears in the reverse sweep.
- **R4:** b1, b2 and b3 are computed once from `.v` (lines 15, 18, 21) and never re-evaluated. `min`, `max` and `abs` are library selects, so they correctly need no recorded bool.
- **R7:** the only constant is `T(0)` (line 23), and its mirror `adj(e) = T(0)` just consumes the adjoint of e.
- **R8/R9:** the greps for `= [a-z_]*;`, `= [a-z_]*\[`, `atomic`, `__shfl`, `__sync`, `#if` and `shared` found nothing. The registry lists no shared arguments and nothing is wrapped in `aad::shared`.

**Tests (as run by me):**
- **V1:** max relative error 2.07e-10 over 22 points.
- **V2:** max absolute error 4.44e-16.
- **V3:** ok (246/246 assertions).
- **Test file:** includes the shared `verify.hpp` and sets no tolerance of its own; the harness constants (1e-6, 1e-12, 1e-14, 1e-14) match DESIGN §9. `check_stale.py` reports `registry OK`.
- **Domain:** y ∈ [0.25, 2] keeps the random points away from the origin (where the hypot and atan2 partials are undefined) and away from the atan2 jump. The hand-picked points with y < 0 or y = 0 all have x > 0, so they stay off the jump too.
- **Kinks:** every kink has V1 points on both sides at 1e-3 from it, which is about 83h (h ≈ 1.2e-5): x = y, y = z, z = x, and d = r on both the z < x and z > x sides. I also checked that none of those points lies near any other kink.
- **Exact ties:** V2/V3 run exactly on every tie, including d = r at (3, 4, −2) and (3, 4, 8), the triple tie (1, 1, 1), and y = 0 with x > 0.
- **Aliasing case:** not applicable, since there are no index parameters.

**Findings:**
1. **Format finding (does not block approval)** — `src/adjoint/piecewise_mix_adj.hpp:7`, TBR line format. The items for b1, b2 and b3 name the inputs they are computed from (`recorded once from x.v, y.v (R4)`, `… y.v, z.v …`). The TBR line should name only locals and external state, and the commas inside an item read like extra items. Fix: shorten them to `b1 (stmt 6) recorded (R4)`, and the same for b2 and b3. The ARGS line (line 8) follows the format.

**Summary for reviewer_notes:** Independent SSA/TBR/ARGS agree (8 locals live, b1–b3 recorded, x/y/z private, no storage); R1–R9 clean with an exact mirror; V1 2.1e-10 (22 pts, all kinks ~83h both sides), V2 4.4e-16, V3 ok on exact ties incl. d=r at (3,4,−2)/(3,4,8); minor TBR format finding (b-items name the input `.v` sources, line 7).

One command was blocked: my first combined `cd … && ls/cat` command was denied automatically because it read files by relative path after a `cd`. I read the same files with absolute paths instead, so the review is complete. I did not edit any file.