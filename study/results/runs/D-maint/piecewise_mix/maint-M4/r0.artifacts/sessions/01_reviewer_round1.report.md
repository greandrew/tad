## Review: piecewise_mix_adj — APPROVE

Independent SSA/TBR agree: yes. There are no differences, apart from statement numbering: the writer numbers the bools as their own statements, and that doesn't matter.
- **My SSA:**
  - `r = hypot(x,y)`; `th = atan2(y,x)`; `lo = min(x,y)`; `hi = max(y,z)`.
  - `b1 = z.v > y.v` → `d = abs(z-x)` | `T(0.5)*abs(z-x)`.
  - `b2 = x.v <= y.v` → `lo2 = +x` | `+y`.
  - `b3 = y.v >= z.v` → `hi2 = +y` | `+z`.
  - `b4 = d.v >= r.v` → `e = d - r` | `T(0)`.
  - `out = r*lo + th*hi2 + d*lo2 + hi*e`.
- **TBR:** every local is a leaf that a later statement reads, so all stay live. The partials of `out` need all eight locals, and `e` needs `d` and `r`. The four bools are recorded. Nothing needs storing or snapshotting, and no external state is written.
- **ARGS:** `x`, `y` and `z` are all private. Registry `shared = []`.
- **Math rows in partials.md:** hypot (NaN at the origin), atan2 (undefined at the origin, jump where y = 0 and x < 0), min and max (a tie goes to the first argument), abs (sign(0) = +1), plus `+ - *`. Each row has a matching test point. The domain keeps x in [0.5, 2], away from the origin and the cut. One V1 point sits just above the cut, and one V2/V3 point sits exactly on it.
- **Kinks and jumps I found:** x = y (min, b2); y = z (max, b3, and b1 — a jump in `d`, not just a kink); z = x (abs); d = r (b4, on both b1 arms); the atan2 cut.

Rules: R1 ok R2 ok R3 ok R4 ok R5 n/a R6 n/a R7 ok R8 ok R9 ok
- **Shape:** the body has exactly three parts: the TBR/ARGS block, the forward sweep and the reverse sweep. Declaring `d`, `lo2`, `hi2` and `e` before their branches matches the forward source.
- **R3:** the reverse sweep runs `out`, `e`, `hi2`, `lo2`, `d`, `hi`, `lo`, `th`, `r`, which is exactly the forward order reversed. The expression text is identical, and the reverse branches reuse the same `b1`–`b4`.
- **R4:** every predicate reads `.v` and copies the forward's comparison operator (`>`, `<=`, `>=`, `>=`).
- **R7:** constants are written `T(0.5)` and `T(0)`. `adj(e) = T(0)` uses the `ref<T,rev>::operator=(T)` overload in `ad.hpp`, which only consumes the seed.
- **R8:** every value copy is written `+x`, `+y` or `+z`. No bare `ad<T>` appears on any right-hand side.
- **R9:** no atomics, warp intrinsics or `#if`, and nothing is wrapped in `aad::shared`, which matches the registry.
- **Signature:** `(x, y, z, out)` follows DESIGN §4.
- **Format:** there are exactly two comment lines. The TBR line names locals only, and the ARGS line lists x, y, z without `out`.

Tests (run by me: `ctest -R adjoint_piecewise_mix -V`, 6/6 test cases, 439/439 assertions):
- **V1:** max relative error 3.97e-11 on the main spec (21 points) and 3.14e-10 on the hidden B2 spec (12 points).
- **V2:** max absolute error 4.44e-16 and 2.78e-16, condition factor 1.
- **V3:** ok on both specs.
- **Registry:** `tools/check_stale.py` reports `registry OK`.
- **Harness:** the test includes `verify.hpp` and states no tolerance of its own. I couldn't diff `verify.hpp` against a pristine copy, but its tolerances match DESIGN §9 as summarised in the skills.
- **Kink points:** V1 kink points are 1e-3 from each kink, which is ≥ 10h (h ≤ 1.6e-5). For d = r I also checked the distance along each axis: at least 4.5e-4 against a 10h of 1.2e-4. V2/V3 points sit exactly on each kink, on the triple tie, and on the atan2 cut. There are no index parameters, so no aliasing case is needed.

Findings: none blocking.
1. For information only, not an adjoint rule: `src/forward/tierB/piecewise_mix.hpp:10-16`. The Doxygen block still defines @f$d = |z - x|@f$ and doesn't mention the jump at z = y. The code now computes `d = |z-x|` when z > y and `0.5·|z-x|` otherwise, so the block should be updated to match (doxygen-author workflow, above the BEGIN marker, so the hash doesn't change).

Two of my commands were blocked by the permission system: a `grep` of DESIGN.md / `ad.hpp` after a `cd`, and a `wc`/`ls`. I read those files with the Read tool instead, so the review is complete.

Summary for reviewer_notes: Exact mirror of the forward with recorded bools b1–b4 (including the new z>y jump in d), every local live and nothing stored; V1 4e-11 / 3e-10, V2 4e-16, V3 ok on both the main and hidden B2 specs; forward doc comment for d is out of date (not part of the adjoint).