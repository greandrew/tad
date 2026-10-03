## piecewise_mix_adj
Files: written `/tmp/aad-study/B-piecewise_mix-full-r2/src/adjoint/piecewise_mix_adj.hpp` and `/tmp/aad-study/B-piecewise_mix-full-r2/tests/adjoint/test_piecewise_mix.cpp`; changed the `piecewise_mix` entry in `/tmp/aad-study/B-piecewise_mix-full-r2/adjoints.toml` (status set to `review`, hash recorded with `--update`)
SSA:
1. `r = aad::hypot(x, y)`
2. `th = aad::atan2(y, x)`
3. `lo = aad::min(x, y)`
4. `hi = aad::max(y, z)`
5. `d = aad::abs(z - x)`
6. `b1 = (x.v <= y.v)`; `lo2 = +x` | `lo2 = +y`
7. `b2 = (y.v >= z.v)`; `hi2 = +y` | `hi2 = +z`
8. `b3 = (d.v >= r.v)`; `e = d - r` | `e = T(0)`
9. `out = r * lo + th * hi2 + d * lo2 + hi * e`

Reverse sweep: the same statements in order 9 → 1 with `adj(...)` on the left, using the same b3/b2/b1 blocks. Nothing is re-evaluated.
TBR: r, th, lo, hi, d, lo2, hi2 and e are each assigned once and live at their reverse position (R1/R2). b1, b2 and b3 are recorded once from `.v` (R4). There is no external state, no loop and no snapshot. `min`, `max` and `abs` are library selects, so they are re-evaluated inside their nodes on unchanged leaves and need no recorded bool (partials.md conventions).
Args: x: private, y: private, z: private
Depends on: none
Tests: V1 max rel err 9.42247e-11 (18 points) | V2 max abs err 4.44089e-16 (condition factor 1) | V3 ok
Status: review
Judgement calls:
- **Declaration before the branch.** The forward's `S lo2;` / `S hi2;` / `S e;` become `aad::ad<T> lo2;` etc., declared before the recorded bool. Each is assigned exactly once on every path, following the `s1`/`s3` pattern in the verified `roe_flux_adj`.
- **Constant arm.** The else arm `e = S(0)` is mirrored as `adj(e) = T(0);`. This uses the library's constant-RHS reverse assignment, which consumes the seed and propagates nothing.
- **Checking the random points.** The rule is that the 8 seeded random points on [-2, 2]³ stay at least 10h (about 1.2e-4) from every kink.
  - Scratch programs outside the repo need approval, so I listed the points once with a temporary `TEST_CASE` in my own test file, then removed it.
  - All points are at least 0.10 from every kink, and every point with x < 0 has |y| ≥ 1.17, so none is near the atan2 jump. They also cover both arms of b1, b2 and b3.
  - The test comment records this.
- **Hand-chosen points.**
  - V1 points sit 1e-3 (about 83h) on both sides of each kink: x = y, y = z, z = x, d = r, and the atan2 jump at y = 0 with x < 0.
  - V2/V3 points sit exactly on each kink, on the jump, and on the triple tie (1, 1, 1).
- **Registry check.** `python3 tools/check_stale.py` reports "registry OK" with no STALE (transitive) dependents. Nothing was committed.