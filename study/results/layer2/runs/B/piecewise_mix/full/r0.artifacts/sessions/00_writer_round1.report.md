## piecewise_mix_adj
Files: written `/tmp/aad-study/B-piecewise_mix-full-r0/src/adjoint/piecewise_mix_adj.hpp` and `/tmp/aad-study/B-piecewise_mix-full-r0/tests/adjoint/test_piecewise_mix.cpp`; changed the `piecewise_mix` entry in `/tmp/aad-study/B-piecewise_mix-full-r0/adjoints.toml` (status `pending` → `review`, hash `dd4cd576…` recorded by `check_stale.py --update`)
SSA:
1. `r = hypot(x, y)`
2. `th = atan2(y, x)`
3. `lo = min(x, y)`
4. `hi = max(y, z)`
5. `d = abs(z - x)`
6. `b1 = (x.v <= y.v)`
7. `if (b1) lo2 = +x else lo2 = +y`
8. `b2 = (y.v >= z.v)`
9. `if (b2) hi2 = +y else hi2 = +z`
10. `b3 = (d.v >= r.v)`
11. `if (b3) e = d - r else e = T(0)`
12. `out = r*lo + th*hi2 + d*lo2 + hi*e`

Reverse sweep: statements 12, 11, 9, 7, 5, 4, 3, 2, 1, with the same b3, b2, b1 used for the arms.
TBR: r, th, lo, hi, d, lo2, hi2 and e are live at their reverse positions. b1, b2 and b3 are recorded once from `.v` (R4). The function has no loops, no external or in-out state and no snapshots. The library `min`, `max` and `abs` calls need no recorded bool, because their selects re-evaluate on leaves that R1 keeps unchanged.
Args: x: private, y: private, z: private (the scalar return output is not listed)
Depends on: none (`shared = []`)
Tests: V1 max rel err 9.325e-11 (22 points) | V2 max abs err 4.44089e-16 | V3 ok (3/3 test cases, 246/246 assertions passed)
Status: review
Judgement calls:
- In the else arm, `e = T(0)` assigns a constant to an `ad<T>` local that is differentiated in the other arm, and it is mirrored as `adj(e) = T(0)`. This follows the existing `sf_substeps` precedent (`ns0[i] = T(0)`).
- Test domain: x ∈ [0.25, 2], y ∈ [-2, 2], z ∈ [-3, 3]. Keeping x > 0 means the random points never reach the atan2 jump (y = 0, x < 0) or the hypot/atan2 origin.
- Hand-chosen points:
  - Two V1 points with x < 0 check the negative-x side of atan2, with |y| = 0.5 kept away from the jump.
  - The V1 kink points sit 1e-3 (at least 55h) from each of the four kinks: x = y, y = z (on both arms of b3), z = x, and d = r (with z > x and z < x).
  - The V2/V3 points sit exactly on those kinks and include a triple tie at (1, 1, 1).

`check_stale.py` reports "registry OK", with no `STALE (transitive)` dependents. Nothing was committed.