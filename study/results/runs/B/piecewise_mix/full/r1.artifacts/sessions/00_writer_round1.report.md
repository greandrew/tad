## piecewise_mix_adj
Files: written `/tmp/aad-study/B-piecewise_mix-full-r1/src/adjoint/piecewise_mix_adj.hpp` and `/tmp/aad-study/B-piecewise_mix-full-r1/tests/adjoint/test_piecewise_mix.cpp`; changed `/tmp/aad-study/B-piecewise_mix-full-r1/adjoints.toml` (entry `piecewise_mix` moved from pending to `status = "review"`; hash `dd4cd5760067…` recorded by `check_stale.py --update`)
SSA: 1 `r = hypot(x, y)` · 2 `th = atan2(y, x)` · 3 `lo = min(x, y)` · 4 `hi = max(y, z)` · 5 `d = abs(z - x)` · 6 `b1 = (x.v <= y.v)` · 7 `lo2 = +x` if b1, else `+y` · 8 `b2 = (y.v >= z.v)` · 9 `hi2 = +y` if b2, else `+z` · 10 `b3 = (d.v >= r.v)` · 11 `e = d - r` if b3, else `T(0)` · 12 `out = r*lo + th*hi2 + d*lo2 + hi*e`
TBR: r, th, lo, hi, d, lo2, hi2 and e are single-assignment locals, all still live where the reverse sweep reads them. b1, b2 and b3 are each recorded once from `.v` and are live (R4). There is no external state, no loop and no snapshot. The `min`, `max` and `abs` calls are library selects, so they need no recorded bool.
Args: x: private, y: private, z: private
Depends on: none (`hypot`, `atan2`, `min`, `max` and `abs` all come from math.hpp; `shared = []`)
Tests: V1 max rel err 9.325e-11 (21 points) | V2 max abs err 4.44089e-16 | V3 ok (3/3 test cases, 253/253 assertions)
Status: review
Judgement calls:
- **Declarations ahead of the branches:** `lo2`, `hi2` and `e` are each assigned in both arms of a source-level `if`, so they are declared before the branches (`aad::ad<T> lo2, hi2, e;`). This follows the pattern in `ba_reproj_adj`. The forward's `e = S(0)` becomes `e = T(0)`. Its mirror is `adj(e) = T(0)`, which consumes the seed through the `operator=(T)` overload in `ref<T,rev>`.
- **Test domain:** y is restricted to [0.25, 2]. This keeps r > 0 and keeps the random points away from the atan2 jump at y = 0, x < 0. The y < 0 case is covered by a hand-chosen V1 point (1.5, -0.5, 0.3), where atan2 is smooth.
- **Point on the atan2 jump:** (-1, 0, 0.5) sits exactly on the jump and is used in V2/V3 only.
- **Other hand-chosen points:** each V1 kink point is 1e-3 (about 83h) from exactly one kink: x=y, y=z, z=x, or d=r on either side. V2/V3 also run exactly on every kink, including the triple tie x=y=z.
- **Registry check:** `check_stale.py` reports "registry OK" and no STALE (transitive) dependents. Nothing was committed.