## piecewise_mix_adj
Files: `/tmp/aad-study/B-piecewise_mix-full-r3/src/adjoint/piecewise_mix_adj.hpp` (new), `/tmp/aad-study/B-piecewise_mix-full-r3/tests/adjoint/test_piecewise_mix.cpp` (new), `/tmp/aad-study/B-piecewise_mix-full-r3/adjoints.toml` (entry changed from `pending` to `review`; hash stored by `check_stale.py --update piecewise_mix`)
SSA:
1. `r = hypot(x, y)`
2. `th = atan2(y, x)`
3. `lo = min(x, y)`
4. `hi = max(y, z)`
5. `d = abs(z - x)`
6. `b1 = (x.v <= y.v)`; `lo2 = +x` | `lo2 = +y`
7. `b2 = (y.v >= z.v)`; `hi2 = +y` | `hi2 = +z`
8. `b3 = (d.v >= r.v)`; `e = d - r` | `e = T(0)`
9. `out = r*lo + th*hi2 + d*lo2 + hi*e`

Reverse sweep: 9, then 8, 7, 6 with the same recorded bools and each arm mirrored as a block, then 5 down to 1.
TBR: There are no loops, no external state and no calls. Each local (r, th, lo, hi, d, lo2, hi2, e) is assigned once and is still live when the reverse sweep reads it. b1, b2 and b3 are each recorded once from `.v` (R4). The library `min`/`max`/`abs` need no recorded bool (§7), so none are needed beyond the three source-level `if`s.
Args: x: private, y: private, z: private
Depends on: none (`depends_on = []`, `shared = []`, no `profile`, since the forward is `AAD_HD`)
Tests: V1 max rel err 9.2902e-11 (18 points) | V2 max abs err 8.88178e-16 (condition factor 1) | V3 ok
Status: review
Judgement calls:
- **Declared ahead of branches:** `lo2`, `hi2` and `e` are declared as `aad::ad<T> x;` before their branch, as in the forward and as `roe_flux_adj` does. The `e = T(0)` arm is mirrored as `adj(e) = T(0);`, which `ref<T,rev>::operator=(T)` handles by consuming the seed.
- **TBR line format:** I wrote one `;`-separated item per local. The registry notes on another entry list grouped locals as a format finding.
- **Test domain:** y is kept in [0.2, 2] so the random points never cross the atan2 jump (y = 0, x < 0) or reach the undefined point x = y = 0. x and z are in [-2, 2], which reaches every kink and both arms of every branch.
  - The extra V1 points sit 1e-3 (about 80h) either side of each kink (x = y, y = z, z = x, and d = r at x = -1, y = 0.75, z = 0.25). There are also two points with y < 0 that stay clear of the jump.
  - The V2/V3 points include each tie exactly and the triple tie x = y = z.
- **Random points not pre-checked:** I could not run a scratch program outside the repo (permission denied), so I did not check the 8 random points' distance from the kinks in advance. V1's max error of 9.3e-11 over all 18 points shows none of them sits near a kink.
- **Registry:** `python3 tools/check_stale.py` reports "registry OK", with no `STALE (transitive)` dependents. Nothing is committed.