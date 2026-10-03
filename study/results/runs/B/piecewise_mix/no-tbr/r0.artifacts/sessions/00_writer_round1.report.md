## piecewise_mix_adj
Files: written `/tmp/aad-study/B-piecewise_mix-no-tbr-r0/src/adjoint/piecewise_mix_adj.hpp`, written `/tmp/aad-study/B-piecewise_mix-no-tbr-r0/tests/adjoint/test_piecewise_mix.cpp`, changed `/tmp/aad-study/B-piecewise_mix-no-tbr-r0/adjoints.toml` (status `pending` → `review`, hash recorded via `--update`)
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

The reverse sweep is statements 9 → 1 with `adj()` on the left-hand side and the same `b3`, `b2`, `b1` arms mirrored as blocks.
Args: x: private, y: private, z: private
Depends on: none
Tests: V1 max rel err 8.03741e-11 (22 points) | V2 max abs err 4.44089e-16 (condition factor 1) | V3 ok (all 3 test cases and 246 assertions passed)
Status: review
Judgement calls:
- **No TBR line:** the older adjoints in this repo have a `// TBR:` line, but the canonical "Markers" form here says the body is only the ARGS line, the two sweep markers and the statements. I left it out.
- **Library selects:** `min`, `max` and `abs` are library calls, so they don't get a recorded bool (partials.md). Only the three source-level `if`s are recorded (`b1`–`b3`).
- **Test domain:** I chose x∈[0.2,0.5], y∈[0.6,1.0], z∈[2.5,3.0] so that all 8 random points stay far from every kink:
  - y−x ≥ 0.1
  - z−y ≥ 1.5
  - d−r ≥ 0.88
  - x > 0, which keeps away from the atan2 jump

  That domain only reaches one arm of each branch. The other arms (x>y, y>z, z<x, d<r) and atan2 in quadrants II and III are covered by 14 hand-chosen V1 points. The near-kink ones sit 1e-3 from the kink, which is at least 55h. The V2/V3 points sit exactly on x=y, y=z, z=x, d=r, x=y=z, and on the atan2 jump (y=0, x<0).

`check_stale.py` reports "registry OK", with no `STALE (transitive)` dependents. Nothing was committed.