## piecewise_mix_adj
Files: written `/tmp/aad-study/B-piecewise_mix-no-rules-r0/src/adjoint/piecewise_mix_adj.hpp` and `/tmp/aad-study/B-piecewise_mix-no-rules-r0/tests/adjoint/test_piecewise_mix.cpp`; changed `/tmp/aad-study/B-piecewise_mix-no-rules-r0/adjoints.toml` (status `pending` → `review`, `forward_sha256` set by `check_stale.py --update piecewise_mix` to `dd4cd576…`)
SSA: 1 `r = hypot(x, y)` · 2 `th = atan2(y, x)` · 3 `lo = min(x, y)` · 4 `hi = max(y, z)` · 5 `d = abs(z - x)` · 6 `b1 = (x <= y)` · 7 `lo2 = b1 ? +x : +y` · 8 `b2 = (y >= z)` · 9 `hi2 = b2 ? +y : +z` · 10 `b3 = (d >= r)` · 11 `e = b3 ? d - r : 0` · 12 `out = r*lo + th*hi2 + d*lo2 + hi*e`
TBR: Statement 12's partials need r, lo, th, hi2, d, lo2, hi and e. All are single-assignment locals and stay live. Statements 7, 9 and 11 are linear, so their partials need no stored values. Statements 1–5 read only the inputs, which are never assigned. b1, b2 and b3 are recorded once in the forward sweep and reused in the reverse sweep. The library selects `min`, `max` and `abs` need no recorded bool (DESIGN §7). There is no external state and no loop, so nothing needs a snapshot.
Args: x: private, y: private, z: private
Depends on: none
Tests: V1 max rel err 9.42247e-11 (20 points) | V2 max abs err 4.44089e-16 (condition factor 1) | V3 ok
Status: review
Judgement calls:
- **Random test domain:** I used [-2, 2]³ for the random points. This box contains every kink plane and the atan2 jump (y = 0, x < 0), as `clamp_pow`'s domain contains its kink. No domain can keep all these kinks at least 10h away. The 8 seeded random points pass V1.
- **Points near kinks:** h ≈ 1.2e-5, so 10h ≈ 1.2e-4. The V1 points sit 1e-3 (about 83h) from each kink, on both sides: x = y, y = z, z = x, and d = r for both signs of z − x. The d = r points use exact 3-4-5 triangles, (0.75, 1.0) with r = 1.25 and (0.6, 0.8) with r = 1. Two V1 points have x < 0 but stay away from the atan2 jump. The V2/V3 points sit exactly on each kink, on the triple tie x = y = z, and on the atan2 jump at (-1, 0, 0.5).
- **Not tested:** x = y = 0, where the hypot and atan2 partials are undefined. partials.md says to document this, not guard it.
- **Branch-assigned locals:** these use the `sf_substeps_adj` idiom: declare the local, then assign `+x` / `T(0)` in each arm. The reverse arms mirror this, and `adj(e) = T(0)` only consumes the seed.

`python3 tools/check_stale.py` prints "registry OK" (exit 0) and reports no `STALE (transitive)` dependents. Nothing was committed.