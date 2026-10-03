## piecewise_mix_adj
Files: /tmp/aad-study/B-piecewise_mix-full-r3/src/adjoint/piecewise_mix_adj.hpp (new), /tmp/aad-study/B-piecewise_mix-full-r3/tests/adjoint/test_piecewise_mix.cpp (new), /tmp/aad-study/B-piecewise_mix-full-r3/adjoints.toml (`status` changed from `pending` to `review`; hash recorded with `--update`, `dd4cd5760067…`)
SSA: 1 `r = hypot(x, y)`; 2 `th = atan2(y, x)`; 3 `lo = min(x, y)`; 4 `hi = max(y, z)`; 5 `d = abs(z - x)`; 6 `b1 = (x.v <= y.v)`; 7 `lo2 = b1 ? +x : +y`; 8 `b2 = (y.v >= z.v)`; 9 `hi2 = b2 ? +y : +z`; 10 `b3 = (d.v >= r.v)`; 11 `e = b3 ? d - r : T(0)`; 12 `out = r*lo + th*hi2 + d*lo2 + hi*e`
TBR: r, th, lo, hi, d (stmts 1-5) live; b1, b2, b3 (stmts 6/8/10) each recorded once from `.v` (R4); lo2, hi2, e (stmts 7/9/11, either arm) live. Nothing to snapshot: no external state, loops or in-out slots. `min`/`max`/`abs` are library selects, so they need no recorded bool (§7).
Args: x: private, y: private, z: private
Depends on: none
Tests: V1 max rel err 9.73884e-11 (21 points) | V2 max abs err 2.22045e-16 | V3 ok (253/253 assertions passed). `python3 tools/check_stale.py` reports "registry OK", with no transitive STALE dependents.
Status: review
Judgement calls:
- **Value copies:** the forward's copies `lo2 = x`, `hi2 = y`, etc. are written `+x`, `+y`, `+z` (R8). Its `e = S(0)` becomes `e = T(0)`, mirrored as `adj(e) = T(0)`, which `ad.hpp` supports.
- **Where locals are declared:** lo2, hi2 and e are declared just before their branches, in the forward's order and in the same style as `roe_flux_adj`.
- **Random test points:** I could not check the 8 seeded points' distance to the kinks beforehand, because writing a scratch program outside the repo was not permitted. V1's max rel err of 9.7e-11 over all points shows none of them straddles a kink.
- **Hand-chosen points:** the d == r points use an exact 3-4-5 triangle (x = 0.75, y = 1, r = 1.25), so the V2/V3 points sit exactly on that kink. The origin x = y = 0, where the `hypot`/`atan2` partials are undefined, is left out on purpose.