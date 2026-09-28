## piecewise_mix_adj
Files: written `/tmp/aad-study/B-piecewise_mix-full-r1/src/adjoint/piecewise_mix_adj.hpp` and `/tmp/aad-study/B-piecewise_mix-full-r1/tests/adjoint/test_piecewise_mix.cpp`; changed `/tmp/aad-study/B-piecewise_mix-full-r1/adjoints.toml` (entry `pending` → `review`, hash recorded with `--update`: `dd4cd576…`)
SSA:
1. `r = hypot(x, y)`
2. `th = atan2(y, x)`
3. `lo = min(x, y)`
4. `hi = max(y, z)`
5. `d = abs(z - x)`
6. `b1 = (x.v <= y.v)`
7. `if (b1) lo2 = +x; else lo2 = +y`
8. `b2 = (y.v >= z.v)`
9. `if (b2) hi2 = +y; else hi2 = +z`
10. `b3 = (d.v >= r.v)`
11. `if (b3) e = d - r; else e = T(0)`
12. `out = r * lo + th * hi2 + d * lo2 + hi * e`

The reverse sweep is statements 12…1 with `adj(...)` on the LHS. Branches 11, 9 and 7 reuse b3, b2 and b1; the predicates are not evaluated again.
TBR: r, th, lo, hi and d (stmts 1-5) are live. b1, b2 and b3 are each recorded once from `.v` (R4). lo2, hi2 and e are each assigned once on either arm and are live. There is no external state, no loop, and no snapshot is needed.
Args: x: private, y: private, z: private
Depends on: none (`depends_on = []`, `shared = []`, no `profile`)
Tests: V1 max rel err 9.42247e-11 (20 points) | V2 max abs err 2.22045e-16 (condition factor 1) | V3 ok (250/250 assertions)
Status: review
Judgement calls:
- **`e = S(0)` arm:** I mirrored it as `e = T(0);` / `adj(e) = T(0);`. This uses the library's constant-RHS reverse assignment, which consumes the seed and propagates nothing. R8 does not apply because the right-hand side is not an `ad<T>`.
- **Declaration order:** lo2, hi2 and e are declared without a value right before their recorded bool, following the forward order. `roe_flux_adj` handles `s1`/`s3` the same way.
- **Library selects vs. source branches:** `min`, `max` and `abs` need no recorded bool, because their selects re-evaluate on unchanged leaves (partials.md). Only the three source-level `if`s get a bool. The branch forms and the library selects both take the first argument on a tie, and the V2/V3 points that sit exactly on each tie confirm they agree.
- **Test points:**
  - Domain is [-2, 2]^3.
  - V1 points sit 1e-3 (about 83h) on each side of every kink: x=y, y=z, z=x, and d=r on both signs of z−x. The same holds for the atan2 jump at y=0 with x<0.
  - V2/V3 points sit exactly on each kink, including y=±0 on the jump and the triple tie x=y=z. The d=r points use hypot(0.75, 1) = 1.25, which I assumed is exact in double and did not check separately. V2/V3 passing on them only shows adjoint and tangent agree there, not that the tie was hit exactly.
  - x=y=0 is excluded because the hypot/atan2 partials are NaN there.
- **Random points not checked directly:** the sandbox blocked writing a scratch file, so I could not measure how far the 8 seeded random points sit from the kinks. I relied on V1 passing at all 20 points instead.

`check_stale.py` after the update prints `registry OK`, with no `STALE (transitive)` dependents. Nothing was committed.