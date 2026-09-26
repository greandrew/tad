## piecewise_mix_adj
Files:
- written: /tmp/aad-study/B-piecewise_mix-full-r1/src/adjoint/piecewise_mix_adj.hpp
- written: /tmp/aad-study/B-piecewise_mix-full-r1/tests/adjoint/test_piecewise_mix.cpp
- changed: /tmp/aad-study/B-piecewise_mix-full-r1/adjoints.toml (status `pending` → `review`; hash recorded with `--update`)

SSA:
1. `r = hypot(x, y)`
2. `th = atan2(y, x)`
3. `lo = min(x, y)`
4. `hi = max(y, z)`
5. `d = abs(z - x)`
6. `b1 = (x.v <= y.v)`
7. `lo2 = b1 ? +x : +y`
8. `b2 = (y.v >= z.v)`
9. `hi2 = b2 ? +y : +z`
10. `b3 = (d.v >= r.v)`
11. `e = b3 ? d - r : T(0)`
12. `out = r*lo + th*hi2 + d*lo2 + hi*e`

The reverse sweep is statements 12 → 1 with `adj(...)` on the left. The three branches are mirrored as blocks on the same recorded bools. The else arm of statement 11 mirrors to `adj(e) = T(0)`, which uses the library's `ref<T,rev>::operator=(T)` and only consumes the seed.

TBR:
- r, th, lo, hi and d (stmts 1–5) are live.
- b1, b2 and b3 are recorded once from `.v` and stay live (R4).
- lo2, hi2 and e are each assigned once on either arm and stay live.
- There is no external state, no loop and no snapshot. `min`, `max` and `abs` are library selects: they are re-evaluated on unchanged leaves, so they need no recorded bool.

Args: x: private, y: private, z: private

Depends on: none (shared = [])

Tests: V1 max rel err 9.325e-11 (21 points) | V2 max abs err 4.44089e-16 | V3 ok
- `python3 tools/check_stale.py` reports "registry OK", so there are no STALE (transitive) dependents.

Status: review

Judgement calls:
1. **Random domain.** I set x to [0.2, 2] so the 8 random points never hit the atan2 jump (y = 0, x < 0) or the hypot/atan2 singularity at the origin. y and z are [-2, 2], which covers both arms of every branch. Points with x < 0 are tested separately: three in V1 with |y| ≥ 0.5, plus one in V2/V3 exactly on the jump at (-1, 0, 0.5).
2. **Kink test points.** The V1 points sit 1e-3 (about 83h, h ≈ 1.2e-5) from each kink, on both sides: x = y, y = z, z = x, and d = r with z − x = ±r. Each one is also well away from the other kinks. The V2/V3 points sit exactly on each tie, including x = y = z.
3. **Header comments.** The adjoint file has plain `//` comments above `#pragma once`, following the existing `roe_flux_adj.hpp`. There are no `///` Doxygen blocks.
4. **Unchecked random points.** I couldn't check up front how close the 8 random points fall to the kinks, because running ad-hoc programs needed approval. V1 passing at all 21 points shows none of them landed within FD reach of a kink. I deleted the scratch files I had left in `build/`.