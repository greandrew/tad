## piecewise_mix_adj
Files: written `/tmp/aad-study/B-piecewise_mix-full-r4/src/adjoint/piecewise_mix_adj.hpp` and `/tmp/aad-study/B-piecewise_mix-full-r4/tests/adjoint/test_piecewise_mix.cpp`; changed `/tmp/aad-study/B-piecewise_mix-full-r4/adjoints.toml` (the `piecewise_mix` entry moved from `pending` to `review`, hash recorded with `--update`)
SSA:
1. `r = hypot(x, y)`
2. `th = atan2(y, x)`
3. `lo = min(x, y)`
4. `hi = max(y, z)`
5. `d = abs(z - x)`
6. `b1 = (x.v <= y.v)`; `if (b1) lo2 = +x; else lo2 = +y;`
7. `b2 = (y.v >= z.v)`; `if (b2) hi2 = +y; else hi2 = +z;`
8. `b3 = (d.v >= r.v)`; `if (b3) e = d - r; else e = T(0);`
9. `out = r*lo + th*hi2 + d*lo2 + hi*e`

The reverse sweep is statements 9 down to 1 with `adj()` on the left-hand side, and each branch reuses its recorded bool.
TBR: r, th, lo, hi, d, lo2, hi2 and e are single-assignment locals and are all live when the reverse sweep reads them. b1, b2 and b3 are recorded once from `.v` (R4) and never re-evaluated. There is no external state, no loop and no snapshot. The library selects `min`, `max` and `abs` need no recorded bool, per partials.md.
Args: x: private, y: private, z: private
Depends on: none
Tests: V1 max rel err 1.74748e-10 (22 points) | V2 max abs err 4.44089e-16 | V3 ok (3/3 test cases, 246/246 assertions). `python3 tools/check_stale.py` reports "registry OK" with no STALE (transitive) dependents.
Status: review
Judgement calls:
- The source branches in statements 6 and 7 do the same select as `min(x, y)` and `max(y, z)` with the same tie convention. I mirrored them as recorded-bool branches with `+x`/`+y`/`+z` value copies (R4, R8). I did not replace them with library calls, so the adjoint stays a textual mirror of the forward.
- Each branch local is declared first (`aad::ad<T> lo2;`) and then its bool is recorded. This follows the forward's `S lo2; if (…)` order and the existing `roe_flux_adj` pattern.
- The random domain is x ∈ [0.5, 3], y ∈ [-3, 3], z ∈ [-3, 3]. Keeping x > 0 keeps random points off the atan2 jump and the origin singularity.
- I could not compute the 8 random points' distances to the kinks directly: writing and running a throwaway program in /tmp needed permission I don't have. The only evidence is V1's 1.7e-10 at every point. An FD stencil crossing a kink would give an O(1) error, so V1 shows none crosses one, but it does not prove the ≥10h margin.
- The hand-chosen V1 points sit 1e-3 (about 55h) on both sides of each kink: x=y, y=z, z=x, and d=r from both z<x and z>x. There are also four x<0 points with |y| ≥ 0.01.
- The V2/V3 points sit exactly on the kinks: the three pairwise ties, the triple tie (1,1,1), d = r exactly via hypot(3,4) = 5 at (3,4,-2) and (3,-4,8), and the atan2 jump at (-1,0,0.5).