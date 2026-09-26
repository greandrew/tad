## stencil_inplace_adj
Files: written `/tmp/aad-study/B-stencil_inplace-full-r2/src/adjoint/stencil_inplace_adj.hpp` and `/tmp/aad-study/B-stencil_inplace-full-r2/tests/adjoint/test_stencil_inplace.cpp`; changed `/tmp/aad-study/B-stencil_inplace-full-r2/adjoints.toml` (entry set to `review`, hash `e1a137fd2a64…` recorded by `--update`)
SSA:
1. `h2 = T(1) / T((n+1)*(n+1))`: plain `T` (R7).
2. `v[0][r][c] = +u[r*n+c]` for all r, c: snapshot of the in-out slots (R6/R8).
3. For each s, r, c: `bw[s][r][c] = (c > 0)`.
4. `if bw: uw = +v[s+1][r][c-1] else uw = +west[r]`
5. `be[s][r][c] = (c < n-1)`
6. `if be: ue = +v[s][r][c+1] else ue = +east[r]`
7. `bs[s][r][c] = (r > 0)`
8. `if bs: us = +v[s+1][r-1][c] else us = +south[c]`
9. `bn[s][r][c] = (r < n-1)`
10. `if bn: un = +v[s][r+1][c] else un = +north[c]`
11. `v[s+1][r][c] = T(0.25)*(uw + ue + us + un - h2*f[r*n+c])`
12. `u[r*n+c] = +v[K][r][c]`: the single write-back.

The reverse sweep is the exact mirror: all loops run backwards, and the recorded bools select the arms.

TBR: `h2` is a plain `T` constant and stays live. Each `u[k]` is snapshotted into `v[0]` before the update and written once, from `v[K]`. The state `v[s][r][c]` is stored per sweep (R5). `uw/ue/us/un[s][r][c]` are stored per iteration (R5). `bw/be/bs/bn[s][r][c]` are recorded per iteration (R4, R5). Statement 11 is linear, so its partials need only `h2`, and every `+x` copy has partial 1. Nothing else has to be recorded.
Args: u: private, west: private, east: private, south: private, north: private, f: private
Depends on: none
Tests: V1 max rel err 1.22109e-11 (K=3 n=3) / 1.02504e-11 (K=2 n=4) | V2 max abs err 4.44089e-16 / 4.44089e-16 | V3 ok / ok. All 6 test cases passed (9568 assertions). `check_stale.py` reports "registry OK", with no STALE (transitive) dependents.
Status: review
Judgement calls:
1. **Branches on loop indices.** The four ternaries test loop indices, not values. I still transcribed each one as a recorded `bool` per (s, r, c) with the arms written as if/else blocks. That keeps the branch canonical form literal, and the predicate is never re-evaluated in the reverse sweep. The cost is `4·K·n²` bools of storage.
2. **No `k` local.** I wrote the flat index as `r * n + c` inline and made the local state 3-D (`[s][r][c]`). The reverse sweep therefore needs no non-`adj` index statement, which keeps R3 textual.
3. **All arguments private, even though DESIGN §8 lists "in-place grids" as an example of shared-scattered.** The function takes no index parameters and runs every sweep sequentially within one call. The forward also writes every element of `u`, so a `u` shared between threads would already be a race in the forward. I therefore treated all six arrays as parts of the thread's own point, as `ring_fractions` does with `frac`, and left `shared = []`. If a kernel wrapper is meant to share the boundary arrays or `f` across threads, they would need to be reclassified.
4. **Test instantiations.** The test builds two instantiations, (K=3, n=3) and (K=2, n=4), and flattens the arrays in signature order with a small helper. The mask and domains are built in a loop rather than listed entry by entry. The function is affine with index-only branches, so there are no kinks and no hand-chosen points. Indices are not parameters, so there is no aliasing case.