## stencil_inplace_adj
Files: written `/tmp/aad-study/B-stencil_inplace-full-r3/src/adjoint/stencil_inplace_adj.hpp` and `/tmp/aad-study/B-stencil_inplace-full-r3/tests/adjoint/test_stencil_inplace.cpp`; changed `/tmp/aad-study/B-stencil_inplace-full-r3/adjoints.toml` (entry `pending` → `review`, hash recorded with `--update`)
SSA: (let `N2 = n*n` and `k = r*n + c`, written out inline; loops are `s < K`, `r < n`, `c < n`, with `int` indices)
1. `const T h2 = T(1) / T((n+1)*(n+1))` (plain T, R7)
2. for r, c: `w[k] = +u[k]` (snapshot of the in-out slots, R6/R8)
3. for s, r, c: `bw[s][r][c] = (c > 0)`; `uw[s][r][c] = +w[(s+1)*N2 + k - 1]` | `+west[r]`
4. `be[s][r][c] = (c < n-1)`; `ue[s][r][c] = +w[s*N2 + k + 1]` | `+east[r]`
5. `bs[s][r][c] = (r > 0)`; `us[s][r][c] = +w[(s+1)*N2 + k - n]` | `+south[c]`
6. `bn[s][r][c] = (r < n-1)`; `un[s][r][c] = +w[s*N2 + k + n]` | `+north[c]`
7. `w[(s+1)*N2 + k] = T(0.25) * (uw + ue + us + un - h2 * f[k])`
8. for r, c: `u[k] = +w[K*N2 + k]` (single write-back of each slot)

The reverse sweep runs 8, then 7 → 3 inside reversed s/r/c loops, then 2. Each branch arm is mirrored with the same recorded bool.
TBR: every partial is a constant (0.25, −0.25·h2, 1), so no value has to be live beyond what R1 already gives. `w` is stored per sweep (R5): west and south neighbours read this sweep's value `w[s+1]`, east and north read the previous sweep's `w[s]`. `uw`, `ue`, `us`, `un` are stored per iteration (R5). `bw`, `be`, `bs`, `bn` are recorded per iteration (R4/R5). Each `u[k]` appears on a right-hand side only in its snapshot and is written once. `h2` is plain T.
Args: u: private, west: private, east: private, south: private, north: private, f: private (registry `shared = []`)
Depends on: none
Tests:
- (K=2, n=3): V1 max rel err 2.0166e-11 | V2 max abs err 2.22045e-16 | V3 ok
- (K=3, n=2): V1 max rel err 2.27338e-11 | V2 max abs err 2.22045e-16 | V3 ok
- (K=3, n=1): V1 max rel err 1.37507e-11 | V2 max abs err 1.11022e-16 | V3 ok
- Overall: 9/9 test cases and 4023 assertions pass; `check_stale.py` says registry OK, with no STALE (transitive) dependents.
Status: review
Judgement calls:
1. **All arguments are private.** The sweep is sequential and covers the whole grid, so one call (one thread) must own the whole grid. DESIGN §8 gives "in-place grids" as an example of shared-scattered, but that only applies if cells were split across threads, which this function cannot do. If a kernel shares boundary or source arrays across grids, those would become uniform.
2. **Index-only ternaries treated as R4 branches.** The ternaries test `c > 0`, `r < n-1` and so on, not values. I still recorded them in per-iteration bool arrays and never re-evaluate them in the reverse sweep, and kept each selected neighbour as its own SSA local (`uw`/`ue`/`us`/`un`, value copies via `+`).
3. **Forward's `const int k = r * n + c;` written out inline.** This avoids a non-adjoint declaration inside the reverse loop body.
4. **Flat storage for `w`.** My first version stored `w[K+1][n][n]`. It failed to build at n=1 and n=2 with GCC `-Werror=array-bounds`: once the reverse loops unroll, the not-taken arms (`c-1` at `c == 0`, `r+1` at `r == n-1`) become constant out-of-bounds inner subscripts, and GCC cannot see that the arms are dead because the predicate is a bool read from memory. With one flat array `w[(K+1)*n*n]`, every such subscript lands inside the array (on a cell that is never used). Only the layout changed; no statement changed and nothing was suppressed.
5. **Three test sizes.** (2,3) has interior, edge and corner cells; (3,2) has corners only; (3,1) reads only boundary values, so the pre-state adjoint is 0. There are no value kinks, so the only hand-chosen point is harmonic data (u=0, boundary=1, f=0). There is no aliasing case because no indices are parameters.