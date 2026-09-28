## stencil_inplace_adj
Files: written `/tmp/aad-study/B-stencil_inplace-full-r3/src/adjoint/stencil_inplace_adj.hpp` and `/tmp/aad-study/B-stencil_inplace-full-r3/tests/adjoint/test_stencil_inplace.cpp`; changed `/tmp/aad-study/B-stencil_inplace-full-r3/adjoints.toml` (the `stencil_inplace` entry: status `pending` → `review`, `forward_sha256` recorded by `check_stale.py --update`)
SSA: (k = r*n + c; loops over s < K, r < n, c < n)
1. `const T h2 = T(1) / T((n + 1) * (n + 1));` (plain T, R7)
2. `U[0][k] = +u[k];` for k = 0 … n²−1 (snapshot of the in-out slots)
3. `bw[s][k] = (c > 0);`
4. `if (bw) uw[s][k] = +U[s+1][k-1]; else uw[s][k] = +west[r];`
5. `be[s][k] = (c < n - 1);`
6. `if (be) ue[s][k] = +U[s][k+1]; else ue[s][k] = +east[r];`
7. `bs[s][k] = (r > 0);`
8. `if (bs) us[s][k] = +U[s+1][k-n]; else us[s][k] = +south[c];`
9. `bn[s][k] = (r < n - 1);`
10. `if (bn) un[s][k] = +U[s][k+n]; else un[s][k] = +north[c];`
11. `U[s+1][k] = T(0.25) * (uw + ue + us + un - h2 * f[k]);`
12. `u[k] = +U[K][k];` for k = 0 … n²−1 (the single write-back)

The reverse sweep is statements 12 → 2 in reverse order, with every loop running backwards and each branch using its recorded bool.
TBR:
- `h2` is live.
- `u[k]` is snapshotted into `U[0][k]` before the update and written once from `U[K][k]` (R6, in-out slot form).
- `U[s][k]` is stored per sweep (R5).
- `uw`, `ue`, `us` and `un` are stored per iteration (R5).
- `bw`, `be`, `bs` and `bn` are recorded per iteration (R4, R5).
- Every reader of `U[s+1][k]` comes later in the forward sweep: cells k+1 and k+n in the same sweep, cells k−1 and k−n in the next sweep, or the write-back. So its adjoint is complete before `adj(U[s+1][k])` runs.
Args: u: private, west: private, east: private, south: private, north: private, f: private (`shared = []`)
Depends on: none
Tests: V1 max rel err 2.2e-15 / 5.9e-15 / 6.0e-15 | V2 max abs err 5.6e-17 / 2.2e-16 / 1.1e-16 (condition factor 1) | V3 ok (all three cases)
- The three cases are K1 n1, K3 n3 and K5 n4. The first uses only the boundary arms; the other two use both arms of every select.
- doctest: 3/3 test cases and 11106/11106 assertions passed.
- `check_stale.py` prints "registry OK" and reports no `STALE (transitive)` dependents.
- Nothing was committed.
Status: review
Judgement calls:
1. **Recorded bools for index-only branches.** The four neighbour selects are ternaries on loop indices, not on values. I still treated them as source-level branches under R4 and recorded one bool per iteration (`b[K][n*n]`), rather than re-computing `c > 0` and so on in the reverse sweep. That follows the canonical rule that a predicate is never re-evaluated. The cost is 4·K·n² bools of storage.
2. **Argument classes.** DESIGN §8 lists "in-place grids" as an example of shared-scattered. I classed `u` as private anyway: the forward writes it in place, so no other thread can use the same array at the same time, and one call owns the whole grid. I classed the read-only `west`, `east`, `south`, `north` and `f` as private too, as one instance's own data. If kernels will share boundary or right-hand-side arrays across a batch, those arguments would need to be uniform instead.
3. **No kink points.** The function is linear and branches only on indices, so it has no kinks and no index parameters (no `j == k` aliasing case). The hand-chosen points are a smooth profile (V1 and V2/V3) and the zero state (V2/V3 only).
4. **Test wiring.** The template parameters `K` and `n` rule out `AAD_VERIFY_ADJOINT_IO`, so the test calls `v1_io`, `v2_io` and `v3_io` directly with flat pack/unpack lambdas, the same pattern as `test_roe_flux.cpp` and `test_burgers_steps.cpp`.