## stencil_inplace_adj
Files: I wrote `/tmp/aad-study/B-stencil_inplace-full-r0/src/adjoint/stencil_inplace_adj.hpp` and `/tmp/aad-study/B-stencil_inplace-full-r0/tests/adjoint/test_stencil_inplace.cpp`, and changed `/tmp/aad-study/B-stencil_inplace-full-r0/adjoints.toml` (status set to `review`; `--update` stored hash `e1a137fd2a64…`).
SSA:
0. `const T h2 = T(1) / T((n + 1) * (n + 1));` (R7 plain T)
1. `for k: U[0][k] = +u[k];` (snapshot of the in-out slots, R6)
   Loop over `s < K`, `r < n`, `c < n`, with `const int k = r * n + c;`:
2. `bw[s][k] = (c > 0);` `if (bw) uw[s][k] = +U[s+1][k-1]; else uw[s][k] = +west[r];`
3. `be[s][k] = (c < n - 1);` `if (be) ue[s][k] = +U[s][k+1]; else ue[s][k] = +east[r];`
4. `bs[s][k] = (r > 0);` `if (bs) us[s][k] = +U[s+1][k-n]; else us[s][k] = +south[c];`
5. `bn[s][k] = (r < n - 1);` `if (bn) un[s][k] = +U[s][k+n]; else un[s][k] = +north[c];`
6. `U[s+1][k] = T(0.25) * (uw[s][k] + ue[s][k] + us[s][k] + un[s][k] - h2 * f[k]);`
7. `for k: u[k] = +U[K][k];` (the single write-back)
   The reverse sweep is: step 7 over k descending, then the loop nest descending with steps 6, 5, 4, 3, 2 (same recorded bools), then step 1 over k descending.
TBR: `h2` is an R7 constant and stays live. `u` is snapshotted into `U[0][k]` before its update (R6); it is read only in that snapshot and written once. `U[s][k]` is stored per sweep (R5). `uw`/`ue`/`us`/`un[s][k]` are stored per iteration (R5). `bw`/`be`/`bs`/`bn[s][k]` are recorded per iteration (R4, R5). Every statement is linear, so no partial depends on a stored value; the storage only gives each read its own SSA leaf. The Gauss-Seidel in-place reads map as follows: west and south read `U[s+1]` (already swept), east and north read `U[s]`.
Args: u: private, west: private, east: private, south: private, north: private, f: private
Depends on: none
Tests: V1 max rel err 2.27338e-11 (10 points, 9 outputs) | V2 max abs err 2.22045e-16 | V3 ok (3/3 test cases, 3310/3310 assertions)
Status: review
Judgement calls:
1. **Branches on loop indices.** All four ternaries depend only on the loop indices `c` and `r`, not on any `.v`. I still recorded them as bools, one per iteration (`b*[K][n*n]`), because the step-2 rule says a branch inside a loop records one element per iteration. That repeats each decision across the K sweeps, since the predicate does not depend on `s`. The reverse sweep never re-evaluates the predicates.
2. **`const int k = r * n + c;` in both loop nests.** The forward declares `k` inside the loop body, so the reverse loop cannot see it. I restated it at the top of the reverse loop body, as index bookkeeping rather than a mirrored statement. The reviewer may prefer it written differently.
3. **All arguments private, `shared = []`.** DESIGN §8 lists "in-place grids" as an example of shared-scattered. Here, though, the call owns the whole grid, and no index parameter selects a slot that other threads share. This follows the precedent of `ode_rk4_step`, whose in-out array is registered private.
4. **Test configuration.** The test is instantiated only at K = 3, n = 3 (30 flat arguments). With n = 3 every predicate arm is taken, at corner, edge and centre cells. The function is linear, so there are no kink points, and with no index parameters there is no aliasing case. The two hand-chosen points are unit boundaries with f = 0, and zero boundaries with f = 1.

`check_stale.py` reports "registry OK" with no STALE (transitive) dependents. Nothing was committed.