## stencil_inplace_adj
Files: written `/tmp/aad-study/B-stencil_inplace-full-r4/src/adjoint/stencil_inplace_adj.hpp` and `/tmp/aad-study/B-stencil_inplace-full-r4/tests/adjoint/test_stencil_inplace.cpp`; changed `/tmp/aad-study/B-stencil_inplace-full-r4/adjoints.toml` (entry `stencil_inplace` moved from `pending` to `review`, hash set by `--update`)
SSA: (k written inline as `r * n + c`)
1. `const T h2 = T(1) / T((n + 1) * (n + 1));` (plain T, R7; not mirrored)
2. for k: `U[0][k] = +u[k];` (snapshot of the in-out slot, R6)
3. for s, r, c (fixed loops K, n, n):
   - 3a `if (c > 0) { uw[s][k] = +U[s+1][k-1]; } else { uw[s][k] = +west[r]; }`
   - 3b `if (c < n-1) { ue[s][k] = +U[s][k+1]; } else { ue[s][k] = +east[r]; }`
   - 3c `if (r > 0) { us[s][k] = +U[s+1][k-n]; } else { us[s][k] = +south[c]; }`
   - 3d `if (r < n-1) { un[s][k] = +U[s][k+n]; } else { un[s][k] = +north[c]; }`
   - 3e `U[s+1][k] = T(0.25) * (uw[s][k] + ue[s][k] + us[s][k] + un[s][k] - h2 * f[k]);`
4. for k: `u[k] = +U[K][k];` (the single update of each slot)

The reverse sweep runs 4, then 3e, 3d, 3c, 3b, 3a over s, r, c backwards, then 2, with `adj()` on each left-hand side.
TBR: `h2 (stmt 1) live; u[k] snapshotted into U[0][k] before update (R6); U[s][k] stored per sweep (R5); uw[s][k] stored per iteration (R5); ue[s][k] stored per iteration (R5); us[s][k] stored per iteration (R5); un[s][k] stored per iteration (R5)`. Statement 3e is linear and 3a–3d are copies, so `h2` is the only value any partial reads.
Args: u: private, west: private, east: private, south: private, north: private, f: private
Depends on: none
Tests: V1 max rel err 2.86e-11 (K4 n4), 2.67e-11 (K2 n3), 7.33e-12 (K1 n1), 2.40e-11 (K3 n2) | V2 max abs err 3.33e-16, 1.25e-16, 1.11e-16, 1.11e-16 | V3 ok (all four cases); 13120 of 13120 assertions pass. `check_stale.py` reports "registry OK" with no STALE (transitive) dependents.
Status: review
Judgement calls:
1. **Neighbour selects are not recorded in a bool.** The ternaries `c > 0`, `c < n-1`, `r > 0` and `r < n-1` depend only on the loop indices r and c, not on any value. I wrote them as the same `if (…)` blocks in both sweeps, the way loop bounds are handled, instead of storing per-iteration `bool` arrays under R4. The reviewer may read R4 literally and expect those arrays.
2. **Cell index written inline.** I wrote `k = r * n + c` inline, following the burgers_steps precedent for index arithmetic, rather than declaring `const int k` in each loop body.
3. **All arguments private.** One call runs the whole sequential Gauss–Seidel on one grid, so every array belongs to a single thread and `shared = []`. If a device batch shares one `f` or one set of boundaries across threads, those arguments would be uniform instead.
4. **The test calls the drivers directly.** It uses `v1_io`/`v2_io`/`v3_io` with wrapper lambdas instead of `AAD_VERIFY_ADJOINT_IO`, because that macro cannot name a template instantiation (same as lorenz_rk4 and burgers_steps).
5. **u[0] always gets a zero pre-state adjoint.** Cell 0 is overwritten before anything reads it, so the snapshot's mirror writes exactly 0 into `u[0].a`. That is correct under both the in-out and the pure-output reading, and all `n*n` slots stay marked in-out in the test.
6. **No kink points.** The function is linear and has no branch on a value, so the only hand-chosen points are the quadratic fixed point (f = 4) and the zero state, used for V1 and V2/V3.