## stencil_inplace_adj
The adjoint passes V1, V2 and V3 on all three test sizes. The registry entry is at `review`, the hash is recorded, and `check_stale.py` reports "registry OK" with no stale dependents. Nothing was committed.

Files: written `/tmp/aad-study/B-stencil_inplace-full-r0/src/adjoint/stencil_inplace_adj.hpp` and `/tmp/aad-study/B-stencil_inplace-full-r0/tests/adjoint/test_stencil_inplace.cpp`; changed `/tmp/aad-study/B-stencil_inplace-full-r0/adjoints.toml` (status `pending` → `review`, hash set by `--update`).

SSA:
1. `h2 = T(1) / T((n+1)*(n+1))`: an R7 plain `T`, with no reverse statement.
2. `U[0][k] = +u[k]` for k = 0…n²−1: snapshot of the in-out grid.
3. Loop over s = 0…K−1, r = 0…n−1, c = 0…n−1, with k = r·n + c:
   - 3a `bw[s][k] = (c > 0)`, then `uw[s][k] = +U[s+1][k-1]` or `+west[r]`
   - 3b `be[s][k] = (c < n-1)`, then `ue[s][k] = +U[s][k+1]` or `+east[r]`
   - 3c `bs[s][k] = (r > 0)`, then `us[s][k] = +U[s+1][k-n]` or `+south[c]`
   - 3d `bn[s][k] = (r < n-1)`, then `un[s][k] = +U[s][k+n]` or `+north[c]`
   - 3e `U[s+1][k] = T(0.25) * (uw[s][k] + ue[s][k] + us[s][k] + un[s][k] - h2 * f[k])`
4. `u[k] = +U[K][k]`: the single write-back of each slot.

The reverse sweep undoes 4 for k = n²−1…0. It then runs s, r, c all descending with k recomputed, doing 3e, 3d, 3c, 3b, 3a using the same recorded bools. It ends by undoing 2 for k = n²−1…0.

TBR: `h2` is a live R7 constant. `U[0][k]` is the snapshot of the in-out `u[k]` taken before its update (R6). The four bool arrays are recorded per iteration (R4, R5). `uw/ue/us/un[s][k]` are stored per iteration (R5). `U[s+1][k]` is stored per sweep (R5). `u[k]` is written once, and its only read is inside the snapshot. Every statement is linear, so no partial depends on a value.

Args: u: private, west: private, east: private, south: private, north: private, f: private.

Depends on: none.

Tests (all three cases K3 n4, K2 n3, K1 n1; 8 random plus 3 hand-chosen points each):
- V1 max rel err 1.46e-14 / 9.80e-15 / 2.25e-15
- V2 max abs err 2.78e-16 / 1.11e-16 / 5.55e-17, condition factor 1
- V3 ok / ok / ok
- 13365 of 13365 assertions passed.

Status: review

Judgement calls:
1. **Grid-edge selects recorded as bools.** The forward's ternaries test only the loop indices `r` and `c`, not values. I still recorded them as `bool b*[K][n*n]` and mirrored them as `if/else` blocks, following the R4 form and the `b[n][i]` precedent in `burgers_steps_adj`. The alternatives were to re-evaluate `(c > 0)` in the reverse sweep, or to pick the operand inside one expression. Both are cheaper but not a canonical form.
2. **`uw/ue/us/un` stored per iteration.** They are kept as their own `ad<T>` locals (4·K·n² in total) rather than folded into the update statement. This follows SSA and the per-iteration storage rule literally, at the cost of stack size.
3. **Everything classed private.** One call runs Gauss–Seidel over a whole grid, so under the one-point-per-thread layout (DESIGN §8) each thread owns its whole grid. `shared = []`. If a kernel wrapper ever shares boundaries or `f` across threads, those arguments would need to become uniform.
4. **No value kinks.** The function is linear in all its arguments, so there are no kink points. The hand-chosen points are the zero state, the harmonic fixed point (every value 1, `f = 0`) and a hot west wall with a unit source; they appear in both the V1 and V2/V3 lists.