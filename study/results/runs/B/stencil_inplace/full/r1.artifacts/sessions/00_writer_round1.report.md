## stencil_inplace_adj
The adjoint and its test pass V1, V2 and V3 on all four test instantiations. The registry entry is at `review` and nothing is committed. `check_stale.py` prints "registry OK", so there are no STALE (transitive) dependents.

Files: written `/tmp/aad-study/B-stencil_inplace-full-r1/src/adjoint/stencil_inplace_adj.hpp` and `/tmp/aad-study/B-stencil_inplace-full-r1/tests/adjoint/test_stencil_inplace.cpp`; changed `/tmp/aad-study/B-stencil_inplace-full-r1/adjoints.toml` (status `review`, hash set by `--update`, `depends_on = []`, `shared = []`, no `profile`).

SSA:
0. `h2 = T(1) / T((n+1)*(n+1))`: an R7 plain `T`, with no reverse statement.
1. `U[0][k] = +u[k]` for k = 0 … n²−1 (snapshot of the in-out slot, R6).
   Then for s = 0 … K−1, r = 0 … n−1, c = 0 … n−1, with `k = r*n + c`:
2. `uw[s][k] = +U[s+1][k-1]` if `c > 0`, else `+west[r]`
3. `ue[s][k] = +U[s][k+1]` if `c < n-1`, else `+east[r]`
4. `us[s][k] = +U[s+1][k-n]` if `r > 0`, else `+south[c]`
5. `un[s][k] = +U[s][k+n]` if `r < n-1`, else `+north[c]`
6. `U[s+1][k] = T(0.25) * (uw[s][k] + ue[s][k] + us[s][k] + un[s][k] - h2 * f[k])`
7. `u[k] = +U[K][k]` for k = 0 … n²−1 (the single update of the slot).

The reverse sweep runs 7, then s, r, c backwards through statements 6, 5, 4, 3, 2 (same index-select blocks), then 1 backwards.

TBR:
- Every statement is linear, so no partial reads a value.
- `U[s][k]`, `uw/ue/us/un[s][k]` are stored per sweep (R5).
- `U[0][k]` is the snapshot of `u[k]` (R6).
- Each `u[k]` is read only in its snapshot and written once.
- `h2` is an R7 constant.

Args: u: private (in-out), west: private, east: private, south: private, north: private, f: private

Depends on: none

Tests: V1 max rel err 7.97e-15 (K3 n3), 5.94e-15 (K2 n4), 6.40e-15 (K4 n2), 2.25e-15 (K1 n1) | V2 max abs err 2.22e-16, 5.00e-16, 1.11e-16, 5.55e-17 (condition factor 1 in all four) | V3 ok (all four); 14432 assertions, 0 failed

Status: review

Judgement calls:
1. **Neighbour selects have no recorded `bool`.** `c > 0`, `c < n-1`, `r > 0` and `r < n-1` depend only on the loop indices, never on `.v`. So I did not use the R4 value-branch form: they are re-evaluated from the same indices in the reverse sweep, like loop bounds, and are written as mirrored `if/else` blocks. For the same reason `const int k = r * n + c;` is repeated in the reverse loop body as a control integer.
2. **All arguments are private.** DESIGN §8 lists "in-place grids" under shared-scattered. I chose private because one call sweeps the whole grid sequentially and in place, so any other thread touching `u` or the boundary arrays would already race in the forward. That means one thread per grid instance. A reviewer who reads §8 literally may disagree.
3. **Stack storage grows with `K` and `n`.** The forward's per-cell copies `uw/ue/us/un` are kept as separate SSA statements, stored per sweep, rather than inlined as renamings. The adjoint therefore holds 5·K·n² + n² `ad<T>` on the stack, about 330 KB at K = n = 16, which could limit large instantiations on device.
4. **Test coverage.** There are no kinks, so the hand points (zero, the constant fixed point with f = 0, and a checkerboard) are in both the V1 and V2/V3 lists. Indices are not parameters, so there is no aliasing case.