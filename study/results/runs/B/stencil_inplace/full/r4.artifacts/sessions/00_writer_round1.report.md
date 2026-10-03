## stencil_inplace_adj
Files:
- written: `/tmp/aad-study/B-stencil_inplace-full-r4/src/adjoint/stencil_inplace_adj.hpp`
- written: `/tmp/aad-study/B-stencil_inplace-full-r4/tests/adjoint/test_stencil_inplace.cpp`
- changed: `/tmp/aad-study/B-stencil_inplace-full-r4/adjoints.toml` (status `pending` → `review`; hash recorded with `--update`)

SSA: `U[s][k]` is cell k after s sweeps.
1. `h2 = T(1) / T((n+1)*(n+1))` (plain T, R7)
2. for k: `U[0][k] = +u[k]` (snapshot, R6)
3. for s < K, r < n, c < n, with k = r·n+c:
   - 3a. `uw[s][k] = +U[s+1][k-1]` if c>0, else `+west[r]`
   - 3b. `ue[s][k] = +U[s][k+1]` if c<n-1, else `+east[r]`
   - 3c. `us[s][k] = +U[s+1][k-n]` if r>0, else `+south[c]`
   - 3d. `un[s][k] = +U[s][k+n]` if r<n-1, else `+north[c]`
   - 3e. `U[s+1][k] = T(0.25)*(uw[s][k]+ue[s][k]+us[s][k]+un[s][k] - h2*f[k])`
4. for k: `u[k] = +U[K][k]` (the single update of each slot)

The reverse sweep runs 4, then 3 (s, r and c all descending, with 3e, 3d, 3c, 3b, 3a in that order), then 2, each with `adj()` on the LHS and the same text.

TBR:
- h2 (stmt 1) is plain T and live (R7).
- U[0][k] is the snapshot of u[k] before its update (R6).
- U[s][k] is stored per sweep (R5).
- uw, ue, us, un [s][k] are stored per iteration (R5).
- u[k] appears on a RHS only in its snapshot and is written once (R6).
- The update is linear with constant coefficients, so no partial needs a value that could be overwritten.
- Gauss–Seidel ordering: `k-1` and `k-n` read `U[s+1]` (this sweep), `k+1` and `k+n` read `U[s]` (previous sweep). All of these are assigned before they are read and never reassigned.

Args: u: private, west: private, east: private, south: private, north: private, f: private (registry `shared = []`)

Depends on: none

Tests (ctest `adjoint_stencil_inplace`, 13365 assertions passed):

| Case | V1 max rel err | V2 max abs err | V3 |
|---|---|---|---|
| K2 n3 | 9.80e-15 | 1.11e-16 (condition factor 1) | ok |
| K3 n4 | 1.43e-14 | 2.78e-16 (condition factor 1) | ok |
| K1 n1 | 2.25e-15 | 5.55e-17 (condition factor 1) | ok |

`check_stale.py` reports "registry OK" and no transitive STALE dependents.

Status: review

Judgement calls:
1. **Neighbour selects.** The four interior/boundary ternaries test only the loop indices `r` and `c`, never a value. I wrote them as `if/else` blocks with the same index test in both sweeps and recorded no `bool`. R4's recorded `bool` is for branches decided on values; here the test is on control integers, like the index arithmetic in `burgers_steps`.
2. **Argument classes.** All arguments are private because one thread owns the whole grid solve. DESIGN §8 cites "in-place grids" as an example of shared-scattered, but that means a grid several threads update. `west/east/south/north` or `f` would be `uniform` only if a kernel shares one boundary or source across all points, and the forward gives no sign of that.
3. **Neighbour copies.** `uw/ue/us/un` are kept as stored SSA locals (`ad<T>[K][n*n]` each) to mirror the forward's named locals, rather than inlining the selects into statement 3e. This costs four extra arrays of storage.
4. **K = 0.** The adjoint needs K ≥ 1: `uw[K][...]` would be a zero-length array. The forward compiles for K = 0; no test uses it.
5. **Test points.** The function has no kinks, so V1 and V2/V3 use the same three hand points (Laplace, Poisson, alternating signs). There is no aliasing case because no indices are parameters.