## stencil_inplace_adj
The adjoint builds cleanly under `-Werror`, passes V1, V2 and V3 on all three test cases, and is registered at `status = "review"`. `check_stale.py` reports "registry OK" with no stale dependents. Nothing was committed.

Files:
- written: `/tmp/aad-study/B-stencil_inplace-full-r2/src/adjoint/stencil_inplace_adj.hpp`
- written: `/tmp/aad-study/B-stencil_inplace-full-r2/tests/adjoint/test_stencil_inplace.cpp`
- changed: `/tmp/aad-study/B-stencil_inplace-full-r2/adjoints.toml` (status `pending` → `review`; hash set by `--update`)

SSA: `U[s][k]` is `u[k]` after `s` sweeps, and `k = r*n + c` is written inline.
1. `h2 = T(1) / T((n+1)*(n+1))` (plain T, R7)
2. `U[0][k] = +u[k]` for k = 0…n²−1 (snapshot of the in-out slots, R6)
3. `bw[s][k] = (c > 0)`; `uw[s][k] = +U[s+1][k-1]` | `+west[r]`
4. `be[s][k] = (c < n-1)`; `ue[s][k] = +U[s][k+1]` | `+east[r]`
5. `bs[s][k] = (r > 0)`; `us[s][k] = +U[s+1][k-n]` | `+south[c]`
6. `bn[s][k] = (r < n-1)`; `un[s][k] = +U[s][k+n]` | `+north[c]`
7. `U[s+1][k] = T(0.25) * (uw + ue + us + un - h2 * f[k])`
8. `u[k] = +U[K][k]` for k = 0…n²−1 (the one write of each slot)

Statements 3–7 run inside the fixed loops over s, r and c. The reverse sweep runs 8, then 7, 6, 5, 4, 3 with s, r and c all counting down, then 2.

TBR:
- `h2` (stmt 1) is a plain T and live.
- Each `u[k]` is snapshotted into `U[0][k]` before its update and written once (stmt 8).
- `U[s][k]` is stored per sweep; `uw`, `ue`, `us`, `un` are stored per iteration (R5).
- `bw`, `be`, `bs`, `bn` are recorded per iteration (R4, R5).
- Reverse ordering is safe:
  - The west and south neighbours (`U[s+1]`) get their adjoint pushed before their own reverse statement consumes it, because k runs downwards.
  - The east and north neighbours (`U[s]`) are consumed in the reverse of sweep s−1, which runs later.

Args: u: private, west: private, east: private, south: private, north: private, f: private

Depends on: none (`shared = []`)

Tests: V1 max rel err 2.27e-11 / 2.06e-11 / 6.88e-12 | V2 max abs err 2.22e-16 / 3.33e-16 / 1.11e-16 | V3 ok (all three cases)
- The three values in each column are for K3 n3, K2 n4 and K1 n1.
- The run totals were 3 test cases and 12150 assertions, with 0 failures.

Status: review

Judgement calls:
1. **Index-only selects treated as R4 branches.** The four ternaries depend only on the loop indices, not on values. I recorded each one as a per-iteration `bool` array, set from the index predicate since there is no `.v` to read. I did this rather than re-checking `c > 0` etc. in the reverse sweep, because the rule says a predicate is never re-evaluated there. This costs four `bool[K][n*n]` arrays.
2. **Neighbour copies kept as locals.** `uw`, `ue`, `us` and `un` are kept as stored per-iteration value copies (`+x`) rather than folded into statement 7. Folding them in would need either 16 combined branch arms or a ternary that picks between two `ad<T>` references, and neither is a canonical form.
3. **All arguments classed private.** DESIGN §8 cites in-place grids as an example of shared-scattered data. Here, though, each call runs every sweep over its own complete grid, so no other thread touches its elements. This follows the `burgers_steps` precedent. If a kernel shares one boundary array or `f` across threads, those arguments would instead be uniform; that depends on how the wrapper is used, not on this body.
4. **Inline index arithmetic.** `k = r*n + c` is written out at every use (as `burgers_steps` does with `ip`/`im`), so no `const int k` statement appears in the reverse sweep without a mirror.
5. **Test points.** The function is affine in every argument, so the test has no kink points. It has no aliasing case either, because no index is a parameter. The hand-chosen points are a Dirichlet problem (u = 0, all four edges 1, f = 0) and a mixed state; both go in the V1 and V2/V3 lists. The K1 n1 case covers the smallest instantiation, where all four selects take the boundary arm.