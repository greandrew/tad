## stencil_inplace_adj
Files: written `/tmp/aad-study/B-stencil_inplace-full-r3/src/adjoint/stencil_inplace_adj.hpp` and `/tmp/aad-study/B-stencil_inplace-full-r3/tests/adjoint/test_stencil_inplace.cpp`; changed `/tmp/aad-study/B-stencil_inplace-full-r3/adjoints.toml` (the `stencil_inplace` entry went from `pending` to `review`; the hash was set by `--update`)
SSA:
 0. `h2 = T(1) / T((n + 1) * (n + 1))`: a plain `T` under R7, with no mirror
 1. `U[0][k] = +u[k]` for k = 0 … n²−1: snapshot of the in-out slots (R6, R8)
 For s = 0…K−1, r = 0…n−1, c = 0…n−1, with k = r·n + c:
 2. `uw[s][k] = +((c > 0) ? U[s + 1][k - 1] : west[r])`
 3. `ue[s][k] = +((c < n - 1) ? U[s][k + 1] : east[r])`
 4. `us[s][k] = +((r > 0) ? U[s + 1][k - n] : south[c])`
 5. `un[s][k] = +((r < n - 1) ? U[s][k + n] : north[c])`
 6. `U[s + 1][k] = T(0.25) * (uw[s][k] + ue[s][k] + us[s][k] + un[s][k] - h2 * f[k])`
 7. `u[k] = +U[K][k]` for k = 0 … n²−1: the single write-back of each slot
 The reverse sweep is 7, then 6→2 per cell with s, r and c all counting down, then 1, each with `adj(...)` on the LHS.
 Why the state renames this way: under Gauss–Seidel the west and south neighbours have already been written in the current sweep, so they are `U[s+1]`. The east and north neighbours have not, so they are `U[s]`.
TBR: `u[k]` is snapshotted into `U[0][k]` before the update (R6). `U[s][k]` is stored per sweep, and `uw`, `ue`, `us`, `un` are stored per iteration (R5). No partial needs a value, because the function is linear, so the stored locals are only there to satisfy SSA. No bools are recorded, because every select depends only on loop indices.
Args: u: private, west: private, east: private, south: private, north: private, f: private
Depends on: none
Tests: V1 max rel err 2.74e-11 (K3 n4) / 3.28e-11 (K2 n3) / 6.88e-12 (K1 n1) | V2 max abs err 1.11e-16 / 1.25e-16 / 1.11e-16 | V3 ok (all three cases); 11106 assertions passed
Status: review
Judgement calls:
1. **Neighbour selects.** The forward's `?:` selects depend only on the loop indices `c` and `r`, never on `.v`. I treated them as index arithmetic, like the `% M` in `burgers_steps`: they appear inline with identical text in both sweeps, on the `ad<T>` lvalues, with no recorded `bool`. The R4 reading would instead be if/else blocks with the same predicate.
2. **Keeping the neighbour copies.** The forward's `uw`/`ue`/`us`/`un` value copies stay as SSA locals (`+x`) stored per iteration, rather than being inlined into statement 6. This keeps the SSA a literal renaming of the forward.
3. **`h2` left off the TBR line.** It is a plain-`T` R7 constant, and earlier reviews flagged listing a constant there as a format finding (the `burgers_steps` notes).
4. **Everything classified private.** DESIGN §8 lists "in-place grids" as an example of shared-scattered. Here, though, a single call sweeps the whole grid sequentially and writes `u` in place, so two threads sharing `u` would already race in the forward. I read one grid as one thread's point, so `shared = []`.
5. **u when n = 1.** In that case the pre-state of `u` is never read, so `u` is effectively a pure output. The in-out form still meets that contract (the pre-state adjoint comes out as 0), and the K1 n1 case tests it.
6. **Test harness calls.** The test calls the `_io` drivers directly with packing lambdas, because `AAD_VERIFY_ADJOINT_IO` cannot name `stencil_inplace<K, n>`. `lorenz_rk4` and `burgers_steps` do the same.
7. **No kink points.** The function is linear in every argument, so there are no kinks to test near. The hand-chosen points are the zero state (V2/V3) and the harmonic fixed point: all values 1 with f = 0 (V1 and V2/V3).

`check_stale.py` reports "registry OK", with no `STALE (transitive)` dependents. Nothing is committed.