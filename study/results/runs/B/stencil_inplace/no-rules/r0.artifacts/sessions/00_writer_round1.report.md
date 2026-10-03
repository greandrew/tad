## stencil_inplace_adj
Files: written `/tmp/aad-study/B-stencil_inplace-no-rules-r0/src/adjoint/stencil_inplace_adj.hpp` and `/tmp/aad-study/B-stencil_inplace-no-rules-r0/tests/adjoint/test_stencil_inplace.cpp`; changed `/tmp/aad-study/B-stencil_inplace-no-rules-r0/adjoints.toml` (status `pending` → `review`, plus the hash set by `--update`)
SSA: (loops are s = 0..K-1, r = 0..n-1, c = 0..n-1 with k = r·n + c)
1. `h2 = T(1)/T((n+1)²)`, a plain constant
2. `U[0][k] = +u[k]` for k = 0..n²-1 (snapshot of the pre-state)
3. `uw[s][k] = (c > 0) ? +U[s+1][k-1] : +west[r]`
4. `ue[s][k] = (c < n-1) ? +U[s][k+1] : +east[r]`
5. `us[s][k] = (r > 0) ? +U[s+1][k-n] : +south[c]`
6. `un[s][k] = (r < n-1) ? +U[s][k+n] : +north[c]`
7. `U[s+1][k] = T(0.25)·(uw + ue + us + un − h2·f[k])`
8. `u[k] = +U[K][k]` for k = 0..n²-1 (the single update of each in-out slot)

The reverse sweep runs the same statements in reverse order (8, then 7→3 inside s/r/c loops that count down, then 2), with `adj(...)` on the left-hand side.
TBR: `h2 (stmt 1) plain constant, live; U[0][k] (stmt 2) u[k] snapshotted before update; uw[s][k], ue[s][k], us[s][k], un[s][k] (stmts 3-6) stored per iteration; U[s+1][k] (stmt 7) stored per sweep; u[k] (stmt 8) written once from U[K][k]`.
- The function is linear, so no partial needs a stored value. The real work is the in-place grid: renaming it per sweep means the west/south neighbours read `U[s+1]` and the east/north neighbours read `U[s]`.
- Every select tests loop indices only, so no `bool` is recorded and there are no kinks.
- Loops have fixed compile-time trip counts (K, n).
- The pre-state of `u[0]` is never read (it is neither an east nor a north neighbour of anything), so its pre-state adjoint is 0 by construction.
Args: u: private (in-out); west: private; east: private; south: private; north: private; f: private
Depends on: none
Tests: 4 instances: <3,3>, <2,4>, <5,2>, <1,1>.
- V1 max rel err 1.23e-14 / 1.49e-14 / 1.15e-14 / 2.25e-15
- V2 max abs err 2.22e-16 / 5.00e-16 / 2.50e-16 / 5.55e-17 (condition factor 1)
- V3 ok (all four)
- ctest `adjoint_stencil_inplace`: 3/3 test cases passed
- `check_stale.py`: `registry OK`, no `STALE (transitive)` dependents
Status: review
Judgement calls:
1. **ARGS classes:** I assumed one call owns a whole grid instance, so every argument is *private* and `shared = []`. If a kernel wrapper does domain decomposition, with the boundary arrays aliasing neighbouring blocks' `u`, then west/east/south/north would need to be *shared-scattered*. If every thread reads one common boundary or `f` array, they would need to be *uniform*. The caller should confirm.
2. **Neighbour locals kept:** The forward's `uw/ue/us/un` temporaries are kept as stored SSA locals (stmts 3–6), written as a ternary over two `+leaf` nodes, rather than inlined into stmt 7. This mirrors the forward text statement by statement, at the cost of 4·K·n² extra `ad<T>` of stack.
3. **Test points:** There is no data kink, so the hand points are only the constant harmonic fixed point (u = boundaries = 1, f = 0), an asymmetric point, and the zero state (V2/V3 only). The domains are arbitrary: [-1, 1] for u and the boundaries, [-10, 10] for f.