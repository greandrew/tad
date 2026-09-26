## stencil_inplace_adj
Files: written `/tmp/aad-study/B-stencil_inplace-full-r1/src/adjoint/stencil_inplace_adj.hpp` and `/tmp/aad-study/B-stencil_inplace-full-r1/tests/adjoint/test_stencil_inplace.cpp`; changed `/tmp/aad-study/B-stencil_inplace-full-r1/adjoints.toml` (the `stencil_inplace` entry: status `pending` → `review`, and `forward_sha256` set by `--update`)
SSA: (k ≡ `r * n + c`, written out inline at every use; loops are s = 0..K-1, r = 0..n-1, c = 0..n-1)
0. `h2 = T(1) / T((n + 1) * (n + 1))` is a plain-T R7 constant and is not mirrored
1. for each k: `w[0][k] = +u[k]` (snapshot of the in-out slot, R6)
2. `bw[s][k] = (c > 0)`
3. `if (bw) uw[s][k] = +w[s + 1][k - 1]; else uw[s][k] = +west[r]`
4. `be[s][k] = (c < n - 1)`
5. `if (be) ue[s][k] = +w[s][k + 1]; else ue[s][k] = +east[r]`
6. `bs[s][k] = (r > 0)`
7. `if (bs) us[s][k] = +w[s + 1][k - n]; else us[s][k] = +south[c]`
8. `bn[s][k] = (r < n - 1)`
9. `if (bn) un[s][k] = +w[s][k + n]; else un[s][k] = +north[c]`
10. `w[s + 1][k] = T(0.25) * (uw + ue + us + un - h2 * f[k])`
11. for each k: `u[k] = +w[K][k]` (the only write to the slot)
The reverse sweep runs 11, then the loop nest with s, r, c all descending and 10, 9, 7, 5, 3 inside, then 1. It reuses the recorded bools and never evaluates the predicates again.
TBR: `h2` is an R7 constant. `u[k]` is copied into `w[0][k]` before any update and written once from `w[K][k]`. `w[s][k]` is stored per sweep and cell (R5). `uw`, `ue`, `us`, `un` are stored per iteration (R5). `bw`, `be`, `bs`, `bn` are recorded per iteration (R4, R5). Every partial is constant (the copies have partial 1 and stmt 10 is linear), so no value has to be live at a reverse position.
Args: u: private, west: private, east: private, south: private, north: private, f: private
Depends on: none
Tests: V1 max rel err 1.38e-11 (<1,1>), 1.91e-11 (<2,3>), 3.00e-11 (<3,4>) | V2 max abs err 5.55e-17, 1.39e-16, 2.22e-16 | V3 ok for all three cases. The full ctest suite passes (25/25) and `check_stale.py` reports `registry OK` with no STALE (transitive) dependents; only the 5 other tier-B entries show as PENDING.
Status: review
Judgement calls:
- **All arguments are private, `shared = []`.** One call works on one grid, so one thread owns the whole point. The neighbour writes stay inside that thread's own arrays, so no other thread writes to them. This would change only if a kernel wrapper split a single grid across threads, and that cannot happen with a sequential Gauss–Seidel sweep.
- **The index `k = r * n + c` is written out inline.** It is a non-differentiated `int`. Writing it at each use keeps the forward and reverse statements textually identical, which a mirrored `const int k` declaration would not.
- **The four neighbour branches are recorded per iteration.** Their conditions depend only on the `int` loop indices, but the canonical form says predicates are never evaluated again in the reverse sweep. So each one is kept in a `bool [K][n * n]` array.
- **All of `u` is treated as in-out, including `u[0]`.** The pre-state of `u[0]` is never read, so the snapshot `w[0][0]` is dead and `u[0].a` comes out exactly 0. That matches both the in-out and the pure-output reading of §4.
- **Test setup.** The arrays are flattened in signature order (N = 2n² + 4n) and run through the `_io` drivers with custom pack/unpack lambdas, as in `test_ring_fractions`. There are three instantiations: <K,n> = <1,1> (every neighbour comes from a boundary), <2,3> and <3,4>. There are no hand-chosen points: the function is linear, its only branches depend on indices (so there are no kinks), and it has no index parameters (so no aliasing case).

Nothing was committed.