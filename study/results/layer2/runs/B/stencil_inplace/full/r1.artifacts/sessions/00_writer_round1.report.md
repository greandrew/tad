## stencil_inplace_adj
Files: written `/tmp/aad-study/B-stencil_inplace-full-r1/src/adjoint/stencil_inplace_adj.hpp` and `/tmp/aad-study/B-stencil_inplace-full-r1/tests/adjoint/test_stencil_inplace.cpp`; changed `/tmp/aad-study/B-stencil_inplace-full-r1/adjoints.toml` (the `stencil_inplace` entry is now `pending` → `review`, and `forward_sha256` was set to `e1a137fd…` by `--update`)
SSA: (k = r·n + c; `U[s][k]` is cell k after s sweeps)
1. `const T h2 = T(1) / T((n+1)*(n+1));` (R7, plain T, no mirror)
2. for k = 0..n²−1: `U[0][k] = +u[k];` (snapshot of the in-out slot)
3. for s, r, c: `bw[s][k] = (c > 0);` then `if (bw) uw[s][k] = +U[s+1][k-1]; else uw[s][k] = +west[r];`
4. `be[s][k] = (c < n-1);` then `if (be) ue[s][k] = +U[s][k+1]; else ue[s][k] = +east[r];`
5. `bs[s][k] = (r > 0);` then `if (bs) us[s][k] = +U[s+1][k-n]; else us[s][k] = +south[c];`
6. `bn[s][k] = (r < n-1);` then `if (bn) un[s][k] = +U[s][k+n]; else un[s][k] = +north[c];`
7. `U[s+1][k] = T(0.25) * (uw[s][k] + ue[s][k] + us[s][k] + un[s][k] - h2 * f[k]);`
8. for k: `u[k] = +U[K][k];` (the single write-back)

The reverse sweep is statements 8…2 mirrored, and every loop runs backwards.
TBR: h2 (stmt 1) plain T, live (R7); U[0][k] snapshot of u[k] before its update (R6); U[s][k] stored per sweep (R5); uw/ue/us/un[s][k] stored per iteration (R5); bw/be/bs/bn[s][k] recorded per iteration (R4, R5); u[k] in-out slots, read only in their snapshot and written once
Args: u: private, west: private, east: private, south: private, north: private, f: private
Depends on: none
Tests: V1 max rel err 1.99e-11 (K3 n3), 1.38e-11 (K2 n4), 6.88e-12 (K1 n1) | V2 max abs err 2.22e-16 (K3 n3), 3.33e-16 (K2 n4), 1.11e-16 (K1 n1) | V3 ok (all three cases)
Status: review
Judgement calls:
- **Index-only selects.** The four `?:` neighbour selects depend only on the loop indices `c` and `r`, never on values. I still recorded them as R4 bools, one per iteration (`bw[s][k]` etc.), and did not re-evaluate them in the reverse sweep. That follows R4 and the "one `bool` per loop iteration" rule literally, at the cost of 4·K·n² bools. The alternative is to re-evaluate the index predicates inline, as `burgers_steps_adj` does for its `%` index arithmetic.
- **Neighbour copies.** The forward's `const S uw = …` became stored `ad<T>` locals, written as `+x` copies (R8), rather than reference aliases, so every statement follows a canonical form.
- **All arguments private.** Each call runs the whole sequential Gauss–Seidel sweep on its own grid, so no other thread touches its elements. `shared = []`. Classifying `f` or the edges as uniform would only be right if a kernel wrapper shared one RHS or boundary across threads; nothing in the forward says so.
- **Pre-state `u[0]` has zero adjoint.** It is never read: its old value is overwritten before any cell reads it as an east or north neighbour. It is still snapshotted and mirrored, so the slot's adjoint is correctly replaced with 0.
- **Test coverage.** There is no aliasing case because no indices are parameters. There are no kink points because the function is linear.

`python3 tools/check_stale.py` reports "registry OK" (exit 0), with no stale dependents. Nothing was committed.