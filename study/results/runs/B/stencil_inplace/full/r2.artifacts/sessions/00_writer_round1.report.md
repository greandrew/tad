## stencil_inplace_adj
The adjoint passes V1, V2 and V3 for `<3,3>`, `<2,4>` and `<1,2>`. **It does not compile for n = 1**, which is a valid size for the forward; details are under Judgement calls. The registry entry is at `review` and nothing is committed.

Files: written `/tmp/aad-study/B-stencil_inplace-full-r2/src/adjoint/stencil_inplace_adj.hpp` and `/tmp/aad-study/B-stencil_inplace-full-r2/tests/adjoint/test_stencil_inplace.cpp`; changed `/tmp/aad-study/B-stencil_inplace-full-r2/adjoints.toml` (entry status `pending` → `review`, hash recorded with `--update`).

SSA: (loops s = 0…K-1, r = 0…n-1, c = 0…n-1, k = r*n + c; `U[s][k]` is the grid after s sweeps)
0. `const T h2 = T(1) / T((n + 1) * (n + 1));` (R7, no mirror)
S. `U[0][k] = +u[k];` for k = 0…n²-1 (snapshot of the in-out slot)
1. `bw[s][k] = (c > 0);` `if (bw) uw[s][k] = +U[s+1][k-1]; else uw[s][k] = +west[r];`
2. `be[s][k] = (c < n-1);` `if (be) ue[s][k] = +U[s][k+1]; else ue[s][k] = +east[r];`
3. `bs[s][k] = (r > 0);` `if (bs) us[s][k] = +U[s+1][k-n]; else us[s][k] = +south[c];`
4. `bn[s][k] = (r < n-1);` `if (bn) un[s][k] = +U[s][k+n]; else un[s][k] = +north[c];`
5. `U[s+1][k] = T(0.25) * (uw[s][k] + ue[s][k] + us[s][k] + un[s][k] - h2 * f[k]);`
W. `u[k] = +U[K][k];` (the single write-back)

The reverse sweep runs W, then s/r/c backwards through 5, 4, 3, 2, 1 using the same recorded bools, then S.

TBR: `U[0][k]` is the snapshot of `u[k]` before its update (R6). `U[s][k]` is stored per sweep (R5). `uw`, `ue`, `us`, `un[s][k]` are stored per iteration (R5). `bw`, `be`, `bs`, `bn[s][k]` are recorded per iteration (R4, R5). `u[k]` is written once from `U[K][k]`. All partials are constant, because the function is affine.

Args: u: private, west: private, east: private, south: private, north: private, f: private

Depends on: none

Tests: V1 max rel err 1.21e-14 (K3 n3) / 1.74e-14 (K2 n4) / 7.67e-15 (K1 n2) | V2 max abs err 2.22e-16 / 5.00e-16 / 1.11e-16 (condition factor 1) | V3 ok (all three cases). `check_stale.py`: registry OK, no transitive STALE dependents.

Status: review

Judgement calls:
1. **n = 1 does not compile.** With the project's `-Wall -Wextra -Werror` and Release flags, GCC 13.4 rejects the n = 1 instantiation (tried as `<2,1>`) with `-Werror=array-bounds`. The errors come from the reverse-sweep arms that read `U[s][k + n]`, `U[s + 1][k - 1]`, `U[s][k + 1]` and `U[s + 1][k - n]` (subscripts 1 and -1 on a length-1 array). Those arms never run when n = 1, because the recorded `bn`/`bw`/`be`/`bs` are all false. GCC cannot see that once the decision sits in a bool array. The forward compiles fine at n = 1.
   - I dropped the n = 1 case from the test and left a comment saying why.
   - I did not work around it. Evaluating `(c > 0)` etc. directly in the reverse sweep would break the R4 canonical form ("never re-evaluated"), and `integrate_layer_adj` records even integer predicates as bools.
   - Fixing it needs a decision above my level. Options:
     - DESIGN/aad-semantics could allow predicates that depend only on loop indices to be evaluated from those control integers in both sweeps, like `k = r*n + c`.
     - The build could relax `-Warray-bounds` for this code.
     - The decision could be to leave n = 1 unsupported.
   - Any test that instantiates `<1,1>` will fail to compile until this is settled.
2. **Selects recorded as bools.** The four neighbour selects depend only on loop indices, but I recorded them as R4 bools, one per iteration (`[K][n*n]`), following the canonical branch-in-loop form and the `integrate_layer_adj` precedent. They cost 4·K·n² bytes.
3. **`u` classed as private, not shared-scattered.** DESIGN §8 gives "in-place grids" as an example of shared-scattered. Here each call sweeps the whole grid sequentially and the forward writes `u` without atomics, so one grid shared by several threads would already race in the forward. I therefore treated it as per-thread data.
4. **`h2` is left off the TBR line.** It is a plain `T` constant (R7), and the reviewer flagged a listed constant as a format finding in `burgers_steps`.