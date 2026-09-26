## stencil_inplace_adj
Files: written `/tmp/aad-study/B-stencil_inplace-full-r4/src/adjoint/stencil_inplace_adj.hpp` and `/tmp/aad-study/B-stencil_inplace-full-r4/tests/adjoint/test_stencil_inplace.cpp`; changed the `stencil_inplace` entry in `/tmp/aad-study/B-stencil_inplace-full-r4/adjoints.toml` (`status = "review"`, hash set by `--update`, now `e1a137fd…`). Cell k = r*n+c is stored as `[r][c]`.
SSA:
0. `h2 = T(1)/T((n+1)*(n+1))` (plain T, R7)
1. `U[0][r][c] = +u[r*n+c]` for every r, c (snapshot of the in-out slot, R6/R8)
2. `bw[s][r][c] = (c > 0)`; `uw[s][r][c] = bw ? +U[s+1][r][c-1] : +west[r]` (block arms)
3. `be[s][r][c] = (c < n-1)`; `ue[s][r][c] = be ? +U[s][r][c+1] : +east[r]`
4. `bs[s][r][c] = (r > 0)`; `us[s][r][c] = bs ? +U[s+1][r-1][c] : +south[c]`
5. `bn[s][r][c] = (r < n-1)`; `un[s][r][c] = bn ? +U[s][r+1][c] : +north[c]`
6. `U[s+1][r][c] = T(0.25)*(uw + ue + us + un - h2*f[r*n+c])` (statements 2–6 run inside the loops s < K, r < n, c < n)
7. `u[r*n+c] = +U[K][r][c]` (single write-back)

The reverse sweep is the exact mirror: all loops run backwards, the recorded bools are reused and the arms are mirrored as blocks.
TBR: Statement 6 is linear, so its partials need only h2, which is a plain constant and still live. Statements 2–5 are identity copies. u is read only in its snapshot and written once. U, uw, ue, us and un are stored per iteration (R5). The bools bw, be, bs and bn are recorded per iteration (R4, R5). No other state needs recording.
Args: u: private, west: private, east: private, south: private, north: private, f: private
Depends on: none
Tests: V1 max rel err 2.67e-11 (<2,3>, 10 points, 9 outputs), 3.78e-11 (<3,4>, 10 points, 16 outputs) | V2 max abs err 1.39e-16 (<2,3>), 2.22e-16 (<3,4>) | V3 ok (<2,3>), ok (<3,4>). All 6 test cases passed (11960 checks). `check_stale.py` reports "registry OK", with no stale or transitive-stale entries.
Status: review
Judgement calls:
1. **The adjoint does not compile for n ≤ 2.** Under `-Werror`, GCC's `-Warray-bounds` rejects the reverse sweep for n = 1 and n = 2. In the reverse sweep the arms are selected by the recorded bools loaded from memory, and GCC cannot work out which arm runs. When it fully unrolls the r/c loops it therefore sees constant out-of-range indices (`c-1 = -1`, `c+1 = n`, `r±1`) in arms that never execute. Every fix I could see would put non-canonical text in the body: re-evaluating `c > 0` in the reverse sweep, clamping indices, or a pragma. So I left the body canonical and test only n = 3 and n = 4. If n ≤ 2 must be supported, that needs a decision on the canonical form or the build flags; the adjoint does not need changing.
2. **Index-only selects are treated as R4 branches.** The four ternaries depend only on the int indices r and c, not on data. I still recorded one bool per (s, r, c) iteration and mirrored the arms as blocks, rather than treating the selects like loop bounds. This stores K times more bools than strictly needed.
3. **Neighbour values get their own SSA locals.** The forward's `uw/ue/us/un` locals became per-iteration SSA arrays filled with `+x` copies. Putting the selects inline would have needed 16 combined arm blocks.
4. **All arguments are private, and `shared = []`.** One call owns the whole grid and its boundaries, and there are no index parameters. So I did not follow the "in-place grids" example DESIGN §8 gives for shared-scattered, and the test has no aliasing case. If a kernel wrapper shares the boundary arrays or `f` across threads, those arguments become uniform.
5. **The test covers two configurations**, `<K=2, n=3>` and `<K=3, n=4>`, in the `ode_rk4_step` flat-pack style. The two hand-chosen points are a discrete-harmonic fixed point (u = x + y, f = 0) and a Poisson start (u = 0, f = 1). The function is linear, so there are no kinks to place points around.

Nothing was committed.