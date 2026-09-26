## burgers_steps_adj
Files: written `/tmp/aad-study/B-burgers_steps-full-r1/src/adjoint/burgers_steps_adj.hpp` and `/tmp/aad-study/B-burgers_steps-full-r1/tests/adjoint/test_burgers_steps.cpp`; changed `/tmp/aad-study/B-burgers_steps-full-r1/adjoints.toml` (status set to `review`, hash stored with `--update`)
SSA:
1. `u[0][i] = +u0[i]` for i = 0..M-1
2. for n = 0..N-1, i = 0..M-1: `b[n][i] = (T(0.5) * (u[n][i].v + u[n][(i + 1) % M].v) >= T(0))`
3. for the same n, i: `if (b[n][i]) F[n][i] = T(0.5) * u[n][i] * u[n][i]; else F[n][i] = T(0.5) * u[n][(i + 1) % M] * u[n][(i + 1) % M]`
4. for n, i: `u[n + 1][i] = u[n][i] - T(burgers_lambda) * (F[n][i] - F[n][(i + M - 1) % M])`
5. `s[0] = u[N][0] * u[N][0]`
6. for i = 1..M-1: `s[i] = s[i - 1] + u[N][i] * u[N][i]`
7. `J = +s[M - 1]`

The reverse sweep is statements 7 to 1 mirrored, with loops running backwards and the same `b[n][i]`. The bools are recorded, not mirrored, following the `sf_substeps` precedent.
TBR: `u[n][i] stored per step (R5); b[n][i] recorded per step from .v (R4, R5); F[n][i] stored per step (R5); s[i] stored per iteration (R5)`. There is no external state because `u0` is never written, so no snapshot is needed.
Args: u0: private
Depends on: none
Tests: V1 max rel err 2.87e-10 (N=4 M=6), 1.02e-9 (N=8 M=8), 1.31e-10 (N=3 M=2), 1.19e-12 (N=2 M=1) | V2 max abs err 2.78e-16, 1.33e-15, 1.11e-16, 5.55e-17 | V3 ok for all four cases (3 test cases passed, 660/660 assertions). `check_stale.py`: registry OK, no `STALE (transitive)` dependents. Five other Tier B entries are still `pending`: roe_flux, lorenz_rk4, stencil_inplace, libor_pathwise, piecewise_mix.
Status: review
Judgement calls:
1. **Wave speed `a`:** it is only used in the predicate, so it is not an SSA local. It is inlined into the recorded bool as `T(0.5) * (u[n][i].v + u[n][ip].v) >= T(0)`, which is the same expression as the forward, read from `.v`.
2. **Periodic indices:** `ip` and `im` are written inline as `(i + 1) % M` and `(i + M - 1) % M`. They are not int locals, so the reverse sweep has the same statement text and needs no index recomputation.
3. **Constant:** `constexpr double burgers_lambda = 0.5;` is kept verbatim as the first forward-sweep line and used as `T(burgers_lambda)`. It is an R7 scalar, allowed by §8, and is not mirrored.
4. **J sum:** the first iteration is peeled (`s[0] = u[N][0] * u[N][0]`) so no `ad<T>` holds the constant `S(0)`, as in llsq_term's R7 fix. This is bitwise identical to the forward, since 0 + x = x, and requires M ≥ 1. The output is then written once as `J = +s[M - 1]`.
5. **u0 is `private`:** it is the initial state a thread owns. The llsq_term coefficient precedent (`uniform`) does not apply.
6. **Kink margins were argued, not computed:** my scratch script that would have printed the margins needed permission to run. For the all-positive and all-negative points I argued the margins instead: each upwind step is a convex combination, so |a| ≥ 0.3. The shock and rarefaction points have |a| ≥ 0.05 at step 0. For later steps and for the random points, I relied on V1 checking every point and component; all passed. Points exactly on the kink (u_i = −u_{i+1}, and the zero state) are in V2/V3 only.
7. **Small cases:** the test also covers M=2 (both neighbours are the same cell) and M=1 (ip == im == i, so F − F cancels). These are the index-aliasing cases.

The scratch file I had created under `build/` was deleted. Nothing was committed.