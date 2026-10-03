## burgers_steps_adj
Files: `/tmp/aad-study/B-burgers_steps-full-r0/src/adjoint/burgers_steps_adj.hpp` (new), `/tmp/aad-study/B-burgers_steps-full-r0/tests/adjoint/test_burgers_steps.cpp` (new), `/tmp/aad-study/B-burgers_steps-full-r0/adjoints.toml` (the burgers_steps entry: status changed from pending to review, hash recorded with `--update`)
SSA:
1. `constexpr double burgers_lambda = 0.5` (R7)
2. `U[0][i] = +u0[i]`, for i = 0…M-1
3. for n = 0…N-1, i = 0…M-1: `ip = (i+1)%M`; `const T a = T(0.5)*(U[n][i].v + U[n][ip].v)`; `b[n][i] = (a >= T(0))`; if b: `F[n][i] = T(0.5)*U[n][i]*U[n][i]`, else `F[n][i] = T(0.5)*U[n][ip]*U[n][ip]`
4. for n = 0…N-1, i = 0…M-1: `im = (i+M-1)%M`; `U[n+1][i] = U[n][i] - T(burgers_lambda)*(F[n][i] - F[n][im])`
5. `J[0] = U[N][0]*U[N][0]`
6. `J[i] = J[i-1] + U[N][i]*U[N][i]`, for i = 1…M-1
7. `out = +J[M-1]`

The reverse sweep is this list in reverse order, with every loop run backwards and the same `b[n][i]` choosing the branch arm.
TBR: burgers_lambda (stmt 1) constexpr scalar (R7); U[n][i] stored per iteration (R5); a (stmt 3) plain T read only by b[n][i] (R7); b[n][i] recorded per iteration from U[n][i].v, U[n][ip].v (R4, R5); F[n][i] stored per iteration (R5); J[i] stored per iteration (R5). `u0` is never written, so nothing needed a snapshot (R6).
Args: u0: private
Depends on: none (`shared = []`, no `profile`)
Tests: V1 max rel err 1.6e-8 (N12 M8) / 3.3e-11 (N1 M2) / 3.6e-12 (N1 M1) | V2 max abs err 1.8e-15 / 8.3e-17 / 5.6e-17 | V3 ok for all three cases (563/563 assertions)
Status: review
Judgement calls:
- **`J` sum:** the forward starts with `J = S(0)`. I peeled the first term into `J[0] = U[N][0]*U[N][0]` so that no `ad<T>` holds a constant (R7). This follows the approved `llsq_term` re-review. `gmm_loglik` was approved with the other approach (an initial `T(0)` mirrored), so the reviewer may prefer that instead. Peeling needs M ≥ 1.
- **Wave speed `a`:** it is only read by the branch test, so it is a plain `T` computed from `.v`, not an `ad<T>` (R7). It appears in the forward sweep only and has no mirror.
- **`ip`/`im` indices:** these are control integers, recomputed inside the reverse loops as `stencil_inplace` does. They are not on the TBR line.
- **`u0` classification:** I classed it as private. Each thread owns its whole initial grid, and the function never touches another thread's data.
- **Test points and branch margins:** the random points in [-1, 1] mix signs. I did not check separately that every branch test stays at least 10h from zero at x and x±h, because the scratch program for that check was blocked (writing outside the repo needs permission). The test comment says so. V1's 1.6e-8 shows no finite-difference step crossed a branch with a visible derivative jump, but that is evidence rather than proof. A crossing next to a near-zero state would have a small jump. The hand points put each branch arm at least 0.2 from zero (all-positive state, its negative, and a sign step) in V1. Exact ties (alternating ±0.5 and all zeros) are in V2/V3 only.
- `check_stale.py` prints "registry OK" and reports no stale dependents.

Not committed.