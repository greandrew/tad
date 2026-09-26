## burgers_steps_adj
Files: written `/tmp/aad-study/B-burgers_steps-full-r2/src/adjoint/burgers_steps_adj.hpp` and `/tmp/aad-study/B-burgers_steps-full-r2/tests/adjoint/test_burgers_steps.cpp`; changed `/tmp/aad-study/B-burgers_steps-full-r2/adjoints.toml` (entry set to `review`, hash recorded with `--update`)
SSA:
 0. `constexpr double burgers_lambda = 0.5` (R7)
 1. `U[0][i] = +u0[i]`, i = 0..M-1
 2. (loop n = 0..N-1; flux loop i = 0..M-1) `ip = (i+1)%M` (control int)
 3. `a = T(0.5)*(U[n][i].v + U[n][ip].v)` (plain T, R7)
 4. `b[n][i] = (a >= T(0))` (R4)
 5. `if (b[n][i]) F[n][i] = T(0.5)*U[n][i]*U[n][i]; else F[n][i] = T(0.5)*U[n][ip]*U[n][ip]`
 6. (update loop i = 0..M-1) `im = (i+M-1)%M` (control int)
 7. `U[n+1][i] = U[n][i] - T(burgers_lambda)*(F[n][i] - F[n][im])`
 8. `J[0] = T(0) + U[N][0]*U[N][0]` (first iteration peeled)
 9. `J[i] = J[i-1] + U[N][i]*U[N][i]`, i = 1..M-1
 10. `out = +J[M-1]`
 Reverse: 10, 9 (i = M-1..1), 8, then for n = N-1..0: 7 (i = M-1..0), then 5 (i = M-1..0, same `b[n][i]`, arms mirrored as blocks), then 1 (i = M-1..0).
TBR: `burgers_lambda` is a constexpr scalar (R7). `U[n][i]`, `F[n][i]` and `J[i]` are stored per step or iteration (R5). `a` is a plain T used only by its predicate, never read in reverse. `b[n][i]` is recorded per step from `.v`. No external state is written (`u0` is read-only), so no snapshots are needed.
Args: u0: private
Depends on: none
Tests: V1 max rel err 2.64e-09 (N=8,M=6) / 1.58e-09 (N=32,M=8) / 1.96e-12 (N=1,M=1) / 3.63e-11 (N=1,M=2) | V2 max abs err 8.88e-16 / 9.73e-14 / 2.78e-17 / 5.55e-17 | V3 ok (all four cases); 836 of 836 assertions passed. `check_stale.py`: registry OK, no STALE (transitive) dependents.
Status: review
Judgement calls:
- **Starting value of the J sum:** I peeled the first iteration (`J[0] = T(0) + U[N][0]*U[N][0]`) so that no `ad<T>` holds the constant `S(0)`. This follows the llsq_term R7 fix. gmm_loglik instead keeps a `T(0)` initialisation and mirrors it, so the precedents disagree and I chose the stricter one.
- **Wave speed `a`:** it is kept as a named plain-T local computed from `.v`, as the forward declares it, not inlined into the recorded bool. It has no reverse mirror because it is not an `ad<T>` statement.
- **Args class:** `u0` is classified private because each thread owns its whole initial state vector. It is not uniform: it is not a parameter shared across threads.
- **Kink margins:** I could not run a separate check of how far the V1 points' predicates stay from `a = 0`, because running the scratch binary needed approval, so I deleted it. The evidence that no V1 point straddles a kink is that V1 passes at about 1e-9 with the harness step of about 6e-6 on every point.
- **Test setup:** the V2/V3 lists include exact-kink points: `a = 0` at one interface of step 0, and the zero and alternating ±0.5 states, which sit on the tie at every interface of every step. The drivers are called directly with pack/unpack lambdas because `AAD_VERIFY_ADJOINT` cannot name `burgers_steps<N,M>` or take an array argument; lorenz_rk4 and gmm_loglik do the same.

Nothing committed.