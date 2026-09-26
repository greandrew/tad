## burgers_steps_adj
Files:
- written: `/tmp/aad-study/B-burgers_steps-full-r2/src/adjoint/burgers_steps_adj.hpp`
- written: `/tmp/aad-study/B-burgers_steps-full-r2/tests/adjoint/test_burgers_steps.cpp`
- changed: `/tmp/aad-study/B-burgers_steps-full-r2/adjoints.toml` (status `review`; hash `cd5f936f6721…` recorded with `--update`)

SSA:
1. `u[0][i] = +u0[i]`, for i = 0..M-1
2. for n = 0..N-1:
   - 2a. `b[n][i] = (T(0.5) * (u[n][i].v + u[n][(i+1)%M].v) >= T(0))`, for i = 0..M-1 (R4, one recorded bool per step and cell)
   - 2b. `F[n][i] = T(0.5)*u[n][i]*u[n][i]` if `b[n][i]`, else `T(0.5)*u[n][(i+1)%M]*u[n][(i+1)%M]`
   - 2c. `u[n+1][i] = u[n][i] - T(burgers_lambda) * (F[n][i] - F[n][(i+M-1)%M])`, for i = 0..M-1
3. `J[0] = u[N][0]*u[N][0]`
4. `J[i] = J[i-1] + u[N][i]*u[N][i]`, for i = 1..M-1
5. `out = +J[M-1]`

The reverse sweep is this list mirrored: loops run backwards and the recorded `b[n][i]` picks the arm.

TBR: `u[n][i]` stored per step (R5); `F[n][i]` stored per step (R5); `b[n][i]` recorded per step from `.v` (R4, R5); `J[i]` stored per iteration (R5). No external state is written, so no snapshot is needed.

Args: u0: private

Depends on: none (`shared = []`)

Tests: V1 max rel err 6.96e-11 | V2 max abs err 1.11e-15 | V3 ok. These are the worst values over five cases:

| Case | V1 max rel err | V2 max abs err | V3 |
|---|---|---|---|
| N=6 M=8 positive | 6.22555e-11 | 8.88178e-16 | ok |
| N=6 M=8 negative | 6.53025e-11 | 1.11022e-15 | ok |
| N=2 M=4 mixed | 5.4254e-11 | 2.77556e-16 | ok |
| N=3 M=2 | 6.964e-11 | 2.22045e-16 | ok |
| N=2 M=1 | 3.88233e-12 | 5.55112e-17 | ok |

All 17 `adjoint_` tests pass, and `check_stale.py` reports "registry OK" with no STALE (transitive) dependents.

Status: review

Judgement calls:
1. **Peeled first sum term.** The sum's first iteration is peeled (`J[0] = u*u` instead of `J = 0` then `J = J + u*u`), so no `ad<T>` holds the constant 0 (R7). This follows the approved llsq_term re-review; gmm_loglik kept a mirrored `T(0)` start instead. The value is bitwise identical. It requires M ≥ 1, which the forward's `% M` already requires.
2. **Wave speed folded into the recorded bool.** The forward's `a` is only read by the predicate, so it is not differentiated. I folded it into `b[n][i]` using `.v` reads, keeping the forward's `S(0.5)` factor as `T(0.5)`. There is no separate plain-`T` local.
3. **Constants and indices written as in the forward.** `constexpr double burgers_lambda = 0.5;` is the first line of the forward sweep, as with `constexpr int L` in gmm_loglik. `T(burgers_lambda)` keeps the forward's text. The periodic indices `(i+1)%M` and `(i+M-1)%M` are written inline in both sweeps rather than as `ip`/`im` locals.
4. **Kink margins proven by hand, not computed.** Running scratch code to check the random points needed approval that wasn't given; I deleted those scratch files (they were in `build/`). Instead I chose domains where the margin can be proven:
   - Sign-definite domains [0.1,1] and [-1,-0.1]: the upwind update is monotone (λ|f'| ≤ 0.5), so |a| ≥ 0.1 at every step.
   - N=2 M=4 mixed per-argument domain: I bounded it by hand; the arm pattern is (+,−,−,−) at both steps with |a| ≥ 0.015.
   - M=2: a is the conserved mean. M=1: the state never changes.
   - Else-arm V1 hand points, each ≥ 0.028 from the kink: (0.8,0.4,−0.6,−0.9), (−0.8,0.3), −0.6.
   - On-kink points in V2/V3 only: alternating ±0.5 (a = 0 at every interface and step; the tie takes the if-arm) and all zeros.

   One gap: none of the random or V1 points on the N=6 M=8 cases has both arms. Both arms are covered at V1 only by the N=2 M=4 mixed case.
5. **Classification of `u0`.** It is private (the thread's own initial state). The llsq_term precedent classed its array input uniform, but that was because GradBench shares those coefficients across data points; nothing like that applies here.