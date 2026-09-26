## burgers_steps_adj
Files: written `/tmp/aad-study/B-burgers_steps-full-r3/src/adjoint/burgers_steps_adj.hpp` and `/tmp/aad-study/B-burgers_steps-full-r3/tests/adjoint/test_burgers_steps.cpp`; changed `/tmp/aad-study/B-burgers_steps-full-r3/adjoints.toml` (the `burgers_steps` entry: `pending` → `review`, hash `cd5f936f6721…` recorded with `--update`)
SSA:
0. `constexpr double burgers_lambda = 0.5;` (R7)
1. `U[0][i] = +u0[i]`, for i = 0..M-1 (R8)
- for n = 0..N-1, i = 0..M-1, with `ip = (i+1)%M` as a control integer:
  2. `const T a = T(0.5) * (U[n][i].v + U[n][ip].v);` (plain T, R7)
  3. `b[n][i] = (a >= T(0));` (R4)
  4. `if (b[n][i]) F[n][i] = T(0.5)*U[n][i]*U[n][i]; else F[n][i] = T(0.5)*U[n][ip]*U[n][ip];`
- for n = 0..N-1, i = 0..M-1, with `im = (i+M-1)%M`:
  5. `U[n+1][i] = U[n][i] - T(burgers_lambda) * (F[n][i] - F[n][im]);`
6. `J[0] = U[N][0] * U[N][0];` (first iteration peeled)
7. `J[i] = J[i-1] + U[N][i] * U[N][i]`, for i = 1..M-1
8. `out = +J[M-1];`

The reverse sweep mirrors 8 → 1. Loops run backwards, the recorded `b[n][i]` picks the arm, and statements 0, 2 and 3 have no mirror.
TBR: `burgers_lambda` is a constexpr scalar (R7); `U[n][i]` is stored per step (R5); `a` is a plain T per interface, used in the forward sweep only (R7); `b[n][i]` is recorded per step from `.v` (R4, R5); `F[n][i]` is stored per step (R5); `J[i]` is stored per iteration (R5). No external state is written, so no snapshot is needed.
Args: u0: private (`out` is the scalar return output, so it is not listed)
Depends on: none
Tests: V1 max rel err 1.10e-10 / 6.37e-11 / 3.63e-11 / 2.46e-12 | V2 max abs err 5.00e-16 / 3.33e-16 / 1.11e-16 / 1.11e-16 | V3 ok (all four cases). The cases are, in that order: `<4,8>` right-moving, `<4,8>` left-moving, `<1,2>`, `<3,1>`. doctest: 3 test cases, 709 assertions, 0 failed. `check_stale.py` reports "registry OK", with no STALE (transitive) dependents.
Status: review
Judgement calls:
- **R7 vs. precedent for `J = S(0)`.** I peeled the first iteration (`J[0] = U[N][0]*U[N][0]`) instead of writing `J[0] = T(0)` and mirroring it. I followed llsq_term, which was rejected for an `ad<T>` holding a constant and approved after peeling. gmm_beta and libor_pathwise did mirror `T(0)` inits and were approved, so the precedents conflict. Values stay identical, because the forward's `0 + x` equals `x` exactly.
- **Wave speed `a`.** It is only used in the predicate, so I kept it as a loop-scoped `const T` computed from `.v` rather than an `ad<T>`. It gets no reverse mirror; the recorded `b[n][i]` carries the decision.
- **u0 is private, not uniform.** I treated one initial state per thread as the thread's own element, as stencil_inplace does. It is not a shared calibration input like libor's `L0`.
- **Kink margins were worked out by hand, not by a program.** I wasn't allowed to run a scratch margin-checker (neither the compiled binary nor Python), so the margins in the test comment come from reasoning:
  - The random domains [0.2, 1] and [−1, −0.2] give |a| ≥ 0.2 at every step, because each update is a convex combination of neighbouring cells.
  - For the two mixed-sign `<4,8>` V1 points I stepped the scheme by hand: min |a| is 0.0765 (shock) and 0.029 (expansion), against 10h ≈ 6e-5.
  - The alternating ±0.5 V2/V3 point sits exactly on a = 0 at every interface and step.
  
  V1 passing at these points is consistent with the margins.
- **Aliasing cases.** `<1,2>` (where ip == im) and `<3,1>` (where i == ip == im, so `F[n][i] - F[n][im]` uses the same leaf twice) are included.

Not committed.