## burgers_steps_adj
Files: written `/tmp/aad-study/B-burgers_steps-full-r1/src/adjoint/burgers_steps_adj.hpp` and `/tmp/aad-study/B-burgers_steps-full-r1/tests/adjoint/test_burgers_steps.cpp`; changed `/tmp/aad-study/B-burgers_steps-full-r1/adjoints.toml` (the existing `pending` entry is now `review`, hash `cd5f936f…` recorded by `--update`)
SSA:
0. `constexpr double burgers_lambda = 0.5` (R7)
1. `U[0][i] = +u0[i]`, i = 0..M-1
   (for n = 0..N-1, i = 0..M-1, with `ip = (i+1)%M`)
2. `const T a = T(0.5) * (U[n][i].v + U[n][ip].v)` (plain T, R7)
3. `b[n][i] = (a >= T(0))` (R4)
4. `if (b[n][i]) F[n][i] = T(0.5)*U[n][i]*U[n][i]; else F[n][i] = T(0.5)*U[n][ip]*U[n][ip];`
   (for i = 0..M-1, with `im = (i+M-1)%M`)
5. `U[n+1][i] = U[n][i] - T(burgers_lambda)*(F[n][i] - F[n][im])`
6. `J[0] = T(0)`
7. `J[i+1] = J[i] + U[N][i]*U[N][i]`, i = 0..M-1
8. `out = +J[M]`

The reverse sweep is statements 8 back to 1 with `adj()` on the left, each loop run backwards over the same bounds, and the recorded `b[n][i]` choosing the branch arm.
TBR: `burgers_lambda` is a constexpr R7 constant. `U[n][i]` is stored per step (R5); statements 4 and 7 need it. `a` is a plain T read from `.v`, used only in the predicate and not needed in reverse. `b[n][i]` is recorded per step from `.v` (R4, R5). `F[n][i]` is stored per step and `J[i]` per iteration (R5). No external state is written, so there is no snapshot.
Args: u0: private
Depends on: none
Tests: V1 max rel err 7.84e-11 (N=8 M=6), 5.12e-11 (N=8 M=6 negative), 4.92e-11 (N=2 M=6), 1.92e-11 (N=1 M=2), 3.41e-12 (N=1 M=1) | V2 max abs err 1.11e-15 / 6.66e-16 / 1.11e-15 / 1.11e-16 / 5.55e-17 | V3 ok (all five cases; 883/883 assertions passed)
Status: review
Judgement calls:
- **`a` is a plain `T`, not an `ad<T>`.** The forward computes it as `S`, but it is used only in the predicate. So R7 makes it non-differentiated: a loop-scoped `const T` read from `.v`. The decision is kept in `bool b[N][M]`, not in `a`.
- **`ip` and `im` are recomputed in the reverse loops.** They are control integers derived only from the loop index, the same pattern as `k` in `stencil_inplace_adj`.
- **`u0` is private, not uniform.** I took one initial grid per thread, as in an ensemble. If the intended device use is many threads sharing one initial state (like `libor_pathwise`'s `L0`), it should be `uniform` instead.
- **Test point margins.** I wasn't permitted to run a scratch program, so the margins are argued analytically:
  - Random points: domains [0.2, 1] and [−1, −0.2] with λ|u| ≤ 0.5 keep the scheme monotone, so |a| ≥ 0.2 at every step.
  - Mixed-sign V1 points: margins (≥ 0.031) were computed by hand for two steps, so these points are in an N = 2 case.
  - N = 8 case: mixed-sign points appear only in V2/V3.
  - Exact-kink points (V2/V3 only): the alternating ±0.5 state (a = 0 at every interface and step), a single a = 0 at step 0, and the zero state.
- **Smallest instantiations.** I added N = 1, M = 2 (periodic wrap both ways) and N = 1, M = 1 (`ip == im == i`).

`check_stale.py` reports "registry OK", so there are no STALE (transitive) dependents. Nothing was committed.