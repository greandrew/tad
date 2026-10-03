## burgers_steps_adj
Files:
- written: `/tmp/aad-study/B-burgers_steps-full-r4/src/adjoint/burgers_steps_adj.hpp`
- written: `/tmp/aad-study/B-burgers_steps-full-r4/tests/adjoint/test_burgers_steps.cpp`
- changed: `/tmp/aad-study/B-burgers_steps-full-r4/adjoints.toml` (entry `burgers_steps` moved from `pending` to `review`, hash recorded with `--update`)

SSA:
0. `constexpr double burgers_lambda = 0.5;` (R7)
1. `U[0][i] = +u0[i]` for i = 0…M−1
2. for n, i (`ip = (i+1)%M`): `const T a = T(0.5) * (U[n][i].v + U[n][ip].v)` (plain T, R7)
3. `b[n][i] = (a >= T(0))` (R4)
4. `if (b[n][i]) F[n][i] = T(0.5) * U[n][i] * U[n][i]; else F[n][i] = T(0.5) * U[n][ip] * U[n][ip];`
5. for n, i (`im = (i+M-1)%M`): `U[n+1][i] = U[n][i] - T(burgers_lambda) * (F[n][i] - F[n][im])`
6. `Js[0] = T(0)`
7. `Js[i+1] = Js[i] + U[N][i] * U[N][i]`
8. `out = +Js[M]`

TBR: `burgers_lambda` (stmt 0) is an R7 constexpr constant. `U[n][i]` is stored per step (R5). `a` (stmt 2) is a plain T computed from `.v` and used only in the forward sweep (R7). `b[n][i]` is recorded per step from `.v` (R4, R5). `F[n][i]` is stored per step (R5). `Js[i]` is stored per iteration (R5). No external state is written, so there are no snapshots. Both loops are fixed (N and M are template parameters).

Args: u0: private

Depends on: none

Tests:
- V1 max rel err: 2.51e-11 (N4 M6 right-moving), 2.41e-11 (N4 M6 left-moving), 3.24e-11 (N2 M4), 2.02e-15 (N1 M1)
- V2 max abs err: 3.33e-16, 2.22e-16, 4.44e-16, 5.55e-17 (condition factor 1 for all four)
- V3: ok for all four
- ctest `adjoint_burgers_steps`: passed, 640/640 assertions. The existing `primal_burgers_steps` also passed. `check_stale.py`: registry OK, no `STALE (transitive)` dependents.

Status: review

Judgement calls:
1. **Wave speed `a`.** It is a plain `const T` computed from `.v` values, not an `ad<T>`. It only feeds the predicate, so as an `ad<T>` its adjoint would always be zero, which R7 forbids. Earlier adjoints do the same (e.g. `rkf45_step`'s `err[i]`, `sf_substeps`' predicates). It has no reverse statement.
2. **In-place `u`.** It is a local, not external state, so it becomes one SSA row `U[n+1][·]` per step with no R6 snapshot. This works because each step's update reads only `U[n][·]` and that step's `F[n][·]`.
3. **V1 kink margins were worked out by hand, not computed.** I wasn't allowed to write or run a small throwaway margin-checking program (in /tmp or inline Python). The margins are:
   - Random domain [0.1, 1]: stays in (0.09, 1] over 4 steps, so every |a| ≥ 0.09.
   - Random domain [−1, −0.1]: the mirror case, same margin.
   - Mixed V1 point `{-0.4,-0.4,-0.4,0.8,0.8,0.8}` (N4 M6): stepped through all 4 steps by hand, min|a| = 0.0765.
   - Mixed V1 point `{0.8,0.6,-0.2,-0.6}` (N2 M4): min|a| = 0.065.

   All of these are far above 10h ≈ 6e-5. Points exactly on a = 0 are in V2/V3 only: alternating ±0.5, the stationary shock ±1, and u = 0 for M=1.
4. **Aliasing case.** The function has no index parameters. The periodic index wrap is aliasing-tested with the N1 M1 instantiation, where ip == im == i.