## burgers_steps_adj
Files: written `/tmp/aad-study/B-burgers_steps-full-r1/src/adjoint/burgers_steps_adj.hpp` and `/tmp/aad-study/B-burgers_steps-full-r1/tests/adjoint/test_burgers_steps.cpp`; changed `/tmp/aad-study/B-burgers_steps-full-r1/adjoints.toml` (the burgers_steps entry is now `status = "review"`, and `--update` stored hash `cd5f936f…`).
SSA:
0. `constexpr double burgers_lambda = 0.5;` (R7)
1. `u[0][i] = +u0[i];` for i = 0…M-1
2. for n = 0…N-1, i = 0…M-1, with `ip = (i+1)%M`: `b[n][i] = (T(0.5) * (u[n][i].v + u[n][ip].v) >= T(0));`
3. `if (b[n][i]) { F[n][i] = T(0.5) * u[n][i] * u[n][i]; } else { F[n][i] = T(0.5) * u[n][ip] * u[n][ip]; }`
4. for n = 0…N-1, i = 0…M-1, with `im = (i+M-1)%M`: `u[n+1][i] = u[n][i] - T(burgers_lambda) * (F[n][i] - F[n][im]);`
5. `J[0] = u[N][0] * u[N][0];` (first iteration of the sum peeled)
6. `J[i] = J[i-1] + u[N][i] * u[N][i];` for i = 1…M-1
7. `out = +J[M-1];`

The reverse sweep is the exact mirror: 7, 6 (i = M-1…1), 5, then for n = N-1…0 the stmt 4 loop reversed, then the stmt 3 loop reversed on the same `b[n][i]`, then 1 (i = M-1…0).
TBR: `burgers_lambda` (stmt 0) is a constexpr scalar and stays live (R7). `u[n][i]` is stored per step (R5); stmt 3 reads it at the reverse position and it is never overwritten. `b[n][i]` is recorded per step from `.v` (R4, R5). `F[n][i]` is stored per step (R5); stmt 4 is linear in it. `J[i]` (stmts 5–6) is live. No external state is written (`u0` is a const input), so nothing needs a snapshot.
Args: u0: private
Depends on: none
Tests: V1 max rel err 2.4e-11 (N8 M6 right-moving) / 1.2e-11 (N8 M6 left-moving) / 1.5e-11 (N1 M3) / 2.0e-15 (N1 M1) | V2 max abs err 4.4e-16 / 5.6e-16 / 2.2e-16 / 5.6e-17 (condition factor 1 in all four) | V3 ok (all four specs)
Status: review
Judgement calls:
1. **Accumulator initialisation.** The forward's `J = S(0)` was peeled into `J[0] = u[N][0]*u[N][0]` rather than kept as `J[0] = T(0)` with the mirror `adj(J[0]) = T(0)`. DESIGN R7 says a constant must never sit in an `ad<T>` with a dead adjoint, and llsq_term was fixed the same way after review. gmm_beta is an approved precedent for the other choice, so a reviewer could reasonably have written it that way. The numbers are unchanged: 0 + x² = x² exactly. The adjoint therefore needs N >= 1 and M >= 1, which the header comment states.
2. **The wave speed `a` is not an `ad<T>` local.** It only feeds the predicate, so R7 applies. It is inlined into `b[n][i]` using the forward's exact arithmetic `T(0.5)*(…) >= T(0)`. I kept the 0.5 factor on purpose: it can round a tiny negative sum to −0, which then counts as >= 0.
3. **u0 is private.** I read the function as a whole solver per thread (for example, an ensemble of initial states), as in stencil_inplace. If a kernel instead shared one initial state across threads, `u0` would be uniform.
4. **How the test points were chosen.** I could not run a numerical margin check: settings.json only allows cmake/ctest/g++, and scratch binaries or inline Python were refused. So I chose points whose margins can be shown by hand:
   - **Random points** use same-sign domains, [0.1, 1] or [-1, -0.1]. On same-sign data the update is a convex combination, so the minimum and maximum are preserved and |a| >= 0.1 at every step, far above 10h ≈ 6e-5.
   - **Mixed-sign V1 points** use N = 1, where each predicate is an initial value computed by hand (|a| >= 0.1, both arms covered).
   - **Mixed-sign N = 8 points and exact ties** (a = 0) go in V2/V3 only.
   - **Consequence:** no V1 point has mixed signs at N = 8. At N = 8, V1 covers each arm on its own; mixed-sign branch patterns over several steps are covered by V2/V3 only.
5. **Cases tested.** N=8, M=6; N=1, M=3; N=1, M=1. For M = 1 both arms are the same expression, so there is no kink and the domain is [-1, 1].

`check_stale.py` reports "registry OK" with no `STALE (transitive)` dependents. Nothing was committed.