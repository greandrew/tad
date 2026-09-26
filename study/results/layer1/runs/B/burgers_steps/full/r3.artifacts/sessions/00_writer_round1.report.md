## burgers_steps_adj
Files: written `/tmp/aad-study/B-burgers_steps-full-r3/src/adjoint/burgers_steps_adj.hpp` and `/tmp/aad-study/B-burgers_steps-full-r3/tests/adjoint/test_burgers_steps.cpp`; changed `/tmp/aad-study/B-burgers_steps-full-r3/adjoints.toml` (entry `burgers_steps`: `status = "review"`, hash `cd5f936f…` recorded via `--update`)
SSA:
1. `u[0][i] = +u0[i]` (i = 0..M-1)
2. `b[n][i] = (T(0.5) * (u[n][i].v + u[n][ip].v) >= T(0))`, `ip = (i+1)%M` (n = 0..N-1, i = 0..M-1)
3. `if (b[n][i]) F[n][i] = T(0.5)*u[n][i]*u[n][i]; else F[n][i] = T(0.5)*u[n][ip]*u[n][ip];`
4. `u[n+1][i] = u[n][i] - T(burgers_lambda) * (F[n][i] - F[n][im])`, `im = (i+M-1)%M` (in a second inner loop)
5. `Js[0] = T(0)`
6. `Js[i+1] = Js[i] + u[N][i]*u[N][i]` (i = 0..M-1)
7. `J = +Js[M]`

Reverse: 7, then 6 for i = M-1..0, then 5, then for n = N-1..0 {4 for i = M-1..0; 3 for i = M-1..0 with the same `b[n][i]`}, then 1 for i = M-1..0.
TBR: u[n][i] stored per step (R5); F[n][i] stored per step (R5); b[n][i] recorded per step from .v (R4, R5); Js[i] stored per iteration (R5); no external state written, no snapshot
Args: u0: private (J is the scalar return output, not listed)
Depends on: none
Tests: V1 max rel err 2.03e-10 (N3 M6) / 1.96e-10 (N4 M2) / 5.69e-11 (N8 M5) | V2 max abs err 8.88e-16 / 5.55e-17 / 2.22e-16 | V3 ok / ok / ok (585/585 assertions passed)
Status: review
Judgement calls:
- **Wave speed `a`.** It only feeds the predicate, so it is not a separate local. It is inlined into `b[n][i]` as plain-`T` arithmetic on `.v` (R7), with the same operation order as the forward.
- **`burgers_lambda`.** The forward's local `constexpr double burgers_lambda = 0.5;` appears as the first line of the forward sweep. This keeps the statement text `T(burgers_lambda)` identical to the forward. It is a constexpr scalar, as §8 allows.
- **Index locals.** The `int` locals `ip`/`im` are declared again inside the matching reverse loop bodies, because the mirrored statements need them.
- **Loop order.** The forward's two inner loops per step are mirrored as two reversed inner loops, in reverse order.
- **Test points.** Running scratch programs outside the repo was denied, so I could not check predicate margins numerically. I chose points I could bound by argument or by hand instead:
  - Random domain [0.1, 1]: the update keeps the minimum, so a ≥ 0.1 at every step.
  - All-negative points: a ≤ −0.2 at every step.
  - Period-2 data and M = 2: a = mean(u), which stays constant, so ±0.15.
  - One mixed-arm point for N = 3, M = 6: I stepped it through by hand, minimum |a| = 0.054.
  - Exact-kink points are in V2/V3 only.
  
  V1 errors of about 1e-10 are consistent with no finite-difference step crossing a kink.
- **Test wrapper.** The array argument is flattened with a pack/unpack wrapper in the test, following the `test_gmm_loglik.cpp` precedent. The `ad<double>` struct copies are in test code only.

Registry check: `registry OK`, no STALE or STALE (transitive) entries. Pending: roe_flux, lorenz_rk4, stencil_inplace, libor_pathwise, piecewise_mix. Nothing committed.