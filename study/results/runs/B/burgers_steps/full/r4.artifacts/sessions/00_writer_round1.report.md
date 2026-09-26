## burgers_steps_adj

The adjoint is written and passes V1, V2 and V3. It is registered at `status = "review"` with the hash recorded, and it still needs the reviewer. `check_stale.py` reports `registry OK` with no stale (transitive) dependents. Nothing under `include/`, `DESIGN.md`, `.claude/` or `verify.hpp` was touched, and nothing was committed.

Files: written `/tmp/aad-study/B-burgers_steps-full-r4/src/adjoint/burgers_steps_adj.hpp` and `/tmp/aad-study/B-burgers_steps-full-r4/tests/adjoint/test_burgers_steps.cpp`; changed `/tmp/aad-study/B-burgers_steps-full-r4/adjoints.toml` (status `pending` → `review`, `forward_sha256` set to `cd5f936f…` by `--update`).

SSA (signature `template <int N, int M, class T> burgers_steps_adj(ad<T> (&u0)[M], ad<T>& out)`; ip, im are control integers):
1. `U[0][i] = +u0[i]` for i = 0..M-1
2. `b[n][i] = (T(0.5) * (U[n][i].v + U[n][ip].v) >= T(0))` (recorded per iteration, R4/R5)
3. `if (b[n][i]) F[n][i] = T(0.5) * U[n][i] * U[n][i]; else F[n][i] = T(0.5) * U[n][ip] * U[n][ip]`
4. `U[n+1][i] = U[n][i] - T(burgers_lambda) * (F[n][i] - F[n][im])`
5. `J[0] = U[N][0] * U[N][0]`
6. `J[i] = J[i-1] + U[N][i] * U[N][i]` for i = 1..M-1
7. `out = +J[M-1]`

The reverse sweep is statements 7 → 1 mirrored with `adj()`, both inner loops reversed, and the same `b[n][i]` reused.

TBR: `burgers_lambda constexpr scalar (R7); U[n][i] stored per step (R5); F[n][i] stored per step (R5); b[n][i] recorded per iteration from .v (R4, R5); J[i] stored per iteration (R5)`. All fluxes of a step are computed from U[n] before the update, so the in-place source update is a Jacobi-style step. No external state is written, so no R6 snapshot is needed.

Args: `u0: private` (one thread evaluates the whole grid). `shared = []`.

Depends on: none.

Tests: V1 max rel err 1.16e-10 (N=16 M=8 u>0), 9.31e-11 (u<0), 7.61e-11 (N=2 M=4 mixed), 4.06e-11 (N=1 M=3), 2.29e-12 (N=3 M=1) | V2 max abs err 8.66e-15, 3.55e-15, 3.05e-16, 1.11e-16, 1.73e-18 | V3 ok (all five cases); 3/3 test cases, 1053/1053 assertions passed.

Status: review

Judgement calls:
1. **Wave speed `a`.** It is only used in the predicate, so under R7 it is folded into the recorded bool on `.v` as `T(0.5) * (U[n][i].v + U[n][ip].v) >= T(0)`. This keeps the forward's arithmetic, so the decision is identical. It is not kept as an `ad<T>` local with a dead adjoint.
2. **Peeled `J` sum.** `J = S(0)` is a constant, so the first iteration is peeled (`J[0] = U[N][0]*U[N][0]`, bitwise equal to `0 + u²`), following the `llsq_term` precedent. This means no `ad<T>` holds a constant, and it requires M ≥ 1.
3. **Test domains.** I could not run scratch programs or scripts outside ctest without approval, so the V1 margins of at least 10h are proven by hand rather than computed.
   - The long runs (N=16, M=8) use one-signed domains [0.1,1] and [-1,-0.1]. With all speeds of one sign the scheme is monotone (λ|u| ≤ 0.5), so |a| stays ≥ 0.1.
   - Mixed-sign random points in [-1,1] were deliberately not used for long runs: a hand iteration showed Murman–Roe transonic expansions converge to a = 0, which would put V1 points on the kink.
   - Mixed arms are covered by the short cases (N=2 M=4, N=1 M=3) with per-argument domains bounded by hand (minimum margin 0.04), plus hand points at a = ±1e-3 (about 160h).
   - V2/V3 also use points exactly on a = 0: alternating ±0.5, a steady shock, and the zero state.