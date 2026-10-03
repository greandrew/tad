The `burgers_steps` adjoint is written and passes V1, V2 and V3 (output below). It is registered at `review`, the registry check reports OK, and nothing is committed.

## burgers_steps_adj
Files: written `/tmp/aad-study/B-burgers_steps-no-rules-r0/src/adjoint/burgers_steps_adj.hpp` and `/tmp/aad-study/B-burgers_steps-no-rules-r0/tests/adjoint/test_burgers_steps.cpp`; changed the `burgers_steps` entry in `/tmp/aad-study/B-burgers_steps-no-rules-r0/adjoints.toml` (status `review`, `forward_sha256` set by `--update`).
Signature: `template <int N, int M, class T> AAD_HD void burgers_steps_adj(aad::ad<T> (&u0)[M], aad::ad<T>& J)`
SSA:
0. `burgers_lambda = 0.5` (constexpr)
1. `U[0][i] = +u0[i]` for i = 0..M-1
- for n = 0..N-1, for i = 0..M-1:
  2. `ip = (i+1) % M` (int)
  3. `a = 0.5·(U[n][i].v + U[n][ip].v)` (plain T, not differentiated)
  4. `b[n][i] = (a >= 0)` (bool)
  5. `F[n][i] = b[n][i] ? 0.5·U[n][i]·U[n][i] : 0.5·U[n][ip]·U[n][ip]`
- for n = 0..N-1, for i = 0..M-1:
  6. `im = (i+M-1) % M` (int)
  7. `U[n+1][i] = U[n][i] − λ·(F[n][i] − F[n][im])`
8. `Js[0] = 0`
9. `Js[i+1] = Js[i] + U[N][i]·U[N][i]` for i = 0..M-1
10. `J = +Js[M]`

The reverse sweep runs the same statements in reverse order with the `b[n][i]` branch mirrored. Statements 2–4 have no reverse statement.

TBR: The partials of statements 5 and 9 need `U[n][·]`, which is stored per step and never overwritten. Statement 7 is linear, so it needs no stored values. `F[n][i]` is stored per step only to keep SSA. `b[n][i]` is recorded from `.v`. `ip` and `im` are recomputed. `Js[i]` is stored per iteration. No external state is written, so nothing needs a snapshot. The comment line is `// TBR: burgers_lambda (stmt 0) constexpr constant; U[n][i] (stmts 1, 7) stored per step; ip (stmt 2) int recomputed; a (stmt 3) plain T not differentiated; b[n][i] (stmt 4) recorded per step from .v; F[n][i] (stmt 5) stored per step; im (stmt 6) int recomputed; Js[i] (stmts 8-9) stored per iteration`
Args: u0: private
Depends on: none (`shared = []`; no `profile`, the forward is `AAD_HD`)
Tests:
- V1 max rel err: 2.93e-12 (N10 M6 positive), 2.01e-12 (N10 M6 negative), 2.89e-11 (N4 M4 mixed), 1.19e-10 (N3 M2), 2.80e-15 (N1 M1)
- V2 max abs err: 1.11e-15, 4.44e-15, 8.88e-16, 1.11e-16, 5.55e-17 (condition factor 1 for all five)
- V3: ok for all five
- 3/3 doctest cases passed; `check_stale.py` reports "registry OK", so there are no STALE (transitive) dependents.
Status: review
Judgement calls:
1. **Wave speed `a`**: it only feeds the branch condition, so I made it a plain `T` computed from `.v` with no reverse statement, rather than an `ad<T>` local that would only ever get a zero seed. Its value matches `f<double>` bit for bit.
2. **`F` stored per step**: I kept `F[N][M]`. A single reused `F[M]` would also be correct, because statement 7 is linear and no partial reads `F`'s value, but per-step storage keeps the SSA rule literal.
3. **`u0` classified private**: I assumed each device thread owns its whole grid, a batch of initial states with one state per thread. If a kernel shares one initial state across threads, it would be uniform instead.
4. **Test points checked by hand, not by script**: the permission system denied the scratch script, so I derived the margins instead:
   - Random points use the domain [0.2, 1] or [-1, -0.2]. With every `a > 0` the update is monotone and conservative, so `|a| >= 0.2` at every step. The negative domain is the mirror image.
   - M=2 keeps `a = (u0+u1)/2` exactly at every step.
   - The mixed point `[0.8, 0.4, -0.3, -0.6]` with N=4 has a smallest `|a|` of 0.029 by step 3; its mirror image has the same margin with the arms swapped.
   - All of these are far above 10h (about 6e-5).
   - Alternating ±0.5 sits exactly on `a = 0` at every step and is used in V2/V3 only.
   - Sizes N1 M1 and N3 M2 cover the index aliasing cases (`ip == im == i` and `ip == im`).