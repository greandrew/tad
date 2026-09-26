## burgers_steps_adj
Files: written `/tmp/aad-study/B-burgers_steps-full-r0/src/adjoint/burgers_steps_adj.hpp` and `/tmp/aad-study/B-burgers_steps-full-r0/tests/adjoint/test_burgers_steps.cpp`; changed `/tmp/aad-study/B-burgers_steps-full-r0/adjoints.toml` (burgers_steps entry: `status = "review"`, hash recorded as `cd5f936f6721…` by `--update`)
SSA: (n = 0..N-1, i = 0..M-1; ip = `(i + 1) % M`, im = `(i + M - 1) % M` written inline)
1. `u[0][i] = +u0[i]`
2. `b[n][i] = (T(0.5) * (u[n][i].v + u[n][ip].v) >= T(0))`
3. `if (b[n][i]) F[n][i] = T(0.5) * u[n][i] * u[n][i]; else F[n][i] = T(0.5) * u[n][ip] * u[n][ip]`
4. `u[n + 1][i] = u[n][i] - T(burgers_lambda) * (F[n][i] - F[n][im])`
5. `Js[0] = T(0)`
6. `Js[i + 1] = Js[i] + u[N][i] * u[N][i]`
7. `J = +Js[M]`

The reverse sweep is 7→1: loops run backwards, the n-loop's two inner i-loops come in reverse order, and the branch uses the same `b[n][i]`. No hand-written adjoint statements and no `ad<T>` copies.
TBR: the in-place update of the local `u[i]` is SSA-renamed into `u[n][i]`, stored per step (R5). `b[n][i]` is recorded per step from `.v` (R4, R5). `F[n][i]` and `Js[i]` are stored per step or iteration (R5). No external state is written, so there is no snapshot. `burgers_lambda` is an R7 constexpr constant.
Args: u0: private (J is the scalar return output, not listed)
Depends on: none (`depends_on = []`, `shared = []`)
Tests: V1 max rel err 7.35e-11 (N4 M6, 10 points) / 5.53e-11 (N3 M5, 10 points) | V2 max abs err 4.44e-16 / 2.22e-16 | V3 ok / ok (3/3 test cases, 470/470 assertions)
`check_stale.py` says "registry OK". There are no STALE (transitive) dependents. Only the other five tierB entries are listed, as PENDING.
Status: review
Judgement calls:
1. **Wave speed `a`.** The forward's `const S a` is used only in the predicate, so I did not keep it as a local. It is folded into the recorded bool as a plain-T `.v` expression, `b[n][i] = (T(0.5) * (u[n][i].v + u[n][ip].v) >= T(0))`. This is the same arithmetic as the forward, so the branch decision is bitwise identical on double.
2. **Neighbour indices.** I wrote `ip` and `im` inline as `(i + 1) % M` and `(i + M - 1) % M` in both sweeps. The alternative was `const int` locals, which would have added non-mirrored declarations to the reverse loops.
3. **`burgers_lambda`.** It is a function-local constexpr in the forward, so the adjoint can't reach it. I copied it as the first forward-sweep line, `constexpr double burgers_lambda = 0.5;`, following the precedent of `constexpr int L` in `gmm_loglik_adj`. This keeps statement 4 textually identical to the forward.
4. **Test domains.** The random domains are one sign only: [0.1, 1] for case A, [-1, -0.1] for case B. For same-sign data the update is a convex combination, so the state stays in the domain and |a| ≥ 0.1. The random points therefore never come near the kink, and each case covers one arm. The other arm is covered by hand-chosen points of the opposite sign.
5. **Mixed-sign point margins.** Running Python needed approval I don't have, so I traced the two mixed V1 points (shock plus transonic rarefaction) by hand instead of by script. Min |a| is 0.0765 for A `[0.8×3, -0.4×3]` over 4 steps and 0.1022 for B `[0.8×2, -0.4×3]` over 3 steps. Both are far above 10h ≈ 6.1e-5.
6. **Kink points.** The ±0.5 block points (a = 0 exactly at both sign changes at step 0) and the zero state are in V2/V3 only.