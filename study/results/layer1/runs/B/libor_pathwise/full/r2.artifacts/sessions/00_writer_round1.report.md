## libor_pathwise_adj
The adjoint and its test are written, and V1, V2 and V3 pass for all three test configurations. The registry entry is now at `review`. Nothing was committed.

Files: written `/tmp/aad-study/B-libor_pathwise-full-r2/src/adjoint/libor_pathwise_adj.hpp` and `/tmp/aad-study/B-libor_pathwise-full-r2/tests/adjoint/test_libor_pathwise.cpp`; changed `/tmp/aad-study/B-libor_pathwise-full-r2/adjoints.toml` (status `pending` → `review`, hash recorded with `--update`).

SSA:
Plain R7 values, not mirrored: `delta = T(0.25)`, `sqh = aad::sqrt(delta)`, and `len[k]`, `strike[k]` stored per swaption. `Lh[n][i]` is L[i] after n steps, so the rate frozen at its maturity is `Lh[n][n]`.
1. `Lh[0][i] = +L0[i]`
2. `sum[n][n] = T(0)`
3. `v[n][i] = +lam[i - n - 1]`
4. `sum[n][i] = sum[n][i - 1] + v[n][i] * delta * Lh[n][i] / (T(1) + delta * Lh[n][i])`
5. `Lh[n + 1][i] = Lh[n][i] * aad::exp((v[n][i] * sum[n][i] - T(0.5) * v[n][i] * v[n][i]) * delta + v[n][i] * sqh * Z[n])`
6. `B[Nmat] = T(1)`
7. `B[j + 1] = B[j] / (T(1) + delta * Lh[Nmat][j])`
8. `p[0] = T(0)`
9. `Vs[k][Nmat] = T(0)`
10. `Vs[k][i + 1] = Vs[k][i] + delta * B[i + 1] * (Lh[Nmat][i] - T(strike[k]))`
11. `b[k] = (Vs[k][Nmat + len[k]].v > T(0))`, then `if (b[k]) { p[k + 1] = p[k] + Vs[k][Nmat + len[k]]; } else { p[k + 1] = +p[k]; }`
12. `d[0] = T(1)`
13. `d[n + 1] = d[n] / (T(1) + delta * Lh[n][n])`
14. `y = d[Nmat] * p[libor_nopt]`

The reverse sweep is this list mirrored: loops run backwards and the recorded `b[k]` is reused.

TBR: every local is single-assignment and stored per iteration (R5): `Lh`, `sum`, `v`, `B`, `p`, `Vs`, `d`, plus the plain `len`/`strike` and the recorded `b[k]`. The forward's `L[]` is a local copy, so no external state is written and nothing needs a snapshot (R6 does not apply). Everything a partial needs is still live at its reverse position.

Args: L0: uniform, lam: uniform (every path reads the same calibration inputs). Z is R7 data and is not accumulated. Registry `shared = []`.

Depends on: none

Tests: V1 max rel err 8.13e-11 (Nmat40) / 2.82e-10 (Nmat4) / 6.26e-11 (Nmat1) | V2 max abs err 4.44e-16 / 3.55e-15 / 1.55e-15 | V3 ok / ok / ok. 3 test cases, 11589 assertions passed. `check_stale.py`: registry OK, no STALE (transitive) dependents; only the five other Tier B functions are listed as PENDING.

Status: review

Judgement calls:
1. **Accumulators start as constant `ad<T>`.** `sum[n][n] = T(0)`, `B[Nmat] = T(1)`, `p[0] = T(0)`, `Vs[k][Nmat] = T(0)` and `d[0] = T(1)` are `ad<T>` locals, each mirrored as `adj(...) = T(c)`. This follows gmm_beta, gmm_loglik and gmm_log_wishart. llsq_term instead peeled its first iteration after an R7 finding, so a reviewer may object. Peeling would not fully solve it here, because the not-exercised arm can leave `p[k + 1]` holding a constant anyway.
2. **Else arm added for the SSA phi.** The source `if (V > 0)` has no else. I added `else { p[k + 1] = +p[k]; }` so `p[k + 1]` is assigned on every path (R1, R8), as sf_substeps does.
3. **Per-iteration storage of `len`/`strike`.** They are stored as plain `int`/`double` arrays in the forward sweep, so the reverse sweep holds only mirrored statements.
4. **Test domain moved.** With L0 in [0.02, 0.08], Nmat=1 random point 6 put V_1 at −8.7e-9, 0.08 of one V1 step from its kink. V1 failed there by about 0.1 on L0[1..4] while V2 passed. I confirmed the cause with a temporary margin check in the test file, which I then removed, and narrowed L0 to [0.03, 0.07]. Every V1 point now sits at least 666 steps from every kink; tolerances are unchanged.
5. **Test coverage choices.** Three configurations (Nmat = 40 from the paper, 4, 1) with Z fixed inside the test lambdas. Hand points: paper flat (0.05, 0.2); zero-vol 0.0501 (all exercised) and 0.0499 (only the 4.5 % strikes exercised), at least 926 steps from any kink; and zero-vol flat 0.05, where the five 5 % swaptions sit exactly on V = 0 (V2/V3 only).
6. **Device stack size.** At Nmat=40 the stored per-step arrays are about 175 KB of stack per call. That is fine on host, but a future device kernel would need a larger per-thread stack limit.