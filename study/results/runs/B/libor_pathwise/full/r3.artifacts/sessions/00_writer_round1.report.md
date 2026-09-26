## libor_pathwise_adj
Files: written `/tmp/aad-study/B-libor_pathwise-full-r3/src/adjoint/libor_pathwise_adj.hpp` and `/tmp/aad-study/B-libor_pathwise-full-r3/tests/adjoint/test_libor_pathwise.cpp`; changed `/tmp/aad-study/B-libor_pathwise-full-r3/adjoints.toml` (entry set to `review`, hash recorded with `--update`)
SSA: (R7 plain values, not mirrored: `delta = T(0.25)`, `sqh = sqrt(delta)`, `len[k]`, `strike[k]`, `b[k]`)
1. `L[0][i] = +L0[i]`, i = 0..N-1
2. `sum[n][n] = T(0)`, n = 0..Nmat-1
3. `v[n][i] = +lam[i-n-1]`, i = n+1..N-1
4. `sum[n][i] = sum[n][i-1] + v[n][i]*delta*L[n][i]/(T(1)+delta*L[n][i])`
5. `L[n+1][i] = L[n][i]*exp((v[n][i]*sum[n][i] - T(0.5)*v[n][i]*v[n][i])*delta + v[n][i]*sqh*Z[n])`
6. `B[Nmat] = T(1)`
7. `B[j+1] = B[j]/(T(1)+delta*L[Nmat][j])`, j = Nmat..N-1
8. `payoff[0] = T(0)`
9. `V[k][Nmat] = T(0)`, k = 0..14
10. `V[k][i+1] = V[k][i] + delta*B[i+1]*(L[Nmat][i] - T(strike[k]))`, i = Nmat..Nmat+len[k]-1
11. `b[k] = (V[k][Nmat+len[k]].v > T(0))`
12. `if (b[k]) payoff[k+1] = payoff[k] + V[k][Nmat+len[k]]; else payoff[k+1] = +payoff[k]`
13. `disc[0] = T(1)`
14. `disc[n+1] = disc[n]/(T(1)+delta*L[n][n])`
15. `out = disc[Nmat]*payoff[15]`

Frozen rates are read at their last version: `L[n][n]` in the discount loop, `L[Nmat][i]` at expiry.
TBR: every loop-carried local is stored per iteration (R5): `L[n][i]`, `v[n][i]`, `sum[n][i]`, `B[j]`, `payoff[k]`, `V[k][i]`, `disc[n]`. `len[k]` and `strike[k]` are stored as plain values (R7). `b[k]` is recorded once per iteration from `.v` (R4). `delta` and `sqh` are plain `T` and stay live. The function writes no external state, so nothing needs a snapshot (R6 n/a).
Args: L0: uniform, lam: uniform (both are the curve and vol parameters every Monte Carlo path reads; Z is R7 data and receives nothing). `shared = []`
Depends on: none
Tests (cases Nmat = 1, 4, 40; 8 random points plus hand points each): V1 max rel err 7.0e-11 / 2.0e-10 / 7.7e-10 | V2 max abs err 2.2e-16 / 6.2e-15 / 1.8e-15 | V3 ok / ok / ok. All 17 `adjoint_` tests pass, and `check_stale.py` reports "registry OK" with no STALE (transitive) entries.
Status: review
Judgement calls:
1. **Constant starting values.** `sum`, `B`, `V`, `payoff` and `disc` start from `T(0)`/`T(1)` inside `ad<T>` arrays, and those statements are mirrored (`adj(x[0]) = T(0)`). This follows the verified gmm_beta/gmm_loglik adjoints. llsq_term went the other way: a reviewer rejected a constant held in an `ad<T>` under R7, and it was fixed by peeling the first iteration. I did not peel here because the else arm of the payoff branch still needs a zero start value, so peeling would not remove every constant. The reviewer may rule differently.
2. **The `v` local.** The forward's `const S v = lam[...]` is kept as a stored copy `v[n][i] = +lam[...]` (R8). I did not substitute `lam` directly into the expressions. This costs Nmat×N extra `ad<T>` of storage.
3. **The `if` with no else.** In SSA form its else arm is the value copy `payoff[k+1] = +payoff[k]`, mirrored in the reverse sweep.
4. **Test points outside the random domain.** The kink points use lam = 0, outside the random lam domain [0.05, 0.3]. With lam = 0 every exp argument is exactly 0, so the rates stay at L0:
   - At L0 = 0.05 flat, the five strike-0.05 swaptions give V_k exactly 0. This is a V2/V3 point, and the else arm is taken.
   - At L0 = 0.05 ± 5e-4 flat, both arms are exercised in V1, well over 10h from the kink.
   - The paper's case (L0 = 0.05, lam = 0.2 flat) is also a V2/V3 point.
   
   I could not run a diagnostic to confirm both arms are hit at the random points (a scratch program outside the repo was not permitted). The hand points cover both arms regardless.