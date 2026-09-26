## libor_pathwise_adj
Files: written `/tmp/aad-study/B-libor_pathwise-full-r3/src/adjoint/libor_pathwise_adj.hpp` and `/tmp/aad-study/B-libor_pathwise-full-r3/tests/adjoint/test_libor_pathwise.cpp`; changed `/tmp/aad-study/B-libor_pathwise-full-r3/adjoints.toml` (status `pending` → `review`; `forward_sha256` set by `--update`)
SSA: (N = Nmat+40, all loops fixed, R5)
1. `const T delta = T(libor_delta)` (R7)
2. `const T sqh = aad::sqrt(delta)` (R7)
3. `L[0][i] = +L0[i]`, i = 0…N−1
4. `sum[n][n] = T(0)`, n = 0…Nmat−1
5. `v[n][i] = +lam[i−n−1]`, i = n+1…N−1
6. `sum[n][i] = sum[n][i−1] + v[n][i]*delta*L[n][i]/(T(1)+delta*L[n][i])`
7. `L[n+1][i] = L[n][i]*aad::exp((v[n][i]*sum[n][i] − T(0.5)*v[n][i]*v[n][i])*delta + v[n][i]*sqh*Z[n])`
8. `B[Nmat] = T(1)`
9. `B[j+1] = B[j]/(T(1)+delta*L[Nmat][j])`, j = Nmat…N−1
10. `payoff[0] = T(0)`
11. `len[k]`, `strike[k]` (R7 control constants, k = 0…14)
12. `V[k][Nmat] = T(0)`
13. `V[k][i+1] = V[k][i] + delta*B[i+1]*(L[Nmat][i] − T(strike[k]))`, i = Nmat…Nmat+len[k]−1
14. `b[k] = (V[k][Nmat+len[k]].v > T(0))`
15. `if (b[k]) payoff[k+1] = payoff[k] + V[k][Nmat+len[k]]; else payoff[k+1] = +payoff[k]`
16. `disc[0] = T(1)`
17. `disc[n+1] = disc[n]/(T(1)+delta*L[n][n])`, n = 0…Nmat−1
18. `out = disc[Nmat]*payoff[libor_nopt]`

The reverse sweep is this list mirrored (18 → 1), with the same bounds reversed and the recorded `b[k]`, `len[k]` and `strike[k]`.
TBR: `libor_delta`, `libor_nopt` and `N` are constexpr (R7). `delta` and `sqh` are plain `T` and stay live. `L[n][i]`, `sum[n][i]` and `v[n][i]` are stored per step. `B[j]`, `payoff[k]`, `V[k][i]` and `disc[n]` are stored per iteration. `len[k]` and `strike[k]` are recorded per iteration, and `b[k]` is recorded from `.v` (R4). The forward writes no external state, so no snapshot is needed (R6 not triggered).
Args: L0: uniform, lam: uniform (Z is not differentiated (R7) and keeps its type `const T (&)[Nmat]`; registry `shared = []`)
Depends on: none
Tests: V1 max rel err 1.63e-9 (Nmat=40, 10 points) / 4.93e-10 (Nmat=1, 11 points) | V2 max abs err 4.44e-15 (Nmat=40) / 4.00e-15 (Nmat=1) | V3 ok (both). All 8337 assertions pass. `check_stale.py`: `registry OK`, no stale dependents.
Status: review
Judgement calls:
1. **SSA indexing of the in-place rates.** The version of rate i after n steps is `L[n][i]`. The frozen value the forward reads later is `L[min(i,Nmat)][i]`: the discount loop uses `L[n][n]` and the swaptions use `L[Nmat][i]`. Elements with i ≤ n−1 in `L[n][·]` are never assigned or read.
2. **`const S v = lam[i−n−1]` kept as an SSA statement.** I wrote it as the value copy `v[n][i] = +lam[i−n−1]` (R8) with its own storage, rather than putting `lam[...]` straight into statements 6 and 7.
3. **Missing else arm.** The forward's `if (V > 0) payoff += V` has no else, so R1 needs an else arm on every path. It is written `payoff[k+1] = +payoff[k]`.
4. **`len` and `strike` recorded in arrays.** Their values are set once in the forward sweep. The reverse sweep reads them (inner loop bound, `T(strike[k])`) instead of computing them again.
5. **L0 and lam are classed uniform.** The reason is that every Monte Carlo path/thread reads the same curve and volatilities.
6. **Branch margins were not checked by running a program.** Running a scratch program needed approval I could not get, so I bounded every V1 point's `|V_k|` by hand (bounds are in the test header comment):
   - With `lam = 0`, every rate stays exactly at L0.
   - For Nmat=1 with Z0 = 0.3, and for Nmat=40 with Z_n = 0.8·(−1)^n, the random domains are chosen so that every swaption is exercised.
   - The paper point for Nmat=40 (L0 = 0.05, λ = 0.2) has no hand bound, so it is in V2/V3 only.
   - The exact-kink point (L0 = 0.05, λ = 0, where V_k == 0 for the K = 0.05 swaptions) is in V2/V3 only.
7. **Stack use.** For Nmat=40 the per-call storage is about 175 KB of `ad<double>` (`L`, `sum` and `v` are each about 51 KB). That is fine on host, but a later V4 kernel would need a raised per-thread stack/local memory limit. I have not run V4.