## libor_pathwise_adj
Files: written `/tmp/aad-study/B-libor_pathwise-full-r0/src/adjoint/libor_pathwise_adj.hpp`, `/tmp/aad-study/B-libor_pathwise-full-r0/tests/adjoint/test_libor_pathwise.cpp`; changed `/tmp/aad-study/B-libor_pathwise-full-r0/adjoints.toml` (entry `pending` → `review`, hash set with `--update`)
SSA: (the fixed loops are `n = 0..Nmat-1`, `i = n+1..N-1`, `j = Nmat..N-1`, `k = 0..14`, `i = Nmat..Nmat+len[k]-1`; the plain `T` constants are `delta = T(libor_delta)` and `sqh = aad::sqrt(delta)`)
1. `L[0][i] = +L0[i]`
2. `sm[n][n+1] = T(0)`
3. `v[n][i] = +lam[i-n-1]`
4. `sm[n][i+1] = sm[n][i] + v[n][i]*delta*L[n][i]/(T(1)+delta*L[n][i])`
5. `L[n+1][i] = L[n][i]*aad::exp((v[n][i]*sm[n][i+1] - T(0.5)*v[n][i]*v[n][i])*delta + v[n][i]*sqh*Z[n])`
6. `B[Nmat] = T(1)`
7. `B[j+1] = B[j]/(T(1)+delta*L[Nmat][j])`
8. `P[0] = T(0)`
9. `V[k][Nmat] = T(0)` (with `len[k]`, `strike[k]` recorded as plain values)
10. `V[k][i+1] = V[k][i] + delta*B[i+1]*(L[Nmat][i] - T(strike[k]))`
11. `b[k] = (V[k][Nmat+len[k]].v > T(0))`
12. `if (b[k]) P[k+1] = P[k] + V[k][Nmat+len[k]]; else P[k+1] = +P[k];`
13. `D[0] = T(1)`
14. `D[n+1] = D[n]/(T(1)+delta*L[n][n])`
15. `y = D[Nmat]*P[libor_nopt]`

The reverse sweep is 15, 14 (reversed), 13, the k loop reversed (12, 10 reversed, 9), 8, 7 (reversed), 6, the path loop reversed (5, 4, 3 per i, then 2), and 1 (reversed).
TBR: `L[n][i]` is rate i after n steps and is only defined for `n ≤ min(i, Nmat)`, because step n updates only `i ≥ n+1`. So the payoff reads `L[Nmat][j]` and the discount reads `L[n][n]`, the rate frozen at its maturity. `L`, `sm`, `v`, `B`, `V`, `P`, `D` are stored per iteration (R5). `b[k]` is recorded from `.v` (R4). `len[k]` and `strike[k]` are plain per-k values (R7). `delta` and `sqh` are plain `T`. No external state is written, so there are no snapshots.
Args: L0: uniform, lam: uniform. `Z` is R7, not accumulated, not listed. Registry `shared = []`.
Depends on: none
Tests: V1 max rel err 5.5255e-09 (Nmat40) / 5.96994e-10 (Nmat4) / 1.59758e-10 (Nmat1) | V2 max abs err 1.24345e-14 / 7.10543e-15 / 1.33227e-15 | V3 ok (all three cases). 12582 assertions pass; the full ctest suite passes 32/32; `check_stale.py` reports "registry OK" with no STALE (transitive) dependents.
Status: review
Judgement calls:
- **`if` without `else`:** `if (V > 0) payoff += V` has no else arm, so I wrote the SSA phi as `else { P[k+1] = +P[k]; }`, as `sf_substeps_adj` does.
- **`len` and `strike`:** these depend only on k. I record them in plain `int len[15]` / `double strike[15]` in the forward sweep so the reverse sweep contains only mirrored statements. `stencil_inplace_adj` does something similar differently: it recomputes its plain index `k` in the reverse loop.
- **`v = lam[i-n-1]`:** kept as its own SSA local `v[n][i] = +lam[...]`, a direct copy of the forward's `const S v`, rather than inlined.
- **Constant starting values:** `sm[n][n+1]`, `B[Nmat]`, `V[k][Nmat]`, `P[0]`, `D[0]` are `ad<T>` elements set from `T(..)` and mirrored with `adj(x) = T(..)`, as `burgers_steps_adj` does with `Js[0]`.
- **L0 and lam are uniform:** they are model parameters that every Monte Carlo path (thread) reads.
- **Test design:** the test fixes Z per case from seeded normals and covers Nmat = 40 (the paper's N = 80), 4 and 1. The V2/V3 point `L0 = 0.05, lam = 0` flat puts every K = 0.05 swaption exactly on `V_k = 0`.
- **How I checked the ±10h claim in the test comment:** writing a scratch file outside the repo and running an ad-hoc binary were both refused by the permission system. I did not try to get around that. Instead I added a temporary diagnostic `TEST_CASE` to my own test file, ran it through ctest, and deleted it before registering. It showed no `b[k]` flips when any single argument moves by ±10h at any V1 point, and a smallest |V_k| of 7.7e-6. At Nmat = 40 all random points are in the money for all 15 swaptions, so only the hand points cover the else arm there. The test comment says so.