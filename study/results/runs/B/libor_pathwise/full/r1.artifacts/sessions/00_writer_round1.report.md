## libor_pathwise_adj
Files: written `/tmp/aad-study/B-libor_pathwise-full-r1/src/adjoint/libor_pathwise_adj.hpp` and `/tmp/aad-study/B-libor_pathwise-full-r1/tests/adjoint/test_libor_pathwise.cpp`; changed `/tmp/aad-study/B-libor_pathwise-full-r1/adjoints.toml` (entry moved `pending` → `review`, hash recorded with `--update`)
SSA: (N = Nmat+40; `L[n][i]` is rate i after n steps, assigned only for n ≤ min(i, Nmat))
1. `delta = T(libor_delta)` (plain T, R7)
2. `sqh = aad::sqrt(delta)` (plain T, R7)
3. `L[0][i] = +L0[i]`, i = 0…N−1
4. `sum[n][n] = T(0)`
5. `v[n][i] = +lam[i−n−1]`
6. `sum[n][i] = sum[n][i−1] + v[n][i]*delta*L[n][i]/(T(1)+delta*L[n][i])`
7. `L[n+1][i] = L[n][i]*aad::exp((v[n][i]*sum[n][i] − T(0.5)*v[n][i]*v[n][i])*delta + v[n][i]*sqh*Z[n])`, i = n+1…N−1
8. `B[Nmat] = T(1)`
9. `B[j+1] = B[j]/(T(1)+delta*L[Nmat][j])`
10. `payoff[0] = T(0)`
11. `len[k]`, `strike[k]` recorded (plain int/double)
12. `V[k][0] = T(0)`
13. `V[k][i−Nmat+1] = V[k][i−Nmat] + delta*B[i+1]*(L[Nmat][i] − T(strike[k]))`
14. `b[k] = (V[k][len[k]].v > T(0))`
15. `if (b[k]) payoff[k+1] = payoff[k] + V[k][len[k]]; else payoff[k+1] = +payoff[k];`
16. `disc[0] = T(1)`
17. `disc[n+1] = disc[n]/(T(1)+delta*L[n][n])`
18. `out = disc[Nmat]*payoff[15]`
TBR: `delta` and `sqh` are plain T and live. `L[n][i]`, `sum[n][i]`, `v[n][i]`, `B[j]`, `payoff[k]`, `V[k][i]` and `disc[n]` are stored per iteration (R5). `len[k]` and `strike[k]` are recorded per iteration (R7). `b[k]` is recorded per iteration from `.v` (R4). No external state is written, so nothing needs a snapshot.
Args: L0: uniform, lam: uniform (Z is R7, not listed; shared = [])
Depends on: none
Tests: V1 max rel err 4.54e-09 (Nmat40) / 1.53e-09 (Nmat4) / 8.06e-10 (Nmat1), 13 points each | V2 max abs err 1.24e-14 / 1.07e-14 / 3.55e-15 | V3 ok (all three cases)
Status: review
Judgement calls:
- **Renaming the rates:** the forward updates `L[i]` in place, and only for i > n in step n. I named each rate by how many updates it has had, `L[n][i]`, instead of adding pass-through copies that the forward doesn't have. So the discount loop reads the frozen rate as `L[n][n]` and the expiry code reads `L[Nmat][j]`.
- **Branch with no else arm:** `if (V > 0) payoff += V` has no else, so SSA needs one. I wrote it as `+payoff[k]`, following the `sf_substeps` precedent.
- **Swaption constants:** `len` and `strike` are plain values inside the forward loop. I record them in arrays `int len[15]` and `double strike[15]` so the reverse sweep only mirrors statements and recomputes nothing.
- **`const S v = lam[...]`:** kept as its own SSA statement, stored per iteration as `v[n][i] = +lam[i−n−1]` (R8), rather than inlined.
- **Zero initialisations:** `T(0)`/`T(1)` starts (`sum`, `B[Nmat]`, `payoff[0]`, `V[k][0]`, `disc[0]`) are mirrored as `adj(x) = T(c)`, following the `gmm_beta` precedent.
- **Args classed uniform:** L0 and lam are the same curve and vol table for every Monte Carlo path, so both are uniform. If a kernel instead gives each thread its own L0, L0 would be private.
- **Kink margins not measured:** I couldn't run a program that measures how far the random points sit from the `V_k = 0` kinks, because writing a scratch file outside the repo was blocked. The test comment argues it instead: random-point |V_k| is about 1e-2, against a 10h threshold of about 1e-6. The hand points on both sides of the kink (lam = 0, L0 = 0.0502 and 0.0498) are at |V| ≥ 2e-4. The exact-kink point (lam = 0, L0 = 0.05, where V_k == 0 exactly for the strike-0.05 swaptions) is in V2/V3 only.
- **Device stack size:** the Nmat=40 instantiation keeps about 9.7k `ad<double>` values (about 155 KB) on the stack. That is fine on host, but V4 (device) was not run.

`python3 tools/check_stale.py` reports "registry OK": no STALE (transitive) dependents. Nothing was committed.