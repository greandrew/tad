## libor_pathwise_adj
Files: written `/tmp/aad-study/B-libor_pathwise-full-r4/src/adjoint/libor_pathwise_adj.hpp` and `/tmp/aad-study/B-libor_pathwise-full-r4/tests/adjoint/test_libor_pathwise.cpp`; changed `/tmp/aad-study/B-libor_pathwise-full-r4/adjoints.toml` (the libor_pathwise entry: `status = "review"`, hash set by `--update`).
SSA:
1. `delta = T(0.25)` (plain T, R7)
2. `sqh = sqrt(delta)` (plain T, R7)
3. `L[0][i] = +L0[i]` for i = 0…N−1
4. `sm[n][n] = T(0)` for n = 0…Nmat−1
5. `v[n][i] = +lam[i−n−1]` for i = n+1…N−1
6. `sm[n][i] = sm[n][i−1] + v[n][i]*delta*L[n][i]/(T(1)+delta*L[n][i])`
7. `L[n+1][i] = L[n][i]*exp((v[n][i]*sm[n][i] − T(0.5)*v[n][i]*v[n][i])*delta + v[n][i]*sqh*Z[n])`
8. `B[Nmat] = T(1)`
9. `B[j+1] = B[j]/(T(1)+delta*L[Nmat][j])` for j = Nmat…N−1
10. `P[0] = T(0)`
11. `len[k]`, `strike[k]` (plain int/double, R7) for k = 0…14
12. `V[k][Nmat] = T(0)`
13. `V[k][i+1] = V[k][i] + delta*B[i+1]*(L[Nmat][i] − T(strike[k]))` for i = Nmat…Nmat+len[k]−1
14. `b[k] = (V[k][Nmat+len[k]].v > T(0))`
15. `if (b[k]) P[k+1] = P[k] + V[k][Nmat+len[k]]; else P[k+1] = +P[k]`
16. `D[0] = T(1)`
17. `D[n+1] = D[n]/(T(1)+delta*L[n][n])` for n = 0…Nmat−1
18. `out = D[Nmat]*P[15]`

A rate stops changing ("frozen") after its last update. Frozen rates are read at their last version: `L[n][n]` for n < Nmat and `L[Nmat][i]` for i ≥ Nmat.
TBR: `delta` and `sqh` are plain T and stay live. The per-step or per-iteration storage (R5) covers `L[n][i]`, `sm[n][i]`, `v[n][i]`, `B[j]`, `P[k]`, `V[k][i]` and `D[n]`. `len[k]` and `strike[k]` are plain values stored per swaption, because the reverse loop needs them for its bounds and expression text. `b[k]` records each branch decision from `.v` (R4). No external state is written, so no snapshot is needed (R6 not triggered).
Args: L0: uniform, lam: uniform. Every Monte Carlo path reads the same initial curve and volatilities. Z is R7 and is not accumulated. `shared = []`.
Depends on: none
Tests: V1 max rel err 3.194e-10 (Nmat1) / 7.215e-10 (Nmat4) / 1.276e-09 (Nmat40) | V2 max abs err 2.220e-15 / 8.882e-16 / 1.554e-15 | V3 ok (all three cases). 3 test cases, 10923 of 10923 assertions pass.
Status: review
Judgement calls:
1. **Constant starting values.** Loop state that starts from a constant is kept as an `ad<T>` set to `T(0)` or `T(1)`, and its mirror is `adj(x) = T(c)`. This applies to `sm[n][n]`, `B[Nmat]`, `P[0]`, `V[k][Nmat]` and `D[0]`, following the verified sf_substeps and gmm_beta adjoints. It differs from the llsq_term precedent, which removed such a value by peeling the first iteration. I didn't peel here because the else arm `P[k+1] = +P[k]` still produces a constant `ad<T>` whenever no swaption has been in the money yet, so peeling can't remove the pattern completely.
2. **`const S v = lam[...]`** is treated as a value copy and stored as the SSA local `v[n][i] = +lam[...]` (R8), rather than substituting `lam[...]` directly.
3. **Unused storage.** The arrays `L`, `sm` and `v` are sized as full `[Nmat(+1)][N]` blocks, and the slots with i ≤ n are never used.
4. **No point exactly on a kink.** Hitting V_k = 0 exactly would require solving for a root along the path, which has no closed form. Both branch arms are covered by random points and by hand points where every swaption is out of the money (L0 = 0.03) or in the money (L0 = 0.07).
5. **Kink distance.** V1 needs every V_k well away from 0 at every test point. I measured this once with a temporary diagnostic TEST_CASE, run through ctest and then deleted, because ad-hoc binaries and scripts need approval. The smallest ratio of |V_k| to how far one FD step moves V_k was 2.5e3 (Nmat1), 7.8e3 (Nmat4) and 2.4e3 (Nmat40), well above the required 10. These numbers are recorded in the test's header comment.

`check_stale.py`: registry OK, no `STALE (transitive)` dependents. Five other Tier B functions are still `pending`: roe_flux, burgers_steps, lorenz_rk4, stencil_inplace and piecewise_mix. Nothing was committed.