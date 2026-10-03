## libor_pathwise_adj

`libor_pathwise_adj` is written and passes V1, V2 and V3 at Nmat = 40, 1 and 8. The registry entry is at `review` with the forward hash recorded, and `check_stale.py` reports "registry OK" with no stale dependents. Nothing is committed.

Files: written `/tmp/aad-study/B-libor_pathwise-full-r3/src/adjoint/libor_pathwise_adj.hpp` and `/tmp/aad-study/B-libor_pathwise-full-r3/tests/adjoint/test_libor_pathwise.cpp`; changed `/tmp/aad-study/B-libor_pathwise-full-r3/adjoints.toml` (entry `pending` → `review`, `forward_sha256` set by `--update`).

Signature: `template <int Nmat, class T> AAD_HD void libor_pathwise_adj(aad::ad<T> (&L0)[Nmat + 40], aad::ad<T> (&lam)[Nmat + 39], const T (&Z)[Nmat], aad::ad<T>& out)`

SSA:
0. (R7, no mirror) `delta = T(libor_delta)`, `sqh = aad::sqrt(delta)`
1. `Ls[0][i] = +L0[i]`, i = 0..N-1
2. step n = 0..Nmat-1: `sm[n][n+1] = T(0)`
3. i = n+1..N-1: `sm[n][i+1] = sm[n][i] + lam[i-n-1]*delta*Ls[n][i]/(T(1)+delta*Ls[n][i])`
4. i = n+1..N-1: `Ls[n+1][i] = Ls[n][i]*aad::exp((lam[i-n-1]*sm[n][i+1] - T(0.5)*lam[i-n-1]*lam[i-n-1])*delta + lam[i-n-1]*sqh*Z[n])`
5. `B[Nmat] = T(1)`
6. `B[j+1] = B[j]/(T(1)+delta*Ls[Nmat][j])`, j = Nmat..N-1
7. `P[0] = T(0)`
8. swaption k = 0..14: `len[k]` and `strike[k]` recorded as plain values (R7), then `Vs[k][0] = T(0)`
9. `Vs[k][i-Nmat+1] = Vs[k][i-Nmat] + delta*B[i+1]*(Ls[Nmat][i] - T(strike[k]))`, i = Nmat..Nmat+len[k]-1
10. `b[k] = (Vs[k][len[k]].v > T(0))`; if taken `P[k+1] = P[k] + Vs[k][len[k]]`, else `P[k+1] = +P[k]`
11. `D[0] = T(1)`
12. `D[n+1] = D[n]/(T(1)+delta*Ls[n][n])`, n = 0..Nmat-1 (the discount's frozen `L[n]` is `Ls[n][n]`)
13. `out = D[Nmat]*P[libor_nopt]`

The reverse sweep is this list mirrored: every loop runs backwards and the branch reuses `b[k]`.

TBR: every loop-carried value is stored per iteration: `Ls[n][i]` and `sm[n][i]` per step, `B[j]`, `P[k]`, `Vs[k][m]` and `D[n]` per iteration (R5). `len[k]`, `strike[k]` and the branch flags `b[k]` are recorded in the forward sweep (R7, R4). `delta` and `sqh` are plain `T` constants. No external state is written, so there are no snapshots.

Args: L0: uniform, lam: uniform. (`Z` is R7 and receives no accumulation.)

Depends on: none

Tests: V1 max rel err 1.72e-13 (Nmat=40), 6.17e-14 (Nmat=1), 5.74e-14 (Nmat=8) | V2 max abs err 2.22e-15 / 1.55e-15 / 7.11e-15, condition factor 1 | V3 ok (all three). 3 test cases, 11534 assertions passed. The full build is clean under `-Werror`.

Status: review

Judgement calls:
1. **The alias `v` is inlined.** The forward's `const S v = lam[i - n - 1]` is written as `lam[i - n - 1]` rather than a stored `ad<T> v[n][i] = +lam[...]`. It only renames an input element (like `burgers_steps`' inlined `ip`), and storing it would add Nmat×N `ad<T>` for no semantic effect. A reviewer who wants the literal `+lam` copy could flag this.
2. **`Z` is a plain array.** `Z` is `const S (&)[Nmat]` in the forward but documented as not differentiated (R7), so the adjoint takes `const T (&Z)[Nmat]`, following `gmm_loglik`'s `const T (&x)[D]`.
3. **`L0` and `lam` are classed uniform, not private.** They are the model's initial curve and volatilities, which every Monte Carlo path reads, so their pathwise sensitivities are reduced across threads.
4. **The per-swaption values are stored as arrays.** `len` and `strike` become `int len[15]` / `double strike[15]`, filled in the forward sweep, so the reverse loop does not recompute them.
5. **Test data choice.** My first path of normals left all 15 swaptions out of the money at every Nmat=40 point, so f = 0 and V1/V2 passed without testing anything. I switched to seed 1, which gives 2–15 swaptions in the money at every V1 point, and confirmed it with a temporary diagnostic that I have since removed. At the V1 points min |V_k| ≥ 3.4e-5, while one V1 step moves V_k by less than 1e-6. The V2/V3 kink points use λ = 0, which freezes the curve exactly, with flat L0 = 0.05 and 0.055: five swaptions sit exactly on V_k = 0 while others stay in the money. I dropped a flat 0.045 point because it made f identically 0.
6. **Stack storage.** At Nmat = 40 the adjoint keeps about 7,300 `ad<double>` on the stack (~117 KB per call). That is fine on the host; device stack sizing (V4) was not tested.