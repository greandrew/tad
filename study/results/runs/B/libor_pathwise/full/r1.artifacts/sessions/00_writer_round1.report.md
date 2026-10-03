## libor_pathwise_adj
Files:
- written `/tmp/aad-study/B-libor_pathwise-full-r1/src/adjoint/libor_pathwise_adj.hpp`
- written `/tmp/aad-study/B-libor_pathwise-full-r1/tests/adjoint/test_libor_pathwise.cpp`
- changed `/tmp/aad-study/B-libor_pathwise-full-r1/adjoints.toml` (status `pending` → `review`; `forward_sha256` set by `check_stale.py --update libor_pathwise`)

Signature: `template <int Nmat, class T> AAD_HD void libor_pathwise_adj(ad<T> (&L0)[Nmat+40], ad<T> (&lam)[Nmat+39], const T (&Z)[Nmat], ad<T>& out)`

SSA:
0. `delta = T(libor_delta)`, `sqh = aad::sqrt(delta)` (R7 constants, not mirrored)
1. `L[0][i] = +L0[i]`, i = 0..N-1
2. `sum[n][n+1] = T(0)`, n = 0..Nmat-1
3. `v[n][i] = +lam[i-n-1]`, i = n+1..N-1
4. `sum[n][i+1] = sum[n][i] + v[n][i]*delta*L[n][i] / (T(1) + delta*L[n][i])`
5. `L[n+1][i] = L[n][i] * aad::exp((v[n][i]*sum[n][i+1] - T(0.5)*v[n][i]*v[n][i])*delta + v[n][i]*sqh*Z[n])`
6. `B[Nmat] = T(1)`
7. `B[j+1] = B[j] / (T(1) + delta*L[Nmat][j])`, j = Nmat..N-1
8. `payoff[0] = T(0)`
9. `len[k]`, `strike[k]` recorded as plain values (R7), k = 0..14
10. `V[k][Nmat] = T(0)`
11. `V[k][i+1] = V[k][i] + delta*B[i+1]*(L[Nmat][i] - T(strike[k]))`, i = Nmat..Nmat+len[k]-1
12. `b[k] = (V[k][Nmat+len[k]].v > T(0))` (R4)
13. `if (b[k]) payoff[k+1] = payoff[k] + V[k][Nmat+len[k]]; else payoff[k+1] = +payoff[k];`
14. `disc[0] = T(1)`
15. `disc[n+1] = disc[n] / (T(1) + delta*L[n][n])`
16. `out = disc[Nmat] * payoff[libor_nopt]`

The reverse sweep is statements 16…1 mirrored exactly: loops run backwards with the same bounds, and statement 13 reuses the recorded `b[k]`.

TBR: all locals are SSA and stored per iteration (R5): `L[n][i]`, `sum[n][i]`, `v[n][i]`, `B[j]`, `V[k][i]`, `payoff[k]`, `disc[n]`. `b[k]` is recorded from `.v` (R4); `len[k]` and `strike[k]` are recorded (R7); `delta` and `sqh` are R7 constants. No external state is written, so there are no R6 snapshots. The final value of rate i is `L[min(i,Nmat)][i]`, so frozen rates need no copies. The file's TBR line lists one local per item, with no prose and no constexpr constants.

Args: L0: uniform, lam: uniform. `Z` is not differentiated (R7) and `out` is the scalar return, so neither is listed.

Depends on: none. `shared = []`.

Tests: V1 max rel err 3.47e-14 (Nmat1) / 8.41e-14 (Nmat8) / 1.91e-13 (Nmat40), 11 points each | V2 max abs err 1.11e-15 / 2.22e-15 / 3.09e-15, condition factor 1 | V3 ok on all three cases. ctest `adjoint_libor_pathwise` passed, 11869/11869 assertions. `check_stale.py`: "registry OK", no STALE (transitive) dependents.

Status: review

Judgement calls:
1. **One-armed `if`:** the forward has only `if (V > 0) payoff = payoff + V;`. To assign `payoff[k+1]` once on every path (R1), I added an else arm `payoff[k+1] = +payoff[k]` (R8 identity copy), mirrored as a block.
2. **Volatility copy kept:** the forward's `const S v = lam[i-n-1]` is kept as an SSA statement `v[n][i] = +lam[i-n-1]` with per-iteration storage, not substituted inline.
3. **Recorded non-differentiated values:** `len` and `strike` are stored per k as plain `int[15]` / `double[15]` in the forward sweep and read in the reverse loop, like a recorded bool. They have no reverse statement.
4. **Uniform classification:** L0 and lam are classed uniform because every Monte Carlo path (thread) reads the same initial curve and volatilities.
5. **Stack size:** at Nmat = 40 the per-iteration storage is about 180 KB per call. That is fine on host, but it is heavy local memory per thread for a future V4 device run.
6. **Test points:**
   - Z is fixed data, `libor_z(n) = 0.3·((7n+3) mod 11 − 5)`.
   - Every V1 point stays at least 10h from every V_k = 0 kink: at ±10h_i in every component no b[k] flips. A temporary long-double scan run through ctest checked this; the scan was then removed and its scratch files deleted from `build/`.
   - The random points put 3–15 of the 15 swaptions in the money, so both arms of b[k] run.
   - The V2/V3-only kink points are flat curves (lam = 0.2) with V_0 = 0, found by bisection: 0.048007999245465678 (Nmat1), 0.041329031755836763 (Nmat8), 0.047914958631307805 (Nmat40).

Nothing was committed.