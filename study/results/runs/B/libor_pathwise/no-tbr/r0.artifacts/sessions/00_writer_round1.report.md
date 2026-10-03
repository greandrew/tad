## libor_pathwise_adj
Files:
- written: `/tmp/aad-study/B-libor_pathwise-no-tbr-r0/src/adjoint/libor_pathwise_adj.hpp`
- written: `/tmp/aad-study/B-libor_pathwise-no-tbr-r0/tests/adjoint/test_libor_pathwise.cpp`
- changed: `/tmp/aad-study/B-libor_pathwise-no-tbr-r0/adjoints.toml` (status `pending` → `review`; hash recorded with `--update`)

Signature: `template <int Nmat, class T> AAD_HD void libor_pathwise_adj(ad<T> (&L0)[Nmat + 40], ad<T> (&lam)[Nmat + 39], const T (&Z)[Nmat], ad<T>& out)`

SSA (with N = Nmat+40; `L[n][i]` is rate i after n steps):
- C (R7) `delta = T(0.25)`; `sqh = aad::sqrt(delta)` (plain `T`)
1. `L[0][i] = +L0[i]`, for i = 0..N-1
2. For each step n = 0..Nmat-1:
   - a. `s[n][n+1] = T(0)`
   - b. `s[n][i+1] = s[n][i] + lam[i-n-1]*delta*L[n][i] / (T(1) + delta*L[n][i])`, for i = n+1..N-1
   - c. `L[n+1][i] = L[n][i] * aad::exp((lam[i-n-1]*s[n][i+1] - T(0.5)*lam[i-n-1]*lam[i-n-1])*delta + lam[i-n-1]*sqh*Z[n])`
3. `B[Nmat] = T(1)`
4. `B[j+1] = B[j] / (T(1) + delta*L[Nmat][j])`, for j = Nmat..N-1
5. `P[0] = T(0)`
6. For each swaption k = 0..14:
   - `len[k]` and `strike[k]` are R7 locals, recorded once per k
   - `V[k][Nmat] = T(0)`
   - `V[k][i+1] = V[k][i] + delta*B[i+1]*(L[Nmat][i] - T(strike[k]))`, for i = Nmat..Nmat+len[k]-1
   - `b[k] = (V[k][Nmat+len[k]].v > T(0))`
   - `if (b[k]) { P[k+1] = P[k] + V[k][Nmat+len[k]]; } else { P[k+1] = +P[k]; }`
7. `D[0] = T(1)`; `D[n+1] = D[n] / (T(1) + delta*L[n][n])`, for n < Nmat
8. `out = D[Nmat] * P[libor_nopt]`

The reverse sweep is this list mirrored. Every loop has a fixed trip count and runs backwards; the reverse uses the same `b[k]`, `len[k]` and `strike[k]`.

Args: L0: uniform, lam: uniform. `Z` is R7 and not listed; the scalar output is not listed.

Depends on: none (`depends_on = []`, `shared = []`, no `profile` because the forward is `AAD_HD`).

Tests: V1 max rel err 3.89e-14 (Nmat1) / 6.55e-14 (Nmat4) / 9.14e-14 (Nmat40) | V2 max abs err 8.88e-16 / 8.88e-15 / 5.33e-15 (condition factor 1 in all three) | V3 ok / ok / ok. 3 test cases, 10596 assertions, all passed. The full build has no warnings under `-Werror`. `check_stale.py` reports `registry OK`, so there are no STALE (transitive) dependents.

Status: review

Judgement calls:
1. **Rate versions:** In SSA, rate i only has versions `L[0..min(i,Nmat)][i]`, because step n updates only rates i > n. So step n reads `L[n][i]`, the payoff reads `L[Nmat][j]`, and the discount reads `L[n][n]`. No copy statements are added for frozen rates. Storage is `L[Nmat+1][N]`; the entries `L[k][i]` with i < k are never assigned or read.
2. **`const S v = lam[i - n - 1]`:** This is a const alias, and I wrote `lam[i - n - 1]` inline instead of a per-(n,i) copy `+lam[...]`. This saves Nmat·N `ad<T>` of storage.
3. **Payoff without an else:** The forward's `if (V > 0) payoff += V` has no else arm. In SSA the else arm becomes `P[k+1] = +P[k]` (R8 value copy), mirrored as `adj(P[k+1]) = +P[k]`.
4. **Plain locals stored per k:** `len[k]` (`int`) and `strike[k]` (`double`, so the code keeps the forward's `S(strike)` → `T(strike[k])`) are R7 locals stored per k. The reverse loop needs them, and recomputing them there would add statements that are not mirrors.
5. **Uniform classification:** `L0` and `lam` are uniform because the function is one Monte Carlo path (one per thread), and the initial curve and volatilities are common to all paths.
6. **Test points:**
   - Z is fixed per case (Box-Muller on a seeded generator).
   - Cases are Nmat = 1, 4 and 40; 40 is the paper's setting, with 159 arguments.
   - V1 kink margins: I checked with a temporary probe (since removed) that the smallest |V_k| over all random and V1 points is 4.1e-5 (Nmat4, random point 7). That is about 20× more than a 10h step can move V_k (< 2e-6).
   - V2/V3 kink point: L0 = 0.05 flat with lam = 0 flat leaves the rates unchanged (exp(0) = 1 exactly), so the five strike-0.05 swaptions sit at V_k = 0 exactly.
   - No aliasing case is needed: there are no index parameters.
7. **Device memory (not run):** At Nmat = 40 the adjoint keeps about 7.9k `ad<double>` (~126 KB per thread) in local storage. This is within CUDA limits but heavy. V4 was not run.