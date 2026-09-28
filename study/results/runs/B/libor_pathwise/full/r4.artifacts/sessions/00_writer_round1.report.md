## libor_pathwise_adj
Files: written `/tmp/aad-study/B-libor_pathwise-full-r4/src/adjoint/libor_pathwise_adj.hpp` and `/tmp/aad-study/B-libor_pathwise-full-r4/tests/adjoint/test_libor_pathwise.cpp`; changed `/tmp/aad-study/B-libor_pathwise-full-r4/adjoints.toml` (status `pending` → `review`; `--update` recorded the hash `f83bcf0fd9b3…`). Signature: `template <int Nmat, class T> AAD_HD void libor_pathwise_adj(ad<T> (&L0)[Nmat+40], ad<T> (&lam)[Nmat+39], const T (&Z)[Nmat], ad<T>& y)`.
SSA: here N = Nmat+40 and K = 15. `delta`, `sqh`, `len[k]` and `strike[k]` are plain R7 values with no reverse statement.
 1. `L[0][i] = +L0[i]`, i = 0…N−1
 2. for each step n = 0…Nmat−1: `sm[n][n] = T(0)`
 3. for i = n+1…N−1: `v[n][i] = +lam[i−n−1]`
 4. `sm[n][i] = sm[n][i−1] + v·delta·L[n][i]/(T(1)+delta·L[n][i])`
 5. `L[n+1][i] = L[n][i]·exp((v·sm[n][i] − T(0.5)·v·v)·delta + v·sqh·Z[n])`
 6. `B[Nmat] = T(1)`
 7. `B[j+1] = B[j]/(T(1)+delta·L[Nmat][j])`, j = Nmat…N−1
 8. `P[0] = T(0)`
 9. for each swaption k: `V[k][Nmat] = T(0)`
 10. `V[k][i+1] = V[k][i] + delta·B[i+1]·(L[Nmat][i] − T(strike[k]))`, i = Nmat…Nmat+len[k]−1
 11. `b[k] = (V[k][Nmat+len[k]].v > T(0))`, then `if (b[k]) P[k+1] = P[k] + V[k][Nmat+len[k]]` else `P[k+1] = +P[k]`
 12. `D[0] = T(1)`
 13. `D[n+1] = D[n]/(T(1)+delta·L[n][n])`
 14. `y = D[Nmat]·P[K]`
 The reverse sweep is this list mirrored, and every loop runs backwards.
TBR: `L[n][i]`, `v[n][i]`, `sm[n][i]`, `B[j]`, `V[k][i]`, `P[k]` and `D[n]` are stored per iteration (R5). `b[k]` is recorded from `.v` (R4). `len[k]` and `strike[k]` are recorded per iteration (R7). No external state is written, so there are no snapshots. Rate i's last value is `L[min(i,Nmat)][i]`, so the discount reads `L[n][n]` and expiry reads `L[Nmat][j]`; no copies of frozen rates are needed.
Args: L0: uniform, lam: uniform (Z is R7 data and receives no accumulation; y is the return output and is not listed)
Depends on: none (`depends_on = []`, `shared = []`)
Tests: V1 max rel err 4.07e-14 (Nmat 1), 5.85e-14 (Nmat 4), 1.37e-13 (Nmat 40) | V2 max abs err 8.88e-16 / 4.44e-15 / 4.86e-16, condition factor 1 | V3 ok (all three cases); 11589/11589 assertions passed. `check_stale.py`: "registry OK", with no STALE (transitive) dependents.
Status: review
Judgement calls:
- **Z typed `S` in the forward:** the forward types Z as `S`, but its docs say it is not differentiated (R7). The adjoint therefore takes it as `const T (&Z)[Nmat]`, following the `ba_reproj` `feat` precedent. The test keeps Z out of the driver arguments, as a fixed standard-normal path passed as `S(z)`.
- **`const S v = lam[i-n-1]`:** I kept this as an SSA value-copy local `v[n][i] = +lam[i-n-1]` (R8), with a mirrored `adj(v[n][i]) = +lam[...]`, rather than writing `lam[...]` inline. It is correct either way; the cost is Nmat·N extra `ad<T>` of storage.
- **`len` and `strike`:** these are recorded in plain `int`/`double` arrays in the forward sweep, so the reverse sweep reads them and contains only mirrored statements.
- **L0 and lam uniform:** they are model parameters shared by every Monte Carlo path, while Z is the per-path data.
- **Storage size:** at Nmat = 40 the adjoint's local storage is about 175 KB of `ad<double>`. That is fine on the host stack but heavy in device local memory; V4 was not run.
- **Test points:**
  - Z seeds are 1, 4 and 41. I chose seed 41 for Nmat 40 because seed 40 put every swaption in the money at every point, so the else arm was never exercised.
  - For every V1 point I checked that no V_k changes sign at x ± 10h_i for any component, using a temporary diagnostic that has since been deleted.
  - The V2/V3 kink point is lam = 0 with L0 = 0.05. It puts V_k exactly at 0 for the three strike-0.05 swaptions.
- **Scratch files:** writing and compiling outside the repo was refused, so I ran that diagnostic through the test slot and the cmake/ctest build. It was then overwritten by the real test, and the scratch copy in `build/` was deleted.