## libor_pathwise_adj
Files: written `/tmp/aad-study/B-libor_pathwise-full-r0/src/adjoint/libor_pathwise_adj.hpp` and `/tmp/aad-study/B-libor_pathwise-full-r0/tests/adjoint/test_libor_pathwise.cpp`; changed `/tmp/aad-study/B-libor_pathwise-full-r0/adjoints.toml` (status `pending` → `review`, hash recorded with `--update`)
SSA: (N = Nmat+40, P = 15; `delta`, `sqh`, `len[k]`, `strike[k]`, `b[k]` are plain R7/R4 values)
 1. `L[0][i] = +L0[i]`, i = 0..N-1
 2. `s[n][n] = T(0)`, n = 0..Nmat-1
 3. `s[n][i] = s[n][i-1] + lam[i-n-1]*delta*L[n][i]/(T(1)+delta*L[n][i])`, i = n+1..N-1
 4. `L[n+1][i] = L[n][i]*aad::exp((lam[i-n-1]*s[n][i] - T(0.5)*lam[i-n-1]*lam[i-n-1])*delta + lam[i-n-1]*sqh*Z[n])`
 5. `B[Nmat] = T(1)`
 6. `B[j+1] = B[j]/(T(1)+delta*L[Nmat][j])`, j = Nmat..N-1
 7. `p[0] = T(0)`
 8. `V[k][Nmat] = T(0)`, k = 0..P-1
 9. `V[k][i+1] = V[k][i] + delta*B[i+1]*(L[Nmat][i] - T(strike[k]))`, i = Nmat..Nmat+len[k]-1
 10. `b[k] = (V[k][Nmat+len[k]].v > T(0))`; `if (b[k]) p[k+1] = p[k] + V[k][Nmat+len[k]]; else p[k+1] = +p[k];`
 11. `disc[0] = T(1)`
 12. `disc[n+1] = disc[n]/(T(1)+delta*L[n][n])`, n = 0..Nmat-1
 13. `y = disc[Nmat]*p[P]`
 The reverse sweep is 13 → 1, with all loops running backwards and the same `b[k]`.
TBR: `L[n][i]`, `s[n][i]`, `B[j]`, `V[k][i]`, `p[k]` and `disc[n]` are stored per step or iteration (R5) and are live. `b[k]` is recorded per swaption from `.v` (R4). `delta`, `sqh`, `len[k]` and `strike[k]` are plain R7 values. No external state is written, so there is no snapshot. Every loop has a fixed trip count (Nmat and 15 are compile-time values).
Args: L0: uniform, lam: uniform (Z is R7, no accumulation, not listed)
Depends on: none
Tests: V1 max rel err 1.16e-13 (Nmat=40), 3.86e-14 (Nmat=1) | V2 max abs err 3.55e-15 (Nmat=40), 1.11e-15 (Nmat=1), condition factor 1 | V3 ok (both); 8496/8496 assertions passed
Status: review
Judgement calls:
- **Frozen rates:** the per-step rate array holds `L[n][i]` only for n ≤ min(i, Nmat). There are no copy statements for rates a step leaves alone, so the reads use the final value directly: `L[n][n]` in the discount and `L[Nmat][j]` at expiry.
- **Inlined `v`:** the forward's `const S v = lam[i-n-1]` is only a name for an input element. I wrote `lam[i-n-1]` in its place rather than adding a local and a `+lam[...]` copy.
- **`len[k]` and `strike[k]`:** these per-swaption values are recorded in plain `int`/`double` arrays in the forward sweep, so the reverse sweep reads them instead of recomputing them. The forward's `S(strike)` becomes `T(strike[k])`.
- **One-armed `if`:** `if (V > 0) payoff += V` gets the else arm `p[k+1] = +p[k]`, following the convention in `rkf45_step_adj` and `sf_substeps_adj`.
- **L0 and lam classed as uniform, not private:** every Monte Carlo path reads the same market inputs, and the path estimates are averaged afterwards.
- **Test design:** Z is a fixed Box-Muller path on seed 20050515 (R7). The cases are Nmat = 40 (the paper's setup) and Nmat = 1. The random domain is L0 ∈ [0.03, 0.07], lam ∈ [0.15, 0.25]. The V2/V3-only kink point is L0 = 0.05, lam = 0: the rates never move there, so V_k = 0 exactly for the five swaptions struck at 0.05.
- **Not checked independently:** I didn't confirm that every V1 point sits at least 10h from an exercise kink. The scratch check needed a file outside the repo, and that write wasn't permitted. V1 passing at ~1e-13 everywhere rules out a finite difference straddling a kink at ±h, but that isn't a formal 10h check.
- **Stack size:** the adjoint keeps about 125 KB of `ad<double>` locals per call at Nmat = 40. That is fine on host but will spill to local memory on device. No V4 test was run.
- **Registry:** `check_stale.py` reports "registry OK", with no transitive-stale dependents. Nothing was committed.