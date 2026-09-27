## libor_pathwise_adj
Files: written `/tmp/aad-study/B-libor_pathwise-full-r2/src/adjoint/libor_pathwise_adj.hpp` and `/tmp/aad-study/B-libor_pathwise-full-r2/tests/adjoint/test_libor_pathwise.cpp`; changed the `libor_pathwise` entry in `/tmp/aad-study/B-libor_pathwise-full-r2/adjoints.toml` (status `pending` → `review`, hash set by `--update`)
SSA: (the constants `delta = T(0.25)` and `sqh = aad::sqrt(delta)` are plain `T`, R7; `L[n][i]` is rate i after n steps)
1. `L[0][i] = +L0[i]`, for i = 0…N-1
2. `sum[n][n] = T(0)`, for each step n = 0…Nmat-1
3. `v[n][i] = +lam[i-n-1]`, for i = n+1…N-1
4. `sum[n][i] = sum[n][i-1] + v[n][i]*delta*L[n][i]/(T(1)+delta*L[n][i])`
5. `L[n+1][i] = L[n][i]*aad::exp((v[n][i]*sum[n][i] - T(0.5)*v[n][i]*v[n][i])*delta + v[n][i]*sqh*Z[n])`
6. `B[Nmat] = T(1)`
7. `B[j+1] = B[j]/(T(1)+delta*L[Nmat][j])`, for j = Nmat…N-1
8. `payoff[0] = T(0)`
9. `V[k][0] = T(0)`, for k = 0…14 (`len` and `strike` depend on k only, R7)
10. `V[k][i-Nmat+1] = V[k][i-Nmat] + delta*B[i+1]*(L[Nmat][i] - T(strike))`
11. `b[k] = (V[k][len].v > T(0))`
12. `if (b[k]) payoff[k+1] = payoff[k] + V[k][len]; else payoff[k+1] = +payoff[k];`
13. `disc[0] = T(1)`
14. `disc[n+1] = disc[n]/(T(1)+delta*L[n][n])`
15. `out = disc[Nmat]*payoff[15]`

`L[n][i]` is only assigned for n ≤ min(i, Nmat). So the rates read after the path are `L[Nmat][i]` for i ≥ Nmat, and `L[n][n]` for the rates frozen at maturity. No copy statements are needed for frozen rates.
TBR: `// TBR: L[n][i] stored per step (R5); v[n][i] stored per iteration (R5); sum[n][i] stored per iteration (R5); B[j] stored per iteration (R5); V[k][m] stored per iteration (R5); b[k] recorded per iteration from .v (R4, R5); payoff[k] stored per iteration (R5); disc[n] stored per iteration (R5)`. No external state is written, so there are no snapshots. All loops are fixed (the trip counts come from `Nmat` or are `constexpr`).
Args: L0: uniform, lam: uniform (Z is R7: it keeps the forward type `const T (&Z)[Nmat]` and receives no accumulation)
Depends on: none
Tests: V1 max rel err 4.86e-11 (Nmat=1, 11 points) / 3.29e-10 (Nmat=40, 11 points) | V2 max abs err 9.99e-16 (Nmat=1) / 1.11e-15 (Nmat=40) | V3 ok (both cases); all 8496 assertions passed. `check_stale.py`: registry OK, no transitive STALE dependents.
Status: review
Judgement calls:
- **Uniform arguments.** I classified `L0` and `lam` as uniform, not private. In a path-per-thread Monte Carlo kernel every path reads the same initial curve and volatilities, which is the same reasoning as the `gmm_loglik` parameters. `shared = []`.
- **`len` and `strike` in the reverse loop.** They are recomputed from k inside the reverse k-loop rather than stored, following how `stencil_inplace` recomputes `const int k = r*n+c;`.
- **Volatility copy.** The forward's `const S v = lam[i-n-1]` is kept as an SSA local `v[n][i] = +lam[...]` with its mirror, rather than inlined, to stay textually faithful.
- **Test setup.** `Z` is a fixed R7 pattern, `libor_z(n) = ((37n mod 17) − 8)/5`. The two cases are Nmat = 1 and Nmat = 40 (the paper's N = 80).
- **Kink points.** They use lam = 0 flat, where every rate stays exactly at L0:
  - L0 = 0.05 exactly on `V_k = 0` for the strike-0.05 swaptions, in V2/V3 only.
  - L0 = 0.05 ± 1e-4, one on each arm with a margin of about 1e-4, far more than 10h.
  - The paper point (L0 = 0.05, lam = 0.2) is in V1 and V2/V3.
- **Arm coverage not measured directly.** Permission to write and compile a scratch program in `/tmp` was refused, so I could not measure min |V_k| or arm counts at the 8 random points. Coverage of both arms therefore rests on the analytic hand-chosen points. The random points' distance from the kink rests on V1 passing at about 1e-10: an FD step straddling a kink would fail with an O(1e-1) error.