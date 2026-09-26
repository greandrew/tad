## libor_pathwise_adj
The adjoint is written, all three host tests pass (V1, V2, V3), and the registry entry is at `review`. Nothing is committed and nothing under `include/aad/`, `DESIGN.md`, `.claude/` or `verify.hpp` was touched.

Files:
- written: /tmp/aad-study/B-libor_pathwise-full-r1/src/adjoint/libor_pathwise_adj.hpp
- written: /tmp/aad-study/B-libor_pathwise-full-r1/tests/adjoint/test_libor_pathwise.cpp
- changed: /tmp/aad-study/B-libor_pathwise-full-r1/adjoints.toml (status `pending` → `review`; hash set by `check_stale.py --update libor_pathwise`)

SSA:
- The forward's rate vector `L[i]` is split into rows `L[n][i]`, the value of rate i after n steps. Row n is only assigned for i ≥ n, which is exactly the set later statements read.
- R7 plain locals: `delta = T(libor_delta)`, `sqh = aad::sqrt(delta)`.
1. `L[0][i] = +L0[i]`, for i = 0..N-1
2. `sum[n][n] = T(0)`, for n = 0..Nmat-1
3. `v[n][i] = +lam[i-n-1]`, for i = n+1..N-1
4. `sum[n][i] = sum[n][i-1] + v[n][i]*delta*L[n][i]/(T(1)+delta*L[n][i])`
5. `L[n+1][i] = L[n][i]*aad::exp((v[n][i]*sum[n][i] - T(0.5)*v[n][i]*v[n][i])*delta + v[n][i]*sqh*Z[n])`
6. `B[Nmat] = T(1)`
7. `B[j+1] = B[j]/(T(1)+delta*L[Nmat][j])`, for j = Nmat..N-1
8. `P[0] = T(0)`
9. Per k (R7: `len[k]`, `strike[k]`): `V[k][0] = T(0)`
10. `V[k][i-Nmat+1] = V[k][i-Nmat] + delta*B[i+1]*(L[Nmat][i]-T(strike[k]))`
11. `b[k] = (V[k][len[k]].v > T(0))`; `if (b[k]) P[k+1] = P[k] + V[k][len[k]]; else P[k+1] = +P[k]`
12. `D[0] = T(1)`
13. `D[n+1] = D[n]/(T(1)+delta*L[n][n])`
14. `out = D[Nmat]*P[15]`

The reverse sweep is this list mirrored, with all loops running backwards and the same `b[k]`.

TBR:
- Every local is stored per iteration (R5): `L[n][i]`, `v[n][i]`, `sum[n][i]`, `B[j]`, `V[k][m]`, `P[k]`, `D[n]`.
- `b[k]` is recorded from `.v` (R4); `len[k]` and `strike[k]` are plain R7 values per swaption.
- No external state is written, so there are no snapshots.

Args: L0: uniform, lam: uniform (both are model parameters that every Monte Carlo path reads). Z is R7, not accumulated. `shared = []`.

Depends on: none

Tests:
- V1 max rel err 5.71e-11 (Nmat 3) / 2.21e-10 (Nmat 40), 11 points each.
- V2 max abs err 6.94e-17 (Nmat 3) / 1.39e-16 (Nmat 40).
- V3 ok for both cases.
- `check_stale.py` reports "registry OK" with no stale dependents. Pending: roe_flux, burgers_steps, lorenz_rk4, stencil_inplace, piecewise_mix.

Status: review

Judgement calls:
1. **Storage size.** `const S v = lam[...]` is kept as a separate stored copy `v[n][i] = +lam[...]` (R8), rather than using `lam[...]` directly. Together with `L` and `sum`, that is about 160 KB of per-thread storage at Nmat = 40. That is fine on host, but for a future device kernel it will sit in local memory.
2. **`if` with no else.** The forward's `if (V > 0)` has no else arm; I gave it `else P[k+1] = +P[k]` so every path assigns `P[k+1]` once (R1), following the sf_substeps precedent.
3. **Kink test points.** With `lam = 0` every exp factor is exactly 1, so L stays equal to L0.
   - L0 flat at 0.05 puts the five strike-0.05 swaptions exactly on the kink (V_k = 0); this point is in V2/V3 only.
   - L0 at 0.05 ± 1e-4 puts them about 1e-4 either side, far more than 10h (10h ≈ 1e-6 in V); these points are in V1.
   - The paper's case (L0 = 0.05, lam = 0.2) is also a V1 point.
   - Z is fixed per test case by a constexpr function. The test cases are Nmat = 3 and Nmat = 40 (the paper's setting).
4. **Random points are not guaranteed ≥ 10h from a kink.** They are drawn from L0 in [0.03, 0.07] and lam in [0.1, 0.3], and nothing forces them away from V_k = 0. At these seeds V1 passes, which shows none landed near one.