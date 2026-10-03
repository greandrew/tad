## libor_pathwise_adj
Files: written `/tmp/aad-study/B-libor_pathwise-full-r4/src/adjoint/libor_pathwise_adj.hpp` and `/tmp/aad-study/B-libor_pathwise-full-r4/tests/adjoint/test_libor_pathwise.cpp`; changed `/tmp/aad-study/B-libor_pathwise-full-r4/adjoints.toml` (status `pending` → `review`, hash recorded with `--update`)
SSA:
0. `delta = T(libor_delta)`, `sqh = aad::sqrt(delta)` (plain T, R7)
1. `L[0][i] = +L0[i]`, i = 0..N-1
2. `sum[n][n] = T(0)`, n = 0..Nmat-1
3. `v[n][i] = +lam[i - n - 1]`, i = n+1..N-1
4. `sum[n][i] = sum[n][i - 1] + v[n][i] * delta * L[n][i] / (T(1) + delta * L[n][i])`
5. `L[n + 1][i] = L[n][i] * aad::exp((v[n][i] * sum[n][i] - T(0.5) * v[n][i] * v[n][i]) * delta + v[n][i] * sqh * Z[n])`
6. `B[Nmat] = T(1)`
7. `B[j + 1] = B[j] / (T(1) + delta * L[Nmat][j])`, j = Nmat..N-1
8. `payoff[0] = T(0)`; for each k, `len[k]` and `strike[k]` are recorded as plain values (R7)
9. `V[k][0] = T(0)`
10. `V[k][i - Nmat + 1] = V[k][i - Nmat] + delta * B[i + 1] * (L[Nmat][i] - T(strike[k]))`
11. `b[k] = (V[k][len[k]].v > T(0))`
12. `if (b[k]) payoff[k + 1] = payoff[k] + V[k][len[k]]; else payoff[k + 1] = +payoff[k];`
13. `disc[0] = T(1)`
14. `disc[n + 1] = disc[n] / (T(1) + delta * L[n][n])`
15. `out = disc[Nmat] * payoff[libor_nopt]`

TBR:
- The in-place local array `L` is renamed per step as `L[n][i]`. A frozen rate `L_n` (n < Nmat) is read as `L[n][n]`, and `L_j` (j ≥ Nmat) as `L[Nmat][j]`.
- `L`, `sum`, `v`, `B`, `V`, `payoff` and `disc` are stored per iteration (R5).
- `b[k]` is recorded from `.v` (R4); `len[k]` and `strike[k]` are recorded as plain values (R7).
- `delta` and `sqh` are live plain-T constants.
- No external state is written, so no snapshot is needed.
- Every loop is fixed: `Nmat` is a template parameter, `N` is constexpr, and `len` depends only on k.

Args: L0: uniform, lam: uniform (Z is R7 and receives no accumulation; registry `shared = []`)
Depends on: none
Tests:
- V1 max rel err 2.67439e-10 (Nmat 4, 11 points) / 4.87516e-10 (Nmat 40, 11 points)
- V2 max abs err 7.10543e-15 (Nmat 4) / 3.55271e-15 (Nmat 40)
- V3 ok (Nmat 4) / ok (Nmat 40)
- doctest: 3/3 test cases, 8706/8706 assertions passed.
- `check_stale.py`: "registry OK", with no STALE (transitive) dependents.
Status: review
Judgement calls:
1. **`v` handled literally, not inlined.** The forward's `const S v = lam[i - n - 1]` is a value copy of an input, so I wrote it as the stored SSA local `v[n][i] = +lam[i - n - 1]`, with its mirror `adj(v[n][i]) = +lam[i - n - 1]`. Inlining `lam[i - n - 1]` would also be correct but is less literal. The cost is one extra `ad<T>` array of size Nmat×N.
2. **`len` and `strike` are forward-only.** They are non-differentiated control values, stored per k in the forward sweep (`int len[15]`, `double strike[15]`, used as `T(strike[k])`) and only read in the reverse sweep. `burgers_steps` records `b[n][i]` the same way.
3. **L0 and lam classed as uniform.** Each thread is one Monte Carlo path, and the initial curve and vols are parameters every path shares. They should be reduced by the kernel wrapper, not wrapped in `aad::shared`.
4. **Test design.**
   - Two cases: Nmat = 4 and the paper's Nmat = 40 (87 and 159 flattened arguments), with Z fixed by a constexpr formula.
   - The V1 hand points include the paper point (L0 = 0.05, lam = 0.2 flat) and two points with lam = 0 flat, where every rate stays exactly at L0. That puts the payoff branches on both sides by construction, with |V_k| ≥ 4.6e-4 against a step h of about 2e-6.
   - V2/V3 also run on an exact kink: L0 = 0.05 flat with lam = 0, where V_k == 0 exactly for strike 0.05.
5. **10h margin not measured at the paper point or the 8 random points.** The sandbox blocked writing a scratch checker to `/tmp/libor_scratch`, and I didn't work around it. The only evidence is the V1 result: a central difference straddling a payoff kink would err on the order of that swaption's slope, not 4.9e-10. A reviewer who wants a direct margin measurement needs a scratch location with write permission.

Not committed.