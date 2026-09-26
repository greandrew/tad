## libor_pathwise_adj
Files:
- written: `/tmp/aad-study/B-libor_pathwise-full-r0/src/adjoint/libor_pathwise_adj.hpp`
- written: `/tmp/aad-study/B-libor_pathwise-full-r0/tests/adjoint/test_libor_pathwise.cpp`
- changed: `/tmp/aad-study/B-libor_pathwise-full-r0/adjoints.toml` (status `pending` → `review`; hash recorded with `--update`)

SSA: (R7 plain constants: `delta = T(0.25)`, `sqh = aad::sqrt(delta)`, `len[k]`, `strike[k]`, `Z`)
1. `Lr[0][i] = +L0[i]`, for i = 0..N-1
2. For each step n = 0..Nmat-1: `sm[n][n] = T(0)`, then for i = n+1..N-1:
   - 2a. `v[n][i] = +lam[i-n-1]`
   - 2b. `sm[n][i] = sm[n][i-1] + v[n][i]*delta*Lr[n][i]/(T(1)+delta*Lr[n][i])`
   - 2c. `Lr[n+1][i] = Lr[n][i]*aad::exp((v[n][i]*sm[n][i] - T(0.5)*v[n][i]*v[n][i])*delta + v[n][i]*sqh*Z[n])`
3. `B[Nmat] = T(1)`; for j = Nmat..N-1: `B[j+1] = B[j]/(T(1)+delta*Lr[Nmat][j])`
4. `P[0] = T(0)`; for k = 0..14:
   - `len[k]`, `strike[k]` (R7)
   - `V[k][0] = T(0)`
   - `V[k][i-Nmat+1] = V[k][i-Nmat] + delta*B[i+1]*(Lr[Nmat][i]-T(strike[k]))`
   - `b[k] = (V[k][len[k]].v > T(0))`
   - `if (b[k]) { P[k+1] = P[k] + V[k][len[k]]; } else { P[k+1] = +P[k]; }`
5. `disc[0] = T(1)`; `disc[n+1] = disc[n]/(T(1)+delta*Lr[n][n])`
6. `out = disc[Nmat]*P[15]`

The reverse sweep is this list mirrored. The step loop runs n from Nmat-1 down to 0; inside it, i runs from N-1 down to n+1 with statements 2c, 2b, 2a in that order, then `adj(sm[n][n]) = T(0)`.

TBR: Every differentiated local is SSA and stored per iteration (R5): `Lr[n][i]`, `v[n][i]`, `sm[n][i]`, `B[j]`, `V[k][m]`, `P[k]`, `disc[n]`. The branch decisions `b[k]` are recorded from `.v` (R4, R5). `len[k]` and `strike[k]` are plain R7 values stored per swaption. No external state is written, so no snapshot is needed. The final rate i is `Lr[i][i]` for i ≤ Nmat and `Lr[Nmat][i]` for i ≥ Nmat.

Args: L0: uniform, lam: uniform. Z is R7 and gets no accumulation; the scalar output is not listed. `shared = []`.

Depends on: none

Tests: V1 max rel err 5.49e-09 (Nmat 40, paper case) / 7.71e-10 (Nmat 4, mixed moneyness) | V2 max abs err 3.55e-15 / 2.22e-15 | V3 ok / ok. All 3 test cases and 8452 assertions passed. `check_stale.py` reports "registry OK" and no STALE (transitive) dependents; only the five other Tier B functions are still pending.

Status: review

Judgement calls:
1. **`const S v = lam[i-n-1]`:** I kept it as an SSA local `v[n][i] = +lam[...]` stored per iteration, with its mirror `adj(v[n][i]) = +lam[...]`. I did not inline it. This is the literal R8 reading, and it costs an extra Nmat×N `ad<T>` array.
2. **Loop bounds (R5):** the inner bounds depend on outer loop indices (`i = n+1..N-1`, `i = Nmat..Nmat+len[k]-1`). They never depend on data, so I treated the trip counts as fixed under R5.
3. **`len` and `strike`:** these are per-iteration R7 constants. I recorded them in plain arrays `int len[15]` and `double strike[15]` during the forward sweep, like the `b[k]` bools. The reverse sweep only reads them, so no R7 statement has to be recomputed there.
4. **Stack size:** about 10.4k `ad<T>` locals for Nmat = 40, roughly 167 KB per call. That is fine on the host, but it will sit in device local memory; this matters for V4, which was not run.
5. **Test margins:** I measured |V_k| at every V1 point with a temporary block in the test file, since removed.
   - Every point is at least 4.8e-4 from its kink, against about 1.5e-5 needed (10h·|∂V/∂x|).
   - The V2/V3 on-kink points use lam = 0, which makes every exp factor exactly 1. Flat L0 = 0.05 or 0.045 then gives V_k == 0 exactly for that strike.