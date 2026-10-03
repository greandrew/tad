## libor_pathwise_adj
The adjoint is written and passes V1, V2 and V3 on host. The registry entry is at `review`, awaiting the reviewer. Nothing was committed.

Files:
- written: `/tmp/aad-study/B-libor_pathwise-full-r2/src/adjoint/libor_pathwise_adj.hpp`
- written: `/tmp/aad-study/B-libor_pathwise-full-r2/tests/adjoint/test_libor_pathwise.cpp`
- changed: `/tmp/aad-study/B-libor_pathwise-full-r2/adjoints.toml` (status `pending` → `review`, `forward_sha256` set by `--update`)

SSA: N = Nmat+40. Rate i is updated at steps n < min(i, Nmat), so step n reads `L[n][i]`, the discount reads the frozen `L[n][n]`, and the payoff reads `L[Nmat][j]`. `delta`, `sqh = aad::sqrt(delta)`, `len[k]` and `strike[k]` are plain R7 values.
1. `L[0][i] = +L0[i]`, i = 0..N-1
2. `sum[n][n+1] = T(0)`, n = 0..Nmat-1
3. `v[n][i] = +lam[i-n-1]`, i = n+1..N-1
4. `sum[n][i+1] = sum[n][i] + v[n][i]*delta*L[n][i]/(T(1)+delta*L[n][i])`
5. `L[n+1][i] = L[n][i]*aad::exp((v[n][i]*sum[n][i+1] - T(0.5)*v[n][i]*v[n][i])*delta + v[n][i]*sqh*Z[n])`
6. `B[Nmat] = T(1)`
7. `B[j+1] = B[j]/(T(1)+delta*L[Nmat][j])`, j = Nmat..N-1
8. `payoff[0] = T(0)`
9. `V[k][Nmat] = T(0)`, k = 0..14
10. `V[k][i+1] = V[k][i] + delta*B[i+1]*(L[Nmat][i] - T(strike[k]))`, i = Nmat..Nmat+len[k]-1
11. `b[k] = (V[k][Nmat+len[k]].v > T(0))`
12. `if (b[k]) payoff[k+1] = payoff[k] + V[k][Nmat+len[k]]; else payoff[k+1] = +payoff[k];`
13. `disc[0] = T(1)`
14. `disc[n+1] = disc[n]/(T(1)+delta*L[n][n])`
15. `out = disc[Nmat]*payoff[15]`

The reverse sweep is statements 15 → 1 with `adj(...)` on the left-hand side, every loop reversed, and the same `b[k]` used.

TBR: every local is stored per iteration or per step (`L`, `v`, `sum`, `B`, `V`, `payoff`, `disc`); `b[k]` is recorded from `.v`; `delta`, `sqh`, `len[k]` and `strike[k]` are plain R7 constants. No external state is written, so there is no snapshot. The `// TBR:` and `// ARGS:` lines in the file are the normative single-line form.

Args: L0: uniform, lam: uniform (Z is R7 and gets no accumulation)

Depends on: none (shared = [], no host-only profile)

Tests (three sizes: Nmat = 1, 8 and 40, the paper's size):

| Size | V1 max rel err | V2 max abs err | V3 |
|---|---|---|---|
| Nmat=1 | 4.93e-14 | 2.22e-15 | ok |
| Nmat=8 | 6.93e-14 | 2.00e-15 | ok |
| Nmat=40 | 1.73e-13 | 1.33e-15 | ok |

V2 condition factor is 1 in all three. 10852/10852 assertions passed. `check_stale.py`: registry OK, with no STALE (transitive) dependents.

Status: review

Judgement calls:
1. **Implicit else arm.** The forward's `if (V > 0)` has no else. To keep one assignment per path (R1) I added `else { payoff[k+1] = +payoff[k]; }`, mirrored in the reverse sweep. This follows `sf_substeps_adj` and `piecewise_mix_adj`.
2. **Volatility copy kept as a local.** `const S v = lam[i-n-1]` became the stored local `v[n][i] = +lam[i-n-1]` with its mirror, rather than being inlined. This is the literal R8 value copy.
3. **`len` and `strike` as arrays.** They depend only on k (plain R7 values), so I store them once in the forward sweep in `int len[15]` and `double strike[15]` and reuse them as the reverse loop bound and constant. They have no reverse statements.
4. **Unused array slots.** The SSA arrays are sized for the full index range (`L[Nmat+1][N]`, `sum[Nmat][N+1]`, `V[15][N+1]`), so some elements are never assigned or read. At Nmat = 40 that is about 50 KB of `ad<double>` per call on the stack, which could matter for a device build.
5. **Test normals changed after a first run.** My first fixed Z sequence had a running sum of about -8.75 over 40 steps, so at Nmat = 40 every swaption was out of the money and V1 was exactly 0 (a test that checked nothing). I kept the magnitudes and changed the signs so the running sum stays within ±1.8.
6. **Kink margins.** I could not run standalone programs, so I measured min |V_k| at every V1 point with a temporary diagnostic test case run through ctest, then deleted it. The smallest margin is 7.8e-5 against a 10h effect of about 5e-6, and every point has swaptions on both sides of the strike. The V2/V3 point sitting exactly on the kink is `lam = 0, L0 = 0.05`: rates stay frozen, so the five strike-0.05 swaptions have V_k = 0 exactly.
7. **No scratch files left behind.** A scratch file I briefly created in `build/` has been deleted.