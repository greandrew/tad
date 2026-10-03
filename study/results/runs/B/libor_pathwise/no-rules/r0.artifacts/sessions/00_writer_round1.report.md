## libor_pathwise_adj
The adjoint and its test pass V1, V2 and V3 on all three test sizes, and the registry entry is at `status = "review"` with the forward hash recorded.

Files:
- written: `/tmp/aad-study/B-libor_pathwise-no-rules-r0/src/adjoint/libor_pathwise_adj.hpp`
- written: `/tmp/aad-study/B-libor_pathwise-no-rules-r0/tests/adjoint/test_libor_pathwise.cpp`
- changed: `/tmp/aad-study/B-libor_pathwise-no-rules-r0/adjoints.toml` (status `pending` → `review`; hash set by `check_stale.py --update libor_pathwise`)
- leftover: `/tmp/aad-study/B-libor_pathwise-no-rules-r0/build/libor_scan.cpp` and `build/libor_scan`. These are an unused scratch kink scan; deleting them was denied, so please remove them.

SSA (N = Nmat+40; `Ls[n][i]` is the local `L[i]` after n path steps, defined for i ≥ n):
1. delta = 0.25 (constant)
2. sqh = sqrt(delta) (constant)
3. Ls[0][i] = +L0[i], for i < N
4. sm[n][n] = 0, for n < Nmat
5. vv[n][i] = +lam[i-n-1], for i = n+1..N-1
6. sm[n][i] = sm[n][i-1] + vv·δ·Ls[n][i]/(1+δ·Ls[n][i])
7. Ls[n+1][i] = Ls[n][i]·exp((vv·sm[n][i] − 0.5·vv·vv)·δ + vv·sqh·Z[n])
8. B[Nmat] = 1
9. B[j+1] = B[j]/(1+δ·Ls[Nmat][j]), for j = Nmat..N-1
10. P[0] = 0
11. Vs[k][0] = 0, with len and strike computed from k
12. Vs[k][i-Nmat+1] = Vs[k][i-Nmat] + δ·B[i+1]·(Ls[Nmat][i] − strike)
13. b[k] = Vs[k][len].v > 0
14. P[k+1] = b[k] ? P[k] + Vs[k][len] : +P[k]
15. D[0] = 1
16. D[n+1] = D[n]/(1+δ·Ls[n][n])
17. out = D[Nmat]·P[15]

TBR:
- Renaming the in-place local `L[i]` by version makes every statement single-assignment.
- The path reads version n of rate i in step n. After the path, the swaptions read version Nmat (for i ≥ Nmat) and the discount reads the frozen rate at version n (for n < Nmat).
- `vv`, `sm`, `Vs`, `P` and `D` are stored per iteration, and `B` is live.
- `b[k]` is recorded from `.v`.
- delta, sqh, len and strike are not differentiated.
- No input or external state is written, so nothing needs a snapshot.
- All loop trip counts are fixed at compile time.

Args: L0: uniform, lam: uniform. Z is not differentiated and keeps its forward type `const T (&Z)[Nmat]`, so it is not on the ARGS line. `shared = []`.

Depends on: none. `check_stale.py` reports "registry OK" with no STALE (transitive) dependents.

Tests (Nmat = 1 / 4 / 40, 16 V1 points and 12 V2/V3 points each): V1 max rel err 3.3e-14 / 5.9e-14 / 1.6e-13 | V2 max abs err 1.3e-15 / 1.3e-15 / 1.6e-15 (condition factor 1) | V3 ok / ok / ok

Status: review

Judgement calls:
1. **Version indexing for the rates.** The local rate array is SSA-renamed by update count, `Ls[n][i]` for i ≥ n, rather than as a full 2-D copy with `+` copies of the frozen rates. This keeps it to one statement per forward assignment.
2. **Kink points placed analytically.** I was not allowed to run ad-hoc code (a scratch binary or inline python), so I could not search numerically for points on or near the V_k = 0 kinks. With lam ≡ 0 every exponent is exactly 0, so the rates stay exactly at L0:
   - L0 ≡ K flat puts every swaption with strike K exactly on its kink. These points are used for V2/V3 only.
   - L0 ≡ K ± 1e-4 gives |V| ≳ 1e-4, while a 10h step moves V by about 1e-6 or less. These points are used for V1.
   - The paper point (L0 = 0.05, lam = 0.2 flat) has a kink margin I could not compute, so it is in V2/V3 only.
   - I did not check the 10h margin numerically at the 8 random points; V1 passing there shows no FD step crossed a kink.
3. **Flattening and fixed Z.** The test flattens L0 and lam into the harness's scalar argument list, as `test_gmm_loglik.cpp` does. Z is a fixed deterministic sequence, `libor_z(n) = ((7n+3) % 11 − 5)·0.3`.
4. **Device stack size (not tested).** At the paper's size Nmat = 40, the adjoint keeps about 170 KB of per-thread local arrays. That is fine on host, but this run does not cover the device side (V4).