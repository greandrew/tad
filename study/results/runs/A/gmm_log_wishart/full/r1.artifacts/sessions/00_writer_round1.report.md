## gmm_log_wishart_adj
Files: written `/tmp/aad-study/A-gmm_log_wishart-full-r1/src/adjoint/gmm_log_wishart_adj.hpp` and `/tmp/aad-study/A-gmm_log_wishart-full-r1/tests/adjoint/test_gmm_log_wishart.cpp`; changed `/tmp/aad-study/A-gmm_log_wishart-full-r1/adjoints.toml` (status `pending` → `review`; hash recorded by `--update`: `071c55cbbd0a…`)
SSA:
1. `constexpr int L = D*(D-1)/2` (R7)
2. `fr[0] = T(0)`
3. `sq[0] = T(0)`
4. loop j = 0..D-1: `e[j] = exp(q[k*D+j])`
5. loop j: `fr[j+1] = fr[j] + e[j]*e[j]`
6. loop j: `sq[j+1] = sq[j] + q[k*D+j]`
7. loop t = 0..L-1: `fr[D+t+1] = fr[D+t] + l[k*L+t]*l[k*L+t]`
8. `const int n = D+m+1` (R7)
9. `out = T(n*D)*log(gamma/sqrt(T(2))) - T(0.5)*gamma*gamma*fr[D+L] + T(m)*sq[D]`

The reverse sweep runs 9, then 7 (t descending), then 6, 5, 4 inside one loop (j descending), then 3, then 2.
TBR: `L (stmt 1) R7 constexpr int; fr[i] stored per iteration across both loops (R5); sq[j] stored per iteration (R5); e[j] stored per iteration (R5); n (stmt 8) R7 int, live`. The function writes no external state, so nothing is snapshotted. It has no source branches, so it records no bools.
Args: q: private, l: private (k, gamma, m are R7 and receive no accumulation, so they are not listed)
Depends on: none
Tests:
- k=1, m=2, gamma=1.3: V1 max rel err 2.0093e-10 | V2 max abs err 3.55271e-15 | V3 ok
- k=0, m=0, gamma=0.7: V1 max rel err 1.0913e-10 | V2 max abs err 2.22045e-16 | V3 ok
- 6/6 test cases, 640/640 assertions passed.
- `check_stale.py`: registry OK, no STALE (transitive) dependents; 6 other entries are still PENDING.
Status: review
Judgement calls:
1. **`gamma` is not differentiated.** The forward declares it as `S gamma`, but its doc says "not differentiated, R7". Following that and DESIGN §4, the adjoint takes plain `T gamma` in the same position. So the adjoint gives no gradient with respect to gamma. If one is needed, the forward doc and signature must change first.
2. **One storage array for both loops.** The `frob` total builds up across both source loops. I stored it in a single array `fr[D + L + 1]`, with the second loop writing `fr[D+t+1]`. That avoids an extra copy statement between the loops.
3. **q and l classed private.** Only row k is read and accumulated. I assumed one call (or thread) per component k, so the rows never overlap. If a kernel wrapper had several threads call this with the same k, q and l would need to be shared-scattered instead.
4. **Custom test wrappers.** Because of the R7 parameters and array inputs, the test cannot use `AAD_VERIFY_ADJOINT`. Instead it calls `aad::verify::v1/v2/v3` directly, with lambdas that flatten q (args 0–5) and l (args 6–11) and hold k, gamma and m fixed; ring_fractions' test packs its array the same way.
5. **Test points.** D=3, K=2, so L=3. I tested two cases, k=1 and k=0, so indexing into a row other than the first is covered, and V1 checks that entries outside row k get zero adjoint. m=0 covers the case where the sum-of-q term drops out. There are no kinks, so I added no hand-chosen points. With only one index parameter there is no aliasing case.