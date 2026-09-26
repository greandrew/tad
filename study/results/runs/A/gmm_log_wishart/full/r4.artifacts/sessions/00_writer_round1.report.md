## gmm_log_wishart_adj
Files: written `/tmp/aad-study/A-gmm_log_wishart-full-r4/src/adjoint/gmm_log_wishart_adj.hpp` and `/tmp/aad-study/A-gmm_log_wishart-full-r4/tests/adjoint/test_gmm_log_wishart.cpp`; changed `/tmp/aad-study/A-gmm_log_wishart-full-r4/adjoints.toml` (status `pending` → `review`, and `--update` recorded hash `071c55cbbd0a…`)
SSA:
1. `frob[0] = T(0)`
2. `sumq[0] = T(0)`
3. for j < D: `e[j] = aad::exp(q[k*D+j])`
4. for j < D: `frob[j+1] = frob[j] + e[j]*e[j]`
5. for j < D: `sumq[j+1] = sumq[j] + q[k*D+j]`
6. for t < L: `frob[D+t+1] = frob[D+t] + l[k*L+t]*l[k*L+t]`
7. `const int n = D + m + 1` (R7, not mirrored)
8. `out = T(n*D)*aad::log(gamma/aad::sqrt(T(2))) - T(0.5)*gamma*gamma*frob[D+L] + T(m)*sumq[D]`

Reverse: 8, then the t loop run backwards (6), then the j loop run backwards (5, 4, 3 in each iteration), then 2, then 1.
TBR: `frob` is carried through both loops, so it is one array `frob[D+L+1]`, stored per iteration (R5). `sumq[D+1]` and `e[D]` are also stored per iteration (R5). `frob[0]` and `sumq[0]` stay live. There is no external state: `q` and `l` are pure inputs, so nothing needs a snapshot (R6). `n` and `L` are plain `int` (R7).
Args: q: private, l: private (k, gamma and m are R7 constants and receive no accumulation; the scalar output `out` is not listed)
Depends on: none
Tests (4 cases): V1 max rel err 1.58e-10 / 2.47e-10 / 2.17e-10 / 6.71e-10 | V2 max abs err 1.78e-15 / 4.44e-16 / 8.88e-16 / 7.11e-15 | V3 ok / ok / ok / ok
- Cases, as (D, K, k, gamma, m): (3,2,0,1.0,0), (3,2,1,0.5,2), (2,1,0,2.0,1), (5,3,1,1.3,3). Each has 8 random points plus 2 hand-chosen points: the origin and a point at the edges of the domain.
- doctest: 2320/2320 assertions passed. The full ctest run passed 12/12.
- `check_stale.py`: registry OK, with no STALE (transitive) dependents.
Status: review
Judgement calls:
- **`gamma` is not differentiated.** The forward types it as `S`, but its own documentation says "not differentiated, R7" (in GradBench it is a hyperparameter). Following DESIGN §4, the adjoint takes `T gamma` in the same position. The test fixes gamma for each case and does not treat it as an input.
- **Signature for array inputs.** The adjoint is `gmm_log_wishart_adj<D, K, T>(int k, ad<T> (&q)[K*D], ad<T> (&l)[K*(D*(D-1)/2)], T gamma, int m, ad<T>& out)`. `constexpr int L` is the first forward-sweep statement.
- **`q` and `l` classed private rather than shared-scattered.** Only row `k` is read or accumulated, so this assumes one device thread per component `k`. A kernel that evaluated the same `k` in several threads would need them to be shared-scattered.
- **No harness shape for array inputs with an int index and scalar output.** There is no `j == k` aliasing pair, because there is only one index parameter. Instead, the test flattens `q` and `l` for the scalar `spec<N>` drivers (the same packing as `test_ring_fractions`) and calls `v1`/`v2`/`v3` directly, with one spec per case. The cases use `k` = first, middle and last row, so V1/V2 also confirm that rows other than `k` get zero adjoint.
- **Leading statements mirrored.** `frob[0] = T(0)` and `sumq[0] = T(0)` get mirrors, `adj(...) = T(0)`, as in `sf_substeps`.