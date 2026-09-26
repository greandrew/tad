## gmm_log_wishart_adj
Files: wrote `/tmp/aad-study/A-gmm_log_wishart-full-r2/src/adjoint/gmm_log_wishart_adj.hpp` and `/tmp/aad-study/A-gmm_log_wishart-full-r2/tests/adjoint/test_gmm_log_wishart.cpp`. Changed `/tmp/aad-study/A-gmm_log_wishart-full-r2/adjoints.toml`: status is now `review` and `forward_sha256` was set by `--update`.
SSA:
0. `constexpr int L = D*(D-1)/2` (R7)
1. `fr[0] = T(0)`
2. `sq[0] = T(0)`
3. for j = 0..D-1: `e[j] = aad::exp(q[k*D+j])`
4. same loop: `fr[j+1] = fr[j] + e[j]*e[j]`
5. same loop: `sq[j+1] = sq[j] + q[k*D+j]`
6. for t = 0..L-1: `fr[D+t+1] = fr[D+t] + l[k*L+t]*l[k*L+t]`
7. `const int n = D + m + 1` (R7 int)
8. `out = T(n*D)*aad::log(gamma/aad::sqrt(T(2))) - T(0.5)*gamma*gamma*fr[D+L] + T(m)*sq[D]`

The reverse sweep is statement 8, then the t loop reversed, then the j loop reversed with statements 5, 4, 3 in that order, then 2 and 1. The plain-typed statements 0 and 7 are not mirrored.
TBR: `fr[i]`, `sq[j]` and `e[j]` are stored per iteration (R5). `n` is a live plain int. No external state is updated because `q` and `l` are pure inputs, so no snapshot is needed (R6).
Args: q: private, l: private (`k`, `gamma` and `m` are R7 constants and receive nothing; `out` is the seeded return and is not listed)
Depends on: none
Tests: V1 max rel err 2.08569e-10 (k=1, γ=1.3, m=2) / 1.11161e-10 (k=0, γ=0.7, m=0) | V2 max abs err 1.42109e-14 / 4.44089e-16 | V3 ok / ok (6/6 test cases, 960/960 assertions)
Status: review
Judgement calls:
- **`gamma` is a plain `T` constant.** In the forward it has type `S`, but the forward's docs say it is "not differentiated, R7", so the adjoint takes `T gamma` and the test passes it as `S(gamma)` with zero tangent. If the gradient with respect to `gamma` is ever wanted, the forward's interface changes and this adjoint has to be re-derived.
- **`q` and `l` are classed as private, not uniform or shared-scattered.** A call reads and accumulates only row `k`, and the driver calls it once per component (`bench/gradbench/aad/gmm.cpp:78`). With one device thread per `k` the rows written don't overlap. If a kernel ever had several threads call it with the same `k`, these would need to become `shared`.
- **Test setup.** The test uses D=3, K=2 (L=3) and passes both rows as free arguments, so V1 also checks that the row not selected by `k` gets a zero adjoint. It covers two configurations, `k=1` and `k=0`, and uses the scalar `v1`/`v2`/`v3` drivers through flattening lambdas, the same approach as `test_ring_fractions.cpp`. There are no kinks, so the hand-chosen points have no distance constraint.

Registry: `python3 tools/check_stale.py` prints `registry OK`. No `STALE (transitive)` dependents. The other gradbench entries (gmm_beta, gmm_loglik, ba_reproj, ba_weight, ode_rk4_step, llsq_term) are still PENDING. Nothing was committed.