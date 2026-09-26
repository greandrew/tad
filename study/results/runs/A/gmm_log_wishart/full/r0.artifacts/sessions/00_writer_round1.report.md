## gmm_log_wishart_adj
The adjoint is written and all three checks pass on host. The registry entry is at `status = "review"`; nothing was committed.

Files: written `/tmp/aad-study/A-gmm_log_wishart-full-r0/src/adjoint/gmm_log_wishart_adj.hpp` and `/tmp/aad-study/A-gmm_log_wishart-full-r0/tests/adjoint/test_gmm_log_wishart.cpp`; changed `/tmp/aad-study/A-gmm_log_wishart-full-r0/adjoints.toml` (`gmm_log_wishart` entry moved from `pending` to `review`, hash recorded with `check_stale.py --update gmm_log_wishart` as `071c55cbbd0a…`)
SSA: (`L = D*(D-1)/2` is a constexpr int.)
 1. `fr[0] = T(0)`
 2. `sq[0] = T(0)`
 3. for j in 0..D-1: `e[j] = aad::exp(q[k*D+j])`
 4. for j in 0..D-1: `fr[j+1] = fr[j] + e[j]*e[j]`
 5. for j in 0..D-1: `sq[j+1] = sq[j] + q[k*D+j]`
 6. for t in 0..L-1: `fr[D+t+1] = fr[D+t] + l[k*L+t]*l[k*L+t]`
 7. `const int n = D + m + 1` (plain int, R7; not mirrored)
 8. `y = T(n*D)*aad::log(gamma/aad::sqrt(T(2))) - T(0.5)*gamma*gamma*fr[D+L] + T(m)*sq[D]`

 The reverse sweep is 8, then 6 with t going backwards, then 5, 4, 3 with j going backwards, then 2 and 1. There are no hand-written adjoint statements and no `ad<T>` copies.
TBR: `fr` is one array of size D+L+1: both loops write to it, and each element is its own SSA local (R5). `sq[j]` is stored per iteration (R5). `e[j]` is stored per iteration because statement 4 needs it. `n` is a plain int that no partial uses. `q` and `l` are only read, so nothing needs a snapshot (no R6 case).
Args: q: private, l: private (only row k gets an accumulation). k, gamma and m are R7 constants and get none. `shared = []`.
Depends on: none
Tests: V1 max rel err 3.03e-10 (k=1, gamma=1.5, m=2) / 1.28e-10 (k=0, gamma=0.7, m=0), 12 points each | V2 max abs err 1.78e-15 / 4.44e-16 | V3 ok / ok
Status: review
Judgement calls:
- **`q` and `l` classified as private, not uniform.** The gmm driver calls this function once per component k, and each call adds only into row k, so no two calls write the same element. If a future kernel runs this function in the same pass as `gmm_loglik` (where `q`/`l` are read by every data-point thread), the kernel wrapper will need to treat them as uniform.
- **`gamma` is a constant.** The forward's documentation says "not differentiated, R7", so the adjoint takes it as plain `T gamma` and gives it no adjoint. The tests therefore hold `gamma` fixed rather than differencing it.
- **Two test configurations instead of one.** The harness has no driver for array parameters mixed with `int` and constant arguments. So the test calls `v1`/`v2`/`v3` directly with lambdas that pack the arguments, as `test_ring_fractions.cpp` does, at D=3, K=2 (12 flat inputs). The two configurations cover both row offsets and the m=0 case. V1 also confirms the other row gets exactly zero adjoint. There is only one index parameter, so no aliasing case applies.
- **The loop-carried `frob` is one array across both loops** rather than two arrays joined by a copy, which would be a statement the forward doesn't have.

`check_stale.py` reports "registry OK" with no STALE (transitive) dependents. The only other entries it lists are the pending `gmm_beta`, `gmm_loglik`, `ba_reproj`, `ba_weight`, `ode_rk4_step` and `llsq_term`.