## gmm_loglik_adj
Files: written `/tmp/aad-study/A-gmm_loglik-full-r4/src/adjoint/gmm_loglik_adj.hpp` and `/tmp/aad-study/A-gmm_loglik-full-r4/tests/adjoint/test_gmm_loglik.cpp`; changed `/tmp/aad-study/A-gmm_loglik-full-r4/adjoints.toml` (the gmm_loglik entry: `depends_on = ["gmm_beta"]`, `shared = []`, `status = "review"`, hash set by `check_stale.py --update gmm_loglik`)
SSA:
1. `alpha_v[i] = alpha[i].v; mu_v[i] = mu[i].v; q_v[i] = q[i].v; l_v[i] = l[i].v` (plain-`T` R7 value arrays, forward only, no mirror)
2. `beta[k] = gmm_beta<D, K>(k, alpha_v, mu_v, q_v, l_v, x)` for k = 0..K-1; the reverse sweep calls `gmm_beta_adj<D, K>(k, alpha, mu, q, l, x, beta[k])` for k = K-1..0
3. `bmax[0] = +beta[0]`
4. `amax[0] = +alpha[0]`
5. `bmax[k] = aad::max(bmax[k - 1], beta[k])` for k = 1..K-1
6. `amax[k] = aad::max(amax[k - 1], alpha[k])` for k = 1..K-1
7. `bsum[0] = T(0)`
8. `asum[0] = T(0)`
9. `bsum[k + 1] = bsum[k] + aad::exp(beta[k] - bmax[K - 1])` for k = 0..K-1
10. `asum[k + 1] = asum[k] + aad::exp(alpha[k] - amax[K - 1])` for k = 0..K-1
11. `out = (bmax[K - 1] + aad::log(bsum[K])) - (amax[K - 1] + aad::log(asum[K])) - T(0.5 * D * 1.8378770664093453)`
TBR: beta[k] (stmt 2) is live. bmax[k], amax[k], bsum[k] and asum[k] are stored per iteration (R5). The value arrays alpha_v, mu_v, q_v and l_v (stmt 1) are only read by the forward `gmm_beta` calls. No external state is written, so nothing is snapshotted. `aad::max` is a library select, so it needs no recorded bool (DESIGN §7).
Args: alpha: uniform, mu: uniform, q: uniform, l: uniform. x is R7 data and gets no accumulation. The scalar output is not listed.
Depends on: gmm_beta
Tests: V1 max rel err 8.42e-11 (D2 K1), 3.54e-10 (D3 K2), 1.88e-10 (D4 K3) | V2 max abs err 5.27e-16 (D2 K1), 8.88e-16 (D3 K2), 1.33e-15 (D4 K3) | V3 ok (all three cases). The full ctest suite passes (13/13).
Status: review
Judgement calls:
- **Calling the composite on array values.** The canonical form `ad<T> u = g(a.v, b.v, c);` only covers scalar arguments, and `gmm_beta` takes whole arrays. `include/aad/` has no helper that turns an `ad<T>` array into a value array. So the forward sweep fills plain-`T` R7 local arrays (`alpha_v[i] = alpha[i].v`, and the same for mu, q and l), calls `gmm_beta` on them, and those fills have no mirror in the reverse sweep. This is the most likely thing for the reviewer to question. It may need a canonical form, or a library helper, added to DESIGN.md / aad-semantics.
- **Tie points in V1.** Both logsumexps subtract a running `max`, but the function value does not depend on which element the max selects. So the function is smooth at max ties, and the tie points (all parameters 0.25) are in the V1 list as well as V2/V3, instead of sitting 10h away from the tie. A second point makes alpha rise from -1 to 1 so that both running maxima switch to the last element.
- **Zero initialisers.** `bsum[0] = T(0)` and `asum[0] = T(0)` are mirrored as `adj(...) = T(0)`, following the accepted `gmm_beta_adj` precedent.
- **TBR line.** I left out the trailing "no external state written, no snapshot" item, because the gmm_beta review flagged that item as a format finding.
- **ARGS.** alpha, mu, q and l are classed as uniform (one parameter set read by every data-point thread), the same as `gmm_beta_adj`, so `shared = []`.

The registry check reports `registry OK` with no STALE (transitive) entries; only the other five gradbench functions are listed as PENDING. Nothing was committed.