## gmm_loglik_adj
Files: written `/tmp/aad-study/A-gmm_loglik-full-r2/src/adjoint/gmm_loglik_adj.hpp` and `/tmp/aad-study/A-gmm_loglik-full-r2/tests/adjoint/test_gmm_loglik.cpp`; changed `/tmp/aad-study/A-gmm_loglik-full-r2/adjoints.toml` (entry set to `status = "review"`, `depends_on = ["gmm_beta"]`, `shared = []`; hash recorded with `--update`, now `cd38dac2c2ef…`)
SSA:
 0. (R7, forward sweep only) `alpha_v[i] = alpha[i].v; mu_v[i] = mu[i].v; q_v[i] = q[i].v; l_v[i] = l[i].v;`
 1. for k = 0..K-1: `beta[k] = gmm_beta<D,K>(k, alpha_v, mu_v, q_v, l_v, x)`; mirrored as `gmm_beta_adj<D,K>(k, alpha, mu, q, l, x, beta[k])` with k running K-1..0
 2. `bmax[0] = +beta[0]`
 3. `amax[0] = +alpha[0]`
 4. for k = 1..K-1: `bmax[k] = aad::max(bmax[k-1], beta[k])`; `amax[k] = aad::max(amax[k-1], alpha[k])`
 5. `bsum[0] = T(0)`
 6. `asum[0] = T(0)`
 7. for k = 0..K-1: `bsum[k+1] = bsum[k] + aad::exp(beta[k] - bmax[K-1])`; `asum[k+1] = asum[k] + aad::exp(alpha[k] - amax[K-1])`
 8. `out = (bmax[K-1] + aad::log(bsum[K])) - (amax[K-1] + aad::log(asum[K])) - T(0.5 * D * 1.8378770664093453)`
TBR: Every local is assigned once, so each one is still intact at its reverse position. `beta[k]` is stored per component (R5) and stays live until its `gmm_beta_adj` call, by which point statements 7, 4 and 2 have already added their contributions to its adjoint. `bmax[k]`, `amax[k]`, `bsum[k]` and `asum[k]` are stored per iteration (R5). The value arrays `alpha_v`, `mu_v`, `q_v` and `l_v` are plain `T` and are read only by the forward `gmm_beta` call. No external state is written, so no snapshot is needed. `aad::max` is a library select, so no recorded `bool` is needed (DESIGN §7).
Args: alpha: uniform, mu: uniform, q: uniform, l: uniform (x is R7 data, receives no accumulation, not listed; out is the scalar return output, not listed)
Depends on: gmm_beta
Tests: V1 max rel err 1.60e-10 (D2 K2) / 3.17e-10 (D3 K3) / 1.88e-10 (D4 K3) | V2 max abs err 6.66e-16 / 5.55e-16 / 1.33e-15 | V3 ok (all three cases); full ctest run 13/13 passed; `check_stale.py`: registry OK, no STALE (transitive) dependents (only the 5 still-pending entries listed)
Status: review
Judgement calls:
- **Composite call with array arguments.** The canonical form is `ad<T> u = g(a.v, …)`, but `gmm_beta` takes arrays, and an `ad<T>` array has no `.v`. In the forward sweep I copy the values into plain-`T` arrays (`alpha_v`, `mu_v`, `q_v`, `l_v`) and call `gmm_beta` on those. These are non-differentiated reads through `.v`, so they are not `ad<T>` copies (R8 does not apply) and they have no mirror in the reverse sweep. The reviewer should check whether this counts as the array form of `a.v`.
- **Starting values of the running sums.** `bsum[0] = T(0)` and `asum[0] = T(0)` are mirrored as `adj(bsum[0]) = T(0)` and `adj(asum[0]) = T(0)`. This follows the `gmm_beta_adj` precedent (`sumq[0]`, `sq[0]`).
- **Uniform classification.** `alpha`, `mu`, `q` and `l` are model parameters that every data point reads, so I classed them uniform. This matches the `gmm_beta` entry.
- **Test points at max ties.** f is smooth everywhere, but the internal `max` nodes switch arm at ties. The exact-tie point (all parameters 0.25) is used in V2/V3 only. The V1 points spread `alpha[k]` by 1e-3 per component, which is at least 160h from each tie.