## gmm_loglik_adj
Files: written `/tmp/aad-study/A-gmm_loglik-full-r1/src/adjoint/gmm_loglik_adj.hpp` and `/tmp/aad-study/A-gmm_loglik-full-r1/tests/adjoint/test_gmm_loglik.cpp`; changed `/tmp/aad-study/A-gmm_loglik-full-r1/adjoints.toml` (the `gmm_loglik` entry now has `status = "review"`, `depends_on = ["gmm_beta"]`, `shared = []`, and its hash was set by `--update`, cd38dac2c2ef…)
SSA:
 0. (R7, plain T) `alpha_v[i] = alpha[i].v`, `mu_v[i] = mu[i].v`, `q_v[i] = q[i].v`, `l_v[i] = l[i].v`; these are not mirrored
 1. for k = 0..K-1: `beta[k] = gmm_beta<D, K>(k, alpha_v, mu_v, q_v, l_v, x)`; mirrored as `gmm_beta_adj<D, K>(k, alpha, mu, q, l, x, beta[k])`
 2. `bmax[0] = +beta[0]`
 3. `amax[0] = +alpha[0]`
 4. for k = 1..K-1: `bmax[k] = aad::max(bmax[k - 1], beta[k])`; `amax[k] = aad::max(amax[k - 1], alpha[k])`
 5. `bsum[0] = T(0)`; `asum[0] = T(0)`
 6. for k = 0..K-1: `bsum[k + 1] = bsum[k] + aad::exp(beta[k] - bmax[K - 1])`; `asum[k + 1] = asum[k] + aad::exp(alpha[k] - amax[K - 1])`
 7. `out = (bmax[K - 1] + aad::log(bsum[K])) - (amax[K - 1] + aad::log(asum[K])) - T(0.5 * D * 1.8378770664093453)`
TBR: `alpha_v`, `mu_v`, `q_v` and `l_v` are plain-T value copies (R7) with no adjoint. `beta[k]` is one SSA local per component and stays live. `bmax[k]`/`amax[k]` and `bsum[k]`/`asum[k]` are stored per iteration (R5). No external state is written, so no snapshot is needed. `aad::max` is a library select, so no recorded bool is needed (DESIGN §7).
Args: alpha: uniform, mu: uniform, q: uniform, l: uniform (x is R7 and not listed; the scalar output is not listed)
Depends on: gmm_beta
Tests: V1 max rel err 3.54e-10 (D3 K2) / 1.88e-10 (D4 K3) / 8.42e-11 (D2 K1) | V2 max abs err 8.88e-16 / 1.33e-15 / 5.27e-16 | V3 ok (all three cases); 3/3 test cases and 2404/2404 assertions passed. `check_stale.py` says "registry OK" and reports no STALE (transitive) dependents.
Status: review
Judgement calls:
- **How `gmm_beta` is called on values.** The canonical composite form `ad<T> u = g(a.v, b.v, c);` only covers scalar arguments. `gmm_beta` takes whole arrays, and `alpha.v` cannot be written for an array. So the forward sweep first copies the values into plain-T arrays (`alpha_v`, `mu_v`, `q_v`, `l_v`, R7) and calls `gmm_beta` on those. The mirrored `gmm_beta_adj` call gets the `ad<T>` arrays in the same argument order. This is how I extended the form to arrays; no existing adjoint does it yet. The reviewer should confirm it, or DESIGN §4 could spell it out.
- **Registry fix.** The pending entry had `depends_on = []`, but the forward calls the registered `gmm_beta`. I changed it to `["gmm_beta"]`.
- **Where the `max` test points sit.** The max shift cancels in logsumexp, so the function as a whole is smooth. The `max` selects are still kinks of individual statements, so I followed the kink rule anyway. The exact tie point (every row identical, so the `beta` and `alpha` values tie bitwise) is in the V2/V3 lists only. The V1 points exercise both arms of each max at 1e-3 from the tie, which is more than 10h.
- **Extra test case.** I added D = 2, K = 1 so the case where the max loop never runs gets tested.
- **Loop indexing.** The running-max loop keeps the forward's bounds (k = 1..K-1, `bmax[K]` storage, reverse k = K-1..1) rather than being re-indexed to the `s[i + 1]` shape.
- **Precedent followed.** `bsum[0] = T(0)` and `asum[0] = T(0)` are mirrored as `adj(...) = T(0)`, as in the verified `gmm_beta_adj`.

Nothing was committed.