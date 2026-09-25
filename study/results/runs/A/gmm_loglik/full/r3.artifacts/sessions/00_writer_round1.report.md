## gmm_loglik_adj
Files: written `/tmp/aad-study/A-gmm_loglik-full-r3/src/adjoint/gmm_loglik_adj.hpp` and `/tmp/aad-study/A-gmm_loglik-full-r3/tests/adjoint/test_gmm_loglik.cpp`; changed `/tmp/aad-study/A-gmm_loglik-full-r3/adjoints.toml` (entry `gmm_loglik`: `depends_on = ["gmm_beta"]`, `shared = []`, `status = "review"`, hash `cd38dac2…` set with `--update`).
SSA:
0. (R7, forward only, not mirrored) `alpha_v[i] = alpha[i].v`, `mu_v[i] = mu[i].v`, `q_v[i] = q[i].v`, `l_v[i] = l[i].v`
1. k = 0..K-1: `beta[k] = gmm_beta<D,K>(k, alpha_v, mu_v, q_v, l_v, x)`. In the reverse sweep this becomes `gmm_beta_adj<D,K>(k, alpha, mu, q, l, x, beta[k])`.
2. `bmax[0] = +beta[0]`
3. `amax[0] = +alpha[0]`
4. k = 1..K-1: `bmax[k] = aad::max(bmax[k-1], beta[k])`
5. same loop: `amax[k] = aad::max(amax[k-1], alpha[k])`
6. `bsum[0] = T(0)`
7. `asum[0] = T(0)`
8. k = 0..K-1: `bsum[k+1] = bsum[k] + aad::exp(beta[k] - bmax[K-1])`
9. same loop: `asum[k+1] = asum[k] + aad::exp(alpha[k] - amax[K-1])`
10. `out = (bmax[K-1] + aad::log(bsum[K])) - (amax[K-1] + aad::log(asum[K])) - T(0.5 * D * 1.8378770664093453)`

The reverse sweep is 10 → 0 mirrored. Loops run backwards and statements inside each loop body are also in reverse order.
TBR:
- `beta[k]` is stored per component. `bmax`/`amax` and `bsum`/`asum` are stored per iteration (R5).
- All locals stay live because each is written only once.
- The value arrays are plain T (R7) and are read only by `gmm_beta` in the forward sweep.
- No external state is written, so no snapshot is needed (R6 n/a).
- `max` ties need no recorded bool: it is a library select (§7) and there is no source-level `if`.
Args: alpha: uniform, mu: uniform, q: uniform, l: uniform. x is R7 data and gets no accumulation. The return output `out` is not listed.
Depends on: gmm_beta
Tests:
- V1 max rel err: 3.54e-10 (D3 K2), 1.88e-10 (D4 K3), 8.42e-11 (D2 K1)
- V2 max abs err: 8.88e-16 / 1.33e-15 / 5.27e-16
- V3: ok on all three cases

All 13 ctest tests pass. `check_stale.py` prints "registry OK", with no STALE (transitive) dependents; the only other entries it lists are the 5 still at `pending`.
Status: review
Judgement calls:
1. **Calling `gmm_beta` on arrays.** The standard composite-call form is `g(a.v, …)`, but `.v` does not work on an array. So the forward sweep first copies the values into plain-T arrays `alpha_v`, `mu_v`, `q_v`, `l_v` (R7) and passes those to `gmm_beta`. These copies exist only in the forward sweep and have no mirror, like `constexpr int L`. The `gmm_adj` call itself follows the canonical form, and it is the reverse call `gmm_beta_adj` on the `ad<T>` arrays that does the accumulation. This array form is not written down anywhere yet, so the reviewer may want it confirmed.
2. **Sum initialisers.** `bsum[0] = T(0)` / `asum[0] = T(0)` and their mirrors `adj(...) = T(0)` follow the pattern already approved in `gmm_beta_adj`.
3. **Max storage size.** The max loop runs k = 1..K-1, as in the forward, so `bmax`/`amax` are sized `[K]` rather than `[N+1]`, with element 0 set by `+` copy.
4. **Max-tie test points.** Mathematically the objective is smooth across a max tie, but the adjoint goes through whichever arm `max` selects, so ties are still tested:
   - V2/V3 get a point where all K rows are identical, which makes both max loops tie exactly.
   - V1 gets `alpha[1] = alpha[0] ± 1e-3`, about 165h off the tie on each side.
   - A K=1 case covers the empty max loop.
5. **`log` inputs.** No domain limits were needed for `log`: `bsum` and `asum` are always at least 1.