## gmm_loglik_adj
The adjoint is written and all three host tests pass. The registry entry is at `review`, awaiting the reviewer. I did not commit anything.

Files:
- written: `/tmp/aad-study/A-gmm_loglik-full-r0/src/adjoint/gmm_loglik_adj.hpp`
- written: `/tmp/aad-study/A-gmm_loglik-full-r0/tests/adjoint/test_gmm_loglik.cpp`
- changed: `/tmp/aad-study/A-gmm_loglik-full-r0/adjoints.toml` (entry `gmm_loglik`: `depends_on = ["gmm_beta"]`, `shared = []`, `status = "review"`, `forward_sha256` set to cd38dac2c2ef… by `--update`)

SSA:
0. Plain-`T` value copies `alpha_v[K]`, `mu_v[K*D]`, `q_v[K*D]`, `l_v[K*L]` taken from `.v`. They are not differentiated (R7), are used only in the forward sweep, and have no mirror.
1. `beta[k] = gmm_beta<D,K>(k, alpha_v, mu_v, q_v, l_v, x)`, k = 0..K-1. In the reverse sweep this becomes `gmm_beta_adj<D,K>(k, alpha, mu, q, l, x, beta[k])`, run k = K-1..0.
2. `bmax[0] = +beta[0]`
3. `amax[0] = +alpha[0]`
4. `bmax[k] = aad::max(bmax[k-1], beta[k])`, k = 1..K-1
5. `amax[k] = aad::max(amax[k-1], alpha[k])`, k = 1..K-1 (same loop body as 4)
6. `bsum[0] = T(0)`
7. `asum[0] = T(0)`
8. `bsum[k+1] = bsum[k] + aad::exp(beta[k] - bmax[K-1])`, k = 0..K-1
9. `asum[k+1] = asum[k] + aad::exp(alpha[k] - amax[K-1])`, k = 0..K-1 (same loop body as 8)
10. `out = (bmax[K-1] + aad::log(bsum[K])) - (amax[K-1] + aad::log(asum[K])) - T(0.5 * D * 1.8378770664093453)`

TBR:
- `beta[k]` is stored per component (R5).
- `bmax[k]`, `amax[k]`, `bsum[k]` and `asum[k]` are stored per iteration (R5).
- The value copies are R7 and are read only in the forward sweep.
- No external state is written, so nothing needs a snapshot.
- The two `aad::max` calls are library selects, so no bool needs recording (§7). No source-level branch exists.

Args: alpha: uniform, mu: uniform, q: uniform, l: uniform. `x` is R7 and receives no accumulation.

Depends on: gmm_beta

Tests: V1 max rel err 3.53814e-10 (D3 K2), 1.88161e-10 (D4 K3) | V2 max abs err 8.88178e-16 (D3 K2), 1.33227e-15 (D4 K3) | V3 ok (both cases); 1965/1965 assertions passed.
- Hand-chosen points: an exact tie (all rows identical, so every `beta[k]` and every `alpha[k]` is equal) is in V2/V3 only.
- A near-tie (alpha gaps of 0.01, roughly 1000h) is in V1 and V2/V3.
- `check_stale.py` reports "registry OK" with no stale entries, transitive or otherwise; only the other five gradbench functions are listed as PENDING.

Status: review

Judgement calls:
1. **Array arguments to the composite call.** The canonical form `ad<T> u = g(a.v, b.v, c);` assumes scalar arguments, but `gmm_beta` takes arrays. I read `a.v` for an array as a plain-`T` array of values: four R7 local arrays filled from `.v` before the `beta` loop. They have no reverse-sweep statements, just like `constexpr int L`. The reviewer should confirm this is an acceptable reading of the composite-call form. If it isn't, DESIGN §4 needs a note on array-argument composites.
2. **Zero initialisers are mirrored.** `adj(bsum[0]) = T(0);` and `adj(asum[0]) = T(0);` appear in the reverse sweep, following the `gmm_beta_adj` precedent (reviewer note "T(0) init mirrored per precedent").
3. **Loop storage size.** The max loop runs k = 1..K-1 and writes `bmax[k]` from `bmax[k-1]`, so `bmax` and `amax` have size K rather than the canonical `s[N+1]` layout. Each element is still assigned once, and the reverse loop runs k = K-1..1.
4. **Placement of the exact tie point.** The log-likelihood is smooth at a max tie, because the derivative through `bmax`/`amax` cancels. I still kept the exact-tie point out of V1, following the kink rule in §9.