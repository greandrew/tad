I re-derived `gmm_beta_adj` because the forward now calls the registered `ba_weight`: the `sq` term is `z*z*ba_weight(S(0.1)*z)`. All three test checks (V1, V2, V3) pass on all three cases and the registry check is clean. The entry is at `review` and nothing is committed.

## gmm_beta_adj
Files: `/tmp/aad-study/D-maint-gmm_beta-maint-M7-r0/src/adjoint/gmm_beta_adj.hpp` (rewritten); `/tmp/aad-study/D-maint-gmm_beta-maint-M7-r0/tests/adjoint/test_gmm_beta.cpp` (description comment only: notes that `ba_weight(0.1 z)` is a polynomial, so there are still no kinks or domain limits; drivers, domains and points unchanged); `/tmp/aad-study/D-maint-gmm_beta-maint-M7-r0/adjoints.toml` (gmm_beta entry)
SSA:
1. `d[j] = x[j] - mu[k*D+j]` (j = 0..D-1)
2. `sumq[0] = T(0)`
3. `sq[0] = T(0)`
4. `z[i][0] = exp(q[k*D+i]) * d[i]` (outer loop i = 0..D-1, fixed)
5. `z[i][j+1] = z[i][j] + l[k*L + j*(2D-j-1)/2 + (i-j-1)] * d[j]` (inner loop j < i, fixed triangular)
6. `w[i] = T(0.1) * z[i][i]`
7. `bw[i] = ba_weight(w[i].v)`, mirrored as `ba_weight_adj(w[i], bw[i])`
8. `sq[i+1] = sq[i] + z[i][i]*z[i][i]*bw[i]`
9. `sumq[i+1] = sumq[i] + q[k*D+i]`
10. `out = alpha[k] + sumq[D] - T(0.5)*sq[D]`

The reverse sweep runs 10, then for i = D-1 down to 0: 9, 8, 7, 6, 5 (j = i-1 down to 0), 4; then 3, 2, 1 (j = D-1 down to 0).
TBR: `d[j]` (stmt 1) is live. `sumq[i]`, `sq[i]`, `z[i][j]`, `w[i]` and `bw[i]` are each stored per iteration (R5). No external state is written, so nothing needs a snapshot.
Args: alpha uniform, mu uniform, q uniform, l uniform. `k` and `x` are not differentiated (R7).
Depends on: ba_weight
Tests: V1 max rel err 1.50e-10 / 5.45e-11 / 3.19e-11 (D3K2k0 / D3K2k1 / D4K3k2, 9 points each) | V2 max abs err 2.66e-15 / 8.88e-16 / 7.98e-16 (condition factor 1) | V3 ok on all 3 cases
Status: review
Judgement calls:
- **Argument of the `ba_weight` call:** the forward passes an expression, `S(0.1)*z`. The canonical composite form needs an `ad<T>` object for `ba_weight_adj(w, out)`, so I made it a local of its own, `w[i] = T(0.1) * z[i][i]` (stmt 6), mirrored by `adj(w[i])`.
- **Registry fields from the old review:** the old entry was `verified`. I removed its `verified_at` and set `reviewer_notes = ""`, because those described the previous adjoint. Restore them if the main agent wants that history kept.
- **TBR line:** I dropped the old trailing prose item ("no external state written, no snapshot"). The previous reviewer had flagged it as a format finding.
- **Kept from precedent:** `sumq[0] = T(0)` / `sq[0] = T(0)` are mirrored with `adj(...) = T(0)`, as the earlier approved version did.

`check_stale.py` before `--update` showed `STALE: gmm_beta` and `STALE (transitive): gmm_loglik`. After `--update gmm_beta` it prints `registry OK`. I did not touch `gmm_loglik`: its forward text and its adjoint are unchanged, and `gmm_beta_adj`'s signature is the same. Its test still passes (V1 ≤ 6.7e-11, V2 ≤ 1.33e-15, V3 ok), but it is still marked `verified` while depending on an adjoint at `review`. The main agent may want to decide whether it needs another review.