## gmm_beta_adj
Files: `/tmp/aad-study/D-maint-gmm_beta-maint-M5-r0/src/adjoint/gmm_beta_adj.hpp` (rewritten); `/tmp/aad-study/D-maint-gmm_beta-maint-M5-r0/adjoints.toml` (gmm_beta entry: status, hash). I left `/tmp/aad-study/D-maint-gmm_beta-maint-M5-r0/tests/adjoint/test_gmm_beta.cpp` unchanged because it still fits: the signature is the same, the function is smooth everywhere, and the new `w` stays O(1) on the existing domain.
SSA:
1. `d[j] = x[j] - mu[k*D+j]` (j = 0…D-1)
2. `sumq[0] = T(0)`
3. `sq[0] = T(0)`
4. `w[0] = T(1)`
5. `z[i][0] = aad::exp(q[k*D+i]) * d[i]` (i = 0…D-1)
6. `z[i][j+1] = z[i][j] + l[k*L + j*(2D-j-1)/2 + (i-j-1)] * d[j]` (j = 0…i-1)
7. `sq[i+1] = sq[i] + w[i] * z[i][i] * z[i][i]`
8. `w[i+1] = T(0.9) * w[i] + T(0.01) * d[i]`
9. `sumq[i+1] = sumq[i] + q[k*D+i]`
10. `out = alpha[k] + sumq[D] - T(0.5) * sq[D]`

All loops are fixed (`D` template parameter, inner loop runs up to `i`). The reverse sweep runs 10, then for i = D-1…0 the order 9, 8, 7, 6 (j = i-1…0), 5, then 4, 3, 2, then 1 (j = D-1…0).
TBR: d[j] (stmt 1) live; z[i][j] stored per iteration (R5); sq[i] stored per iteration (R5); w[i] stored per iteration (R5); sumq[i] stored per iteration (R5). The function writes no external state, so nothing needs a snapshot (R6 n/a). Stmt 7 reads `w[i]` and `z[i][i]`; both are distinct SSA elements, still unmodified when the reverse sweep reaches them.
Args: alpha: uniform, mu: uniform, q: uniform, l: uniform. `k` and `x` are R7, and `out` is the scalar return.
Depends on: none
Tests: V1 max rel err 3.73e-11 / 5.71e-11 / 4.76e-11 (D3K2k0 / D3K2k1 / D4K3k2, 9 points each) | V2 max abs err 7.11e-15 / 8.88e-16 / 7.49e-16 (condition factor 1) | V3 ok (all 3 cases)
Status: review
Judgement calls:
- Constant initialisers: I wrote the new `w[0] = T(1)` the same way as the existing `T(0)` inits, mirrored as `adj(w[0]) = T(1);`. That consumes the seed through `ref::operator=(T)` and follows the precedent the reviewer accepted earlier.
- I took the stray prose item off the end of the TBR line ("no external state written, no snapshot"), which the earlier review flagged as a format problem. The no-snapshot conclusion is stated here instead.
- I removed the old `verified_at` and `reviewer_notes` from the registry entry, because they described the previous derivation and the entry is now at `review`.
- `gmm_loglik`, which depends on `gmm_beta`, was reported `STALE (transitive)` before `--update`. After `--update gmm_beta`, `check_stale.py` reports "registry OK" (exit 0). The `gmm_loglik` adjoint calls `gmm_beta_adj` with the same signature and still passes (V1 ≤ 1.36e-10, V2 ≤ 1.33e-15, V3 ok). Its forward depends on `gmm_beta`'s changed behaviour, though, so the main agent should decide whether it needs a separate re-review. I did not touch it.

Nothing was committed.