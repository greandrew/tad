I fixed both reviewer findings, V1, V2 and V3 pass in all three test configurations, and the entry is back at `status = "review"`.

## gmm_beta_adj
Files: rewrote `/tmp/aad-study/A-gmm_beta-full-r2/src/adjoint/gmm_beta_adj.hpp`; changed the `gmm_beta` entry in `/tmp/aad-study/A-gmm_beta-full-r2/adjoints.toml` (status `failed` → `review`, `reviewer_notes` cleared, hash refreshed with `--update`). `/tmp/aad-study/A-gmm_beta-full-r2/tests/adjoint/test_gmm_beta.cpp` is unchanged: the function is smooth, and it already covers D3K2 with k=0 and k=1, D4K3 with k=1, and the d == 0 and q == 0 points.
SSA:
1. `d[j] = x[j] - mu[k*D+j]` (j = 0..D-1)
2. `z[i][0] = exp(q[k*D+i]) * d[i]` (i = 0..D-1)
3. `z[i][j+1] = z[i][j] + l[k*L + j*(2D-j-1)/2 + (i-j-1)] * d[j]` (j = 0..i-1)
4. `sq[0] = z[0][0] * z[0][0]`
5. `sumq[0] = +q[k*D]`
6. `sq[i] = sq[i-1] + z[i][i] * z[i][i]` (i = 1..D-1)
7. `sumq[i] = sumq[i-1] + q[k*D+i]` (i = 1..D-1)
8. `beta = alpha[k] + sumq[D-1] - T(0.5) * sq[D-1]`

The reverse sweep runs 8, then the loop over 7/6 for i = D-1..1, then 5, 4, then 3/2 (i and j both reversed), then 1.
TBR: `// TBR: d[j] (stmt 1) live; z[i][j] stored per iteration of the nested loop (R5); sq[i] stored per iteration (R5); sumq[i] stored per iteration (R5)`. Nothing outside the function is written, so no snapshots are needed.
Args: alpha: uniform, mu: uniform, q: uniform, l: uniform (k and x are not differentiated, R7; the return output `beta` is not listed)
Depends on: none
Tests: V1 max rel err 1.18026e-10 (D3K2k0), 5.14599e-11 (D3K2k1), 1.16839e-10 (D4K3k1) | V2 max abs err 1.33227e-15, 8.88178e-16, 1.77636e-15 | V3 ok (all three)
Status: review
Judgement calls:
- **Finding 1 (R7):** I used the reviewer's layout. All rows of `z` are computed in a first loop. The sums now start from the first term (`sq[0] = z[0][0]*z[0][0]`, `sumq[0] = +q[k*D]`) and run for i = 1..D-1, with the arrays sized `[D]`. As a result no `ad<T>` holds a constant, and no `adj(...) = T(0)` remains. Values are bitwise the same as the forward, because `0 + a == a` exactly.
- **Finding 2 (TBR format):** the TBR line now lists only locals, with no prose items.
- **Statement order:** moving the `z` computation ahead of the sums changes the order of independent statements compared with the source. Any SSA form that follows the reviewer's fix needs this.
- **Unused elements in `z[D][D]`:** only `z[i][0..i]` are ever assigned or read. The elements above the diagonal are declared but never touched, so they are unused storage rather than an `ad<T>` that holds a value and then throws its adjoint away. The previous review accepted this layout.
- **Triangular inner loop:** its trip count is the outer index i, which the reviewer accepted under R5.

`check_stale.py` reports "registry OK" and no STALE (transitive) dependents. `gmm_loglik`, which depends on `gmm_beta`, is still `pending`. Nothing committed.