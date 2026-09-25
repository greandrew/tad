## gmm_beta_adj
Files: written `/tmp/aad-study/A-gmm_beta-full-r2/src/adjoint/gmm_beta_adj.hpp` and `/tmp/aad-study/A-gmm_beta-full-r2/tests/adjoint/test_gmm_beta.cpp`; changed `/tmp/aad-study/A-gmm_beta-full-r2/adjoints.toml` (status `pending` → `review`, hash recorded by `--update`)
SSA:
1. `d[j] = x[j] - mu[k*D + j]`, j = 0..D-1
2. `sumq[0] = T(0)`
3. `sq[0] = T(0)`
4. `z[i][0] = aad::exp(q[k*D + i]) * d[i]`, i = 0..D-1
5. `z[i][j+1] = z[i][j] + l[k*L + j*(2*D - j - 1)/2 + (i - j - 1)] * d[j]`, j = 0..i-1
6. `sq[i+1] = sq[i] + z[i][i] * z[i][i]`
7. `sumq[i+1] = sumq[i] + q[k*D + i]`
8. `beta = alpha[k] + sumq[D] - T(0.5) * sq[D]`

TBR: `d[j]` (stmt 1) stays live because each element is assigned once. `sumq[i]` and `sq[i]` are stored per iteration (R5). `z[i][j]` is stored per iteration of the nested loop (R5). No external state is written, so no snapshots were needed. `k`, `x`, `L` and the index arithmetic are R7 (not differentiated).
Args: alpha: uniform, mu: uniform, q: uniform, l: uniform. `x` is R7 data and gets no accumulation; `beta` is the scalar return, so it is not listed.
Depends on: none
Tests: V1 max rel err 1.18026e-10 | V2 max abs err 1.77636e-15 | V3 ok
- These are the worst values over 3 configurations (3 doctest cases, 2670 assertions, all passed).
- D=3 K=2 k=0: V1 1.18e-10, V2 1.33e-15, V3 ok.
- D=3 K=2 k=1: V1 5.15e-11, V2 8.88e-16, V3 ok.
- D=4 K=3 k=1: V1 1.17e-10, V2 1.78e-15, V3 ok.

Status: review. `check_stale.py` says "registry OK" and reports no `STALE (transitive)` dependents. `gmm_loglik`, which depends on `gmm_beta`, is still `pending`.
Judgement calls:
- **Inner loop bound.** The inner loop runs `j < i`, so its trip count depends on the outer index and the template `D`, not on data. I treated that as a fixed trip count under R5. The reverse loop is `for (int j = i - 1; j >= 0; --j)`.
- **Storage for `z`.** The loop-carried `z` is stored as a full `ad<T> z[D][D]`; only the lower triangle `j ≤ i` is used. That is D² locals, about 262 KB of `ad<double>` at GradBench's D=128. A flat triangular array would halve that, but I kept the 2D form because it mirrors the loops directly.
- **Argument classes.** `alpha`, `mu`, `q` and `l` are classed uniform because they are model parameters that every data-point thread reads (as `gmm_loglik` uses them), so `shared = []`. Within one call only row `k` is read and accumulated.
- **Test layout.**
  - The scalar-return drivers take a flat argument list, so the test flattens the four arrays in signature order.
  - `k` and `x` are fixed per configuration, since `x` has no adjoint and a finite difference in it would fail V1.
  - Rows other than `k` are included, so V1 also checks that they get a zero adjoint.
  - The adjoint wrapper copies `ad<double>` structs in and out of the arrays. This is test code only, as in `test_ring_fractions.cpp`.
- **Test points.**
  - The function has no kinks, so the hand-chosen points appear in both the V1 and V2/V3 lists.
  - Point 1 sets mu row k equal to `x`, so every `z` is zero.
  - Point 2 sets q row k to zero (unit diagonal).