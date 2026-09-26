## gmm_beta_adj
Files: written `/tmp/aad-study/A-gmm_beta-full-r0/src/adjoint/gmm_beta_adj.hpp`, `/tmp/aad-study/A-gmm_beta-full-r0/tests/adjoint/test_gmm_beta.cpp`; changed `/tmp/aad-study/A-gmm_beta-full-r0/adjoints.toml` (gmm_beta entry: `status = "review"`, hash recorded with `--update`)
SSA:
1. `d[j] = x[j] - mu[k*D + j]`, for j = 0..D-1
2. `sumq[0] = T(0)`
3. `sq[0] = T(0)`
For i = 0..D-1:
4. `z[i][0] = aad::exp(q[k*D + i]) * d[i]`
5. `z[i][j+1] = z[i][j] + l[k*L + j*(2*D - j - 1)/2 + (i - j - 1)] * d[j]`, for j = 0..i-1
6. `sq[i+1] = sq[i] + z[i][i] * z[i][i]`
7. `sumq[i+1] = sumq[i] + q[k*D + i]`
Then:
8. `out = alpha[k] + sumq[D] - T(0.5) * sq[D]`

The reverse sweep is this list mirrored: stmt 8, then i = D-1..0 (7, 6, 5 with j = i-1..0, 4), then 3, 2, then 1 with j = D-1..0.
TBR: `d[j]` (stmt 1) stays live. `sumq[i]`, `sq[i]` and `z[i][j]` are stored per iteration (R5). No external state is written, so no snapshots are needed. The block is two lines in the normative format.
Args: alpha: uniform, mu: uniform, q: uniform, l: uniform. `k` (int) and `x` (data, `const T (&)[D]`) are R7 and receive no accumulation, so they are not listed. `shared = []`.
Depends on: none
Tests: V1 max rel err 4.14e-10 (D3 K2 k0), 1.20e-10 (D3 K2 k1), 1.50e-10 (D4 K3 k2) | V2 max abs err 8.88e-16 (all three cases) | V3 ok (all three cases); 2403/2403 assertions. The full suite passes 12/12 and `check_stale.py` prints "registry OK" with no stale entries, transitive or direct. `gmm_loglik`, which depends on this function, is still `pending`.
Status: review
Judgement calls:
- **Inner loop bound.** The inner loop runs `j < i`, so its trip count is the outer index rather than a constexpr or template value. It does not depend on data and the total over the outer loop is the constexpr L. I kept it as a nested loop with `z[D][D]` storage, and the reverse sweep uses the same bounds backwards (`j = i-1..0`). I did not flatten it into a single loop of length L.
- **`constexpr int L`.** It is written as the first forward-sweep statement, exactly as in the forward function. It is an R7 int constant, so it has no mirror.
- **Uniform, not private.** alpha, mu, q and l are the GMM parameters, and every data point reads them (`gmm_loglik` runs one thread per point). So they are uniform, not private, and not shared-scattered.
- **Test layout.** The array arguments are flattened into the scalar-return `spec<N>` drivers, following the `ring_fractions` test. `k` and `x` are fixed per case so the drivers only perturb the differentiated arguments. There are three cases (D3/K2 with k=0 and k=1; D4/K3 with k=2). Each case has one hand-chosen point where mu row k equals x, so d = 0, used for V1 and V2/V3. The function has no branches or kinks, and it has only one index parameter and no in-place update, so there is no aliasing case.

Nothing has been committed.