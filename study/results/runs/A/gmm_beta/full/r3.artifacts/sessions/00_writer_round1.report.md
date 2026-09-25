## gmm_beta_adj
The adjoint is written and passes V1, V2 and V3 in three configurations. It is registered at `review` (not `verified`), and nothing is committed.

Files:
- written: `/tmp/aad-study/A-gmm_beta-full-r3/src/adjoint/gmm_beta_adj.hpp`
- written: `/tmp/aad-study/A-gmm_beta-full-r3/tests/adjoint/test_gmm_beta.cpp`
- changed: `/tmp/aad-study/A-gmm_beta-full-r3/adjoints.toml` (entry `gmm_beta`: `status = "review"`, hash recorded by `--update`)

SSA:
1. `d[j] = x[j] - mu[k*D + j]`, for j = 0..D-1
2. `sumq[0] = T(0)`
3. `sq[0] = T(0)`
4. `z[i][0] = aad::exp(q[k*D + i]) * d[i]`, for i = 0..D-1
5. `z[i][j+1] = z[i][j] + l[k*L + j*(2*D - j - 1)/2 + (i - j - 1)] * d[j]`, for j = 0..i-1
6. `sq[i+1] = sq[i] + z[i][i] * z[i][i]`
7. `sumq[i+1] = sumq[i] + q[k*D + i]`
8. `beta = alpha[k] + sumq[D] - T(0.5) * sq[D]`

The reverse sweep runs 8, then i = D-1..0 { 7, 6, 5 for j = i-1..0, 4 }, then 3, 2, then 1 for j = D-1..0. `L` is a `constexpr int` (R7).

TBR:
- `d[j]` (stmt 1) is stored per element; statements 4 and 5 read it, and it stays live.
- `sumq[i]` and `sq[i]` are stored per iteration (R5).
- `z[i][j]` is stored per iteration (R5), and `z[i][i]` is still live for stmt 6.
- The function writes no external state, so no snapshots are needed.
- There are no source branches, so there are no recorded bools.

Args: alpha: uniform, mu: uniform, q: uniform, l: uniform. `k` (int) and `x` (data) are R7 and get no accumulation. The return output `beta` is not listed.

Depends on: none. Registry has `depends_on = []` and `shared = []`.

Tests (from `ctest -R adjoint_gmm_beta -V`; 9/9 cases, 2871/2871 assertions):
- D2 K3 k1: V1 max rel err 9.87455e-11 | V2 max abs err 8.88178e-16 | V3 ok
- D3 K2 k0: V1 max rel err 1.09386e-10 | V2 max abs err 2.22045e-15 | V3 ok
- D4 K3 k2: V1 max rel err 5.59195e-10 | V2 max abs err 1.77636e-15 | V3 ok

`check_stale.py`: registry OK. There are no `STALE (transitive)` dependents. `gmm_loglik`, which depends on `gmm_beta`, is still `pending` and can be derived next.

Status: review

Judgement calls:
1. **Argument class.** `alpha`, `mu`, `q` and `l` are classified *uniform*, not *shared-scattered*. They are GMM parameters that every data-point thread reads, not an in-place grid. So they are not wrapped in `aad::shared` in the adjoint body, and the kernel wrapper has to reduce thread-private copies of whole arrays (K + 2KD + KL values).
2. **Inner loop bound.** The inner loop runs `j < i`, bounded by the outer loop index rather than directly by `constexpr` or a template parameter. The whole loop nest is still fixed by the template `D` and does not depend on data, so I mirrored it as `for (int j = i - 1; j >= 0; --j)`.
3. **Storage for `z`.** `z` is declared `ad<T> z[D][D]` and only the lower triangle (j <= i) is used. The upper-triangle elements are never assigned or read.
4. **Test flattening.** The scalar drivers need flat argument lists, so the test packs and unpacks the arrays in lambdas. This follows the `test_ring_fractions.cpp` precedent, with `ad<double>` struct copies in test code only.
   - `k` and `x` are R7 and so cannot be harness arguments. Each case fixes them instead: three configurations cover the first, middle and last row, and `x_j` comes from a fixed formula.
   - There is no `j == k` aliasing case, because nothing is written in place.
   - There are no kinks, so the three hand-chosen points appear in both the V1 and V2/V3 lists: identity factor, data on the mean, and a domain corner.