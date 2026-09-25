## gmm_beta_adj
Files: written `/tmp/aad-study/A-gmm_beta-full-r1/src/adjoint/gmm_beta_adj.hpp` and `/tmp/aad-study/A-gmm_beta-full-r1/tests/adjoint/test_gmm_beta.cpp`; changed `/tmp/aad-study/A-gmm_beta-full-r1/adjoints.toml` (gmm_beta entry: `pending` to `review`, hash set with `--update`)
SSA:
1. `d[j] = x[j] - mu[k*D + j]` for j in [0,D) (independent elements, no carried state)
2. `sumq[0] = T(0)`
3. `sq[0] = T(0)`
4. for i in [0,D):
   - 4a. `z[i][0] = aad::exp(q[k*D + i]) * d[i]`
   - 4b. for j in [0,i): `z[i][j+1] = z[i][j] + l[k*L + j*(2*D - j - 1)/2 + (i - j - 1)] * d[j]`
   - 4c. `sq[i+1] = sq[i] + z[i][i] * z[i][i]`
   - 4d. `sumq[i+1] = sumq[i] + q[k*D + i]`
5. `beta = alpha[k] + sumq[D] - T(0.5) * sq[D]`

   `L` (`constexpr int`), `k` and `x` are R7 and are not mirrored. The reverse sweep is 5, then i = D-1 down to 0 (4d, 4c, 4b with j reversed, 4a), then 3, 2, then 1 with j reversed.
TBR: `d[j]` is one local per element and stays live. `sumq[i]` and `sq[i]` are stored per outer iteration (R5). `z[i][j]` is stored per outer and inner iteration (R5). No external state is written, so no snapshot is needed.
Args: alpha: uniform, mu: uniform, q: uniform, l: uniform (k is an R7 index; x is R7 data; the scalar output beta is not listed)
Depends on: none
Tests: V1 max rel err 1.90227e-10 (k=0, 10 points) / 6.14198e-10 (k=K-1, 10 points) | V2 max abs err 7.10543e-15 (k=0) / 7.10543e-15 (k=K-1) | V3 ok (k=0) / ok (k=K-1). All 6 test cases and 1280 assertions pass; all 10 `adjoint_` tests pass. `check_stale.py`: registry OK, no STALE (transitive) dependents; `gmm_loglik` is still PENDING.
Status: review
Judgement calls:
- **Array inputs.** The four parameter arrays are const pure-input arrays. DESIGN §4 only spells out the array-parameter contract for output and in-out slots. I applied the pure-input contract to each element and passed them as `ad<T> (&)[N]` in place. No element is ever assigned.
- **`x` signature.** `x` is documented as R7 data, so it keeps its forward type `const T (&x)[D]` and gets no adjoint.
- **Uniform, not shared-scattered.** `gmm_loglik` calls `gmm_beta` for every k, with one thread per data point. So every thread reads the same parameter arrays, like a calibration parameter, and the kernel wrapper has to reduce them. If a future kernel runs one thread per (point, k) pair, uniform still fits: the elements are read by many threads and are never scattered writes.
- **Inner loop count.** The inner loop runs `i` times, where `i` is the outer index. That count is fixed by the template `D` and does not depend on data, so I treated it as meeting R5. The reverse loop runs `j = i-1 … 0`. The storage is `ad<T> z[D][D]`, of which only `j <= i` is used.
- **Accumulators start as `ad<T>`.** `sumq[0]` and `sq[0]` are `ad<T>` array elements set to `T(0)`, and their mirrors `adj(...) = T(0)` consume their adjoint. Loop storage has to be all `ad<T>`, so R7's "no dead-adjoint ad<T>" does not strictly apply here. This follows the `sf_substeps` pattern `ns0[i] = T(0)`.
- **Test harness wrapper.** The test flattens the four arrays into 20 harness arguments (D=3, K=2) using struct wrappers, as `test_ring_fractions.cpp` does. `x` is fixed test data. Two specs cover k=0 and k=K-1. There is no aliasing case because k is the only index parameter and no two index expressions can refer to the same element. V1 also checks that the other row's parameters get a zero adjoint. There are no branches or kinks, so the hand-chosen points are just all-zero and a domain corner.