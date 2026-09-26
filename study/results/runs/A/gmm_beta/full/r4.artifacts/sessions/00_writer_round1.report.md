## gmm_beta_adj
Files: written `/tmp/aad-study/A-gmm_beta-full-r4/src/adjoint/gmm_beta_adj.hpp` and `/tmp/aad-study/A-gmm_beta-full-r4/tests/adjoint/test_gmm_beta.cpp`; changed `/tmp/aad-study/A-gmm_beta-full-r4/adjoints.toml` (gmm_beta: `pending` → `review`, hash recorded with `--update`)

SSA (`L = D(D-1)/2` is a `constexpr int`, R7; `r(i,j) = k*L + j*(2D-j-1)/2 + (i-j-1)`):
1. `d[j] = x[j] - mu[k*D+j]`, j = 0..D-1 (independent elements)
2. `sumq[0] = T(0)`
3. `sq[0] = T(0)`
4. for i = 0..D-1: `z[i][0] = exp(q[k*D+i]) * d[i]`
5. for j = 0..i-1: `z[i][j+1] = z[i][j] + l[r(i,j)] * d[j]`
6. `sq[i+1] = sq[i] + z[i][i]*z[i][i]`
7. `sumq[i+1] = sumq[i] + q[k*D+i]`
8. `out = alpha[k] + sumq[D] - T(0.5)*sq[D]`

The reverse sweep is the exact mirror: loops run backwards, the inner loop goes j = i-1..0, and there are no hand-written adjoint statements.

TBR: `d[j]` (stmt 1) is live, one local per element. `sumq[i]` and `sq[i]` are stored per iteration (R5). `z[i][j]` is stored per iteration of both loops (R5). No external state is written (every array argument is read-only), so nothing needs a snapshot. There are no branches, so no recorded bools.

Args: alpha: uniform, mu: uniform, q: uniform, l: uniform (`k` and `x` are R7 and receive no accumulation; `shared = []`)

Depends on: none

Tests: V1 max rel err 6.19557e-11 (D2 K1 k0), 2.07171e-10 (D3 K2 k1), 6.14198e-10 (D4 K3 k0), 6.14198e-10 (D4 K3 k2) | V2 max abs err 2.22045e-16, 1.33227e-15, 1.06581e-14, 4.44089e-16 | V3 ok (all four cases). The doctest run had 3 test cases and 3640 assertions, all passed. The full `adjoint_` suite passes (10/10). `check_stale.py` says "registry OK": no STALE or STALE (transitive) entries, and `gmm_loglik` is still PENDING.

Status: review

Judgement calls:
1. **Array inputs in the signature.** The forward's `const S (&a)[N]` inputs become non-const `aad::ad<T> (&a)[N]` in the same position so their adjoints can accumulate. §4 only spells out arrays that are outputs or in-out; these are pure inputs, never assigned (R1). The data point `x` keeps its forward form as `const T (&x)[D]` (R7).
2. **Parameters classed as uniform.** `alpha`, `mu`, `q` and `l` are the mixture parameters, which every data-point thread reads, so they are uniform rather than shared-scattered and `shared` stays `[]`. If a kernel ever assigns one thread per (point, component) and scatters into rows, this needs revisiting.
3. **Storage layout.** `z` is stored as `ad<T> z[D][D]`, of which only the lower triangle `z[i][0..i]` is used. The constant `constexpr int L` is the first statement of the forward sweep and has no mirror, because it is not differentiated.
4. **Test design.**
   - `k` and `x` are not differentiated, so each test case fixes them and flattens the four arrays into one scalar argument list, in the same way as `test_ring_fractions.cpp`.
   - There are four cases (D2 K1 k0, D3 K2 k1, D4 K3 k0, D4 K3 k2). Rows other than `k` are included, so V1 also checks that their gradients are zero.
   - There are no kinks. Two hand-chosen points per case, "centred" (`mu` row k = x) and "extreme" (every parameter at a domain corner), go in both the V1 and the V2/V3 lists.
   - `k` is the only index parameter, so there is no aliasing case to test.
5. **Not in scope.** `gmm_loglik`, the pending dependent, calls `gmm_beta` on `S` arrays. Its forward sweep will need value arrays built from the `ad<T>` arrays, which is for that derivation to settle.