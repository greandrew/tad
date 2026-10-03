## Review: gmm_beta_adj — APPROVE

**Independent SSA/TBR agree:** yes. I worked out the expected structure from the forward function before opening the adjoint, and the adjoint matches it:
- `d[j] = x[j] − mu[kD+j]`
- `sumq[0..D]` and `sq[0..D]` start at `T(0)` and are stored per iteration.
- `z[i][0] = exp(q[kD+i])·d[i]` and `z[i][j+1] = z[i][j] + l[kL + j(2D−j−1)/2 + (i−j−1)]·d[j]`, stored per iteration.
- `t = T(0.1)·sumq[D]·sumq[D]` and `out = alpha[k] + sumq[D] + t − T(0.5)·sq[D]`.
- The partials need `d[j]`, `z[i][j]` and `sumq[D]`. `q` stays live because inputs are never assigned. Nothing external is written, so no snapshots are needed.
- `k` and `x` keep their forward types (`int`, `const T(&)[D]`) because they are not differentiated.
- All four parameter arrays are classed as uniform, which matches `gmm_loglik`. The registry's `shared` list is empty.
- `exp` is the only math function. Its row in partials.md uses the cached value and has no kink or domain note.

**Rules:** R1 ok R2 ok R3 ok R4 n/a R5 ok R6 n/a R7 ok R8 ok R9 ok
- **Body:** after the two comment lines (`// TBR:`, `// ARGS:`) there are only the two sweep markers and their statements.
- **Mirror (R3):** the reverse sweep repeats the forward expressions word for word in reverse order: `out`, `t`, then the outer loop running `D−1…0` (`sumq`, `sq`, the inner loop `i−1…0`, `z[i][0]`), then `sq[0]` and `sumq[0]`, then the `d` loop in reverse.
- **Loops (R5):** every trip count is a compile-time constant, and the triangular inner loop is mirrored in reverse.
- **No object copies or device code (R8/R9):** I searched for bare `ad<T>` copies and for `atomic`, `__shfl`, `__sync` and `#if`. Every match was a real arithmetic expression, and none of the forbidden tokens appear. `aad::shared` is not used, which is correct since the `shared` list is empty.
- **Signature:** template order `<int D, int K, class T>`, argument order and the trailing `ad<T>& out` all follow DESIGN §4.
- **TBR/ARGS lines:** two lines only. The TBR line names locals only. The ARGS line lists alpha, mu, q, l in signature order and leaves out `x` and `out`. No format issues.

**Tests (run by me):** the build was clean and `adjoint_gmm_beta` passed all 2403 assertions. `check_stale.py` reports the registry OK.
- **V1** (finite differences, 9 points per case): max relative error 3.5e-11 for D3 K2 k0, 6.3e-11 for D3 K2 k1, 4.5e-11 for D4 K3 k2.
- **V2** (dot-product): max absolute error 7.1e-15, 8.9e-16 and 1.2e-15 for the same three cases, all with condition factor 1.
- **V3** (contract): ok for all three cases.
- **The test itself:** it includes `verify.hpp`, which was last modified before the test was written, and sets no tolerance of its own. The input ranges are reasonable: q in [−1, 1] keeps `exp(q)` around 1, and the function has no kinks, branches or domain limits.
- **Coverage:** the cases include k = 0 and k = K−1, and a D=4 case so the inner loop runs three deep. There is also a hand-chosen point where `mu` row k equals `x`, which makes `d` and `z` zero. Every array element is a test argument, so V1 and V2 also confirm that rows other than k get exactly zero. No aliasing case is needed because the function writes no external state.

**Findings:** none.

**Summary for reviewer_notes:** Independent SSA/TBR agree; R1–R9 ok (exact mirror, per-iteration d/z/sq/sumq storage, triangular inner loop reversed, k/x not differentiated, all four parameter arrays uniform, no shared); V1 ≤6.3e-11, V2 ≤7.1e-15, V3 ok on 3 cases (D3K2 k0/k1, D4K3 k2), plus a d=0 point.