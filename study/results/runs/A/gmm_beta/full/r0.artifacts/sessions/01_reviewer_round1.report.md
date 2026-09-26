## Review: gmm_beta_adj — APPROVE

**Independent SSA/TBR agree:** yes. Before reading the adjoint I worked out the same SSA:
- `d[j] = x[j] - mu[kD+j]`.
- A per-row z chain: `z[i][0] = exp(q)·d[i]`, then `z[i][j+1] = z[i][j] + l[…]·d[j]`.
- `sq[i+1]` and `sumq[i+1]` stored per iteration, then `out = alpha[k] + sumq[D] - T(0.5)*sq[D]`.

Nothing is written externally, so no snapshots are needed. alpha, mu, q and l are uniform; k and x are R7. The only math function is `exp`, which has no kink or domain note, so no special test points are needed. The adjoint's TBR and ARGS lines match all of this. The ARGS line lists alpha, mu, q, l as uniform in signature order and correctly leaves out `out`. It matches the registry's `shared = []`.

**Rules:** R1 ok · R2 ok · R3 ok · R4 n/a · R5 ok · R6 n/a · R7 ok · R8 ok · R9 ok
- **R1:** each `z[i][j]` for j ≤ i is assigned once. The upper triangle is declared but never used.
- **R3:** each iteration mirrors sumq → sq → reversed inner j loop → `z[i][0]`. Then `sq[0]` → `sumq[0]` → reversed d loop. The expression text is identical in both sweeps.
- **R5:** D is a template parameter. The inner trip count `i` depends only on the outer loop index, not on data, and it is mirrored as `j = i-1 … 0`.
- **R7:** `T(0)` and `T(0.5)` are written as literals and x is `const T(&)[D]`. The initialisation `sq[0] = T(0)` ↔ `adj(sq[0]) = T(0)` follows the verified precedent `ns0[i] = T(0)` in sf_substeps_adj.hpp:42/79.
- **R8:** no bare `ad<T>` appears on any right-hand side.
- **R9:** no `atomic`, `__shfl`, `__sync` or `#if` tokens, and no `aad::shared` (correct, since `shared` is empty).
- **Signature:** matches DESIGN §4: `int k`, ad arrays in place, `const T x[D]`, then a trailing `ad<T>& out`.

**Tests (run by me):** `ctest -R adjoint_gmm_beta`: 3/3 test cases and 2403/2403 assertions pass.
- **V1:** max relative error 4.1e-10, 1.2e-10 and 1.5e-10 for D3K2k0, D3K2k1 and D4K3k2 (9 points each).
- **V2:** max absolute error 8.9e-16 for all three cases.
- **V3:** ok for all three cases.

The test includes `verify.hpp` and sets no tolerance of its own. The domains are fine (q in [-1, 1] keeps `exp` at O(1)). It has a hand-chosen point where d = 0, and it checks both k = 0 and k = K-1, so the other rows are confirmed to receive exactly zero. No branches or kinks exist, and nothing is written, so an aliasing case is not needed.

**Not checked:**
- **Combined build-and-test command denied.** Its shell operators needed approval that nobody could give in this session. I re-ran the build and the test as two separate plain commands, and both succeeded.
- **`verify.hpp` not confirmed byte-for-byte.** A command with `ls`, `head` and `grep` was also denied. I had no pristine copy to compare against. The test only includes it and does not override anything.

**Findings:**
1. **Format finding** at `src/adjoint/gmm_beta_adj.hpp:10` (TBR block format, DESIGN §9 / aad-semantics "TBR block"). The last item, "no external state written, no snapshot", is prose rather than a local or an external-state item. Fix: delete that item so the line ends at `z[i][j] stored per iteration (R5)`. This does not by itself cause a rejection.

**Summary for reviewer_notes:** Independent SSA/TBR agree; R1–R9 ok (triangular inner loop mirrored, `T(0)` init mirrored per precedent); V1 ≤4.1e-10, V2 ≤8.9e-16, V3 ok on 3 cases; one TBR-line format finding (trailing prose item at line 10).