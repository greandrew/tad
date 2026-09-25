## Review: gmm_beta_adj — APPROVE

**Independent SSA/TBR agree:** yes. My step-1 analysis, done before reading the adjoint, gave the same locals: `d[D]`, `z[D][D]`, `sq[D+1]` and `sumq[D+1]`, the last three stored per iteration (R5). Nothing is written externally, so no snapshots are needed. The only math function is `exp`, which has a row in partials.md and no kink or domain limit. There are no branches. `k` and `x` are R7. alpha, mu, q and l are **uniform**: model parameters that every data-point thread reads. That matches the ARGS line and the registry's empty `shared` list.

**Rules:** R1 ok · R2 ok · R3 ok · R4 n/a · R5 ok · R6 n/a · R7 ok · R8 ok · R9 ok
- **R1/R2:** every local is assigned once, inputs are never assigned, and `beta` is assigned once. No left-hand side appears on its right-hand side.
- **R3:** each reverse statement uses the same expression text as its forward statement. Inside each outer iteration the order is sumq, sq, the inner loop run backwards, then z[i][0]. The outer loop runs backwards, then `sq[0]`, `sumq[0]`, and the `d` loop reversed.
- **R5:** the trip counts are `D` and the outer index `i`. That makes a fixed triangular loop that doesn't depend on data, and the reverse loops mirror it.
- **R7:** `T(0)` and `T(0.5)` are written as `T(...)` literals. `x` stays `const T (&)[D]` and `k` stays `int`.
- **R8:** `alpha[k] + …` is an expression, so there is no bare `ad<T>` copy on any right-hand side.
- **R9:** there are no device primitives or `#if` tokens, and no `aad::shared` wrapping, which is correct because `shared = []`.
- **Signature (§4):** matches: `<int D, int K, class T>`; the differentiated arrays become `ad<T>(&)[N]` in place; R7 arguments keep their position; the trailing output is `ad<T>& beta`.
- **Body markers:** exactly the TBR block, then `// ---- forward sweep ----`, then `// ---- reverse sweep ----`.

**Tests (all run by me):** the test includes `verify.hpp` and sets no tolerance of its own. The harness constants match DESIGN §9 (1e-6, 1e-12, 1e-14).
- **Domain:** valid; the function has no constraints.
- **Kinks:** none, so no kink points are needed.
- **Index cases:** `k` is the only index and nothing is written, so no aliasing case is possible. The test covers both k = 0 and k = K−1.

| Check | k = 0 | k = K−1 |
|---|---|---|
| V1 (max relative error, 10 points) | 1.90e-10 | 6.14e-10 |
| V2 (max absolute error) | 7.1e-15 | 7.1e-15 |
| V3 | ok | ok |

All 6 test cases and 1280 assertions pass. `check_stale.py` reports the registry as OK and `gmm_beta` is not stale. V4 (device) is n/a because no CUDA tree was run.

**Findings:**
1. **src/adjoint/gmm_beta_adj.hpp:11 — TBR line format finding** (does not reject on its own):
   - The last item, `no external state written, no snapshot`, names no local or external state. It is prose beyond the `;`-separated items.
   - The `d[j]` item carries extra prose in its parenthetical.
   - **Fix:** `// TBR: d[j] live; sumq[i] stored per iteration (R5); sq[i] stored per iteration (R5); z[i][j] stored per outer and inner iteration (R5)`.

**Summary for reviewer_notes:** Independent SSA/TBR match; R1–R9 ok; V1 ≤ 6.1e-10, V2 7.1e-15, V3 ok for k=0 and k=K−1; one format finding: extra prose in the TBR line (line 11).