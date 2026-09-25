## Review: gmm_loglik_adj — APPROVE

**Independent SSA/TBR agree:** yes, with no substantive differences. I worked out the SSA before opening the adjoint:
- `beta[k]` comes from a composite call to `gmm_beta` on values.
- The two running maxima and the two running sums carry state between loop iterations, so each needs a per-iteration array (`bmax[K]`, `amax[K]`, `bsum[K+1]`, `asum[K+1]`).
- `out` is assigned once.
- Nothing outside the function is written, so nothing needs a snapshot. `x` is data (R7) and stays `const T (&)[D]`.
- `alpha`, `mu`, `q` and `l` are read by every data point, so they are uniform. None are shared-scattered, which matches the registry's empty `shared` list.
- Math used: `exp`, `log` and `max` all have rows in `partials.md`. `log` always gets a sum of at least 1, so its domain is safe. `max` breaks ties towards the first argument, and the logsumexp as a whole is smooth through a tie.

The adjoint's `// TBR:` and `// ARGS:` lines match these conclusions and follow the format: two lines, only locals on the TBR line, and on the ARGS line `alpha uniform; mu uniform; q uniform; l uniform` in signature order with no `out`.

**Rules:** R1 ok · R2 ok · R3 ok · R4 n/a · R5 ok · R6 n/a · R7 ok · R8 ok · R9 ok
- **Structure:** the body is the TBR block, `// ---- forward sweep ----`, then `// ---- reverse sweep ----`, and nothing else.
- **R3 (mirror):** the reverse sweep matches the forward sweep exactly:
  - `out` first.
  - The sum loop reversed, with `asum` before `bsum`.
  - `asum[0]` and `bsum[0]` mirrored with the `T(0)` initialisation (following the `gmm_beta` precedent).
  - The max loop reversed, from `K-1` down to `1`, with `amax` before `bmax`.
  - `amax[0]` and `bmax[0]` as `+x`.
  - The `gmm_beta_adj` loop reversed, with arguments in the same order as the forward call.
- **R8 (no object copies):** grepping for `= [a-z_]*;` and `= [a-z_]*\[` only finds `.v` reads into plain `T` value arrays and whole expressions. There are no bare `ad<T>` copies.
- **R9 (device primitives):** grepping for `atomic`, `__shfl`, `__sync`, `#if` and `shared` finds nothing.
- **Signature (DESIGN §4):** matches, and the constant is written `T(0.5 * D * 1.8378770664093453)`.

**Tests (run by me):**
- **V1 (finite difference):** max relative error 3.5e-10 (D3 K2), 1.9e-10 (D4 K3), 8.4e-11 (D2 K1).
- **V2 (dot product):** max absolute error ≤ 1.3e-15.
- **V3 (contract):** ok on all 3 cases.
- The callee `adjoint_gmm_beta` also passes.
- The test includes `verify.hpp` and sets no tolerance of its own. I could not confirm `verify.hpp` is unmodified, because this directory is not a git repository.
- The input domains have no constraints to break. The tie points (all rows identical) are used in V2/V3, and V1 has points 1e-3 (about 165h) either side of the tie. No index is a parameter, so no aliasing case is needed.

**Findings:** nothing blocks approval.
1. Minor note on the test (`tests/adjoint/test_gmm_loglik.cpp:20-21, 90`). For D4 K3, the `identical_rows(-1e-3)` V1 point leaves rows 0 and 2 exactly tied for the maximum. That breaks the comment's claim of "~165h off the tie on each side". It is not a V1 violation: the logsumexp is smooth through a `max` tie, since the adjoint of `bmax` cancels to zero, so the finite difference is still valid. Suggested fix: offset row 2 as well, or correct the comment.
2. I skipped `python3 tools/check_stale.py` and the device (V4) run. Bash is limited to building and running tests here, and there is no GPU tree.

**Summary for reviewer_notes:** Independent SSA/TBR agree; R1–R9 ok (composite gmm_beta via plain-T value arrays, per-iteration max/sum storage, T(0) init mirrored); V1 ≤3.5e-10, V2 ≤1.3e-15, V3 ok on 3 cases (D3K2, D4K3, D2K1); minor test note: the D4K3 −1e-3 V1 point leaves rows 0 and 2 exactly tied, harmless because logsumexp is smooth.