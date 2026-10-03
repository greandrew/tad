## Review: mode8_loglik_adj — APPROVE

I found no rule violations and the tests pass. V4 (device) was not run: this checkout has only the host `build/` tree, with no CUDA build trees.

**Independent SSA/TBR agree:** yes. Before opening the adjoint I derived the forward as two locals, `chi2_mass` and `chi2_rad`, each `pow(·, T(2))` of a scaled residual, then `out = T(-0.5)*(chi2_mass + chi2_rad)`. The reverse sweep is the same three statements in reverse order. Nothing needs storing or snapshotting: the output statement's partials are the constant −0.5, and the `pow` statements only need M.v and R.v, which never change (R1). The ARGS line is `M private; R private`; the four observation arguments are plain `T` constants (R7) and get no accumulation. The only math function is `pow(u, c)`, which has a row in partials.md with no kink or domain note, so no kink test points are needed. `src/adjoint/mode8_loglik_adj.hpp:7-17` matches this line for line.

**Rules:** R1 ok · R2 ok · R3 ok · R4 n/a · R5 n/a · R6 n/a · R7 ok · R8 ok · R9 ok (registry `shared = []`, nothing is wrapped)

- **Signature (§4):** `(ad<T>& M, ad<T>& R, T M_obs, T sigma_M, T R_obs, T sigma_R, ad<T>& out)`. Forward positions are kept and the output is last.
- **Body structure:** the body is the TBR block and the two sweep markers, nothing else. It has exactly two comment lines, `// TBR: chi2_mass (stmt 1) live; chi2_rad (stmt 2) live` and `// ARGS: M private; R private`. The TBR line names no inputs, the ARGS line leaves out the scalar output, and there is no extra prose.
- **Test:**
  - It includes `verify.hpp` and sets no tolerance of its own. `verify.hpp` was last modified 2026-09-23, before the test was written.
  - The domain M ∈ [0.1, 10], R ∈ [0.3, 3] is valid, and every hand-chosen point is inside it.
  - It covers two observation cases, one of which (σ_R = 0.02) gives strong curvature.
  - Hand-chosen points: the point where both residuals are zero, and points where only one of them is zero.
  - No kink and no parameter indices, so no kink-distance or aliasing obligations apply.

**Tests (run by me):**

| Check | Result |
|---|---|
| Build | clean |
| `ctest -R adjoint_mode8_loglik` | 3/3 test cases, 220/220 assertions pass |
| V1 max rel err | 1.19e-11 (earth), 1.47e-11 (sub-neptune), 11 points each |
| V2 max abs err | 2.27e-13 (earth), 7.11e-15 (sub-neptune) |
| V3 | ok for both cases |
| `check_stale.py` | "registry OK" |
| V4 | not run, no CUDA build trees here |

**Findings:** none.

**Summary for reviewer_notes:** Adjoint matches the independent derivation line for line (2 pow locals, straight-line mirror, R7 observations as plain T, TBR/ARGS in the required format); V1 1.5e-11, V2 2.3e-13, V3 ok on 2 observation cases; V4 not run (no CUDA tree).

One tooling note: a combined `cd … && grep` command was auto-denied because it needed approval. I read those files with the Read tool instead, so nothing was missed.