## Review: gmm_beta_adj — APPROVE

**Independent SSA/TBR agree: yes.** Before opening the adjoint, I worked out the forward's single-assignment form myself:
- `d[j] = x[j] - mu[kD+j]`, with `sumq[0]` and `sq[0]` starting at `T(0)`.
- For each row i, the inner loop builds `z[i][0] = exp(q[kD+i])*d[i]` and `z[i][j+1] = z[i][j] + l[…]*d[j]` for j < i.
- `b[i] = (z[i][i].v > T(0))`, then `sq[i+1]` takes either `z*z` or `T(0.5)*z*z`.
- `sumq[i+1] = sumq[i] + q[kD+i]`, and `out = alpha[k] + sumq[D] - T(0.5)*sq[D]`.

Liveness and arguments:
- **Stored values:** `d[j]` is live. `z[i][j]`, `sq[i]` and `sumq[i]` are stored per iteration. `b[i]` is recorded per iteration. Nothing external is written, so no snapshot is needed.
- **Arguments:** `alpha`, `mu`, `q` and `l` are uniform (every data point reads them). `k` and `x` are not differentiated (R7). The registry lists no shared arguments.
- **Math:** only `exp`, which has no kink in `partials.md`. The one kink comes from the source-level `if` at `z_i = 0`, where the second derivative jumps but the value and first derivative are continuous.

The adjoint matches all of this, including the TBR and ARGS lines (`alpha`, `mu`, `q`, `l` uniform, which also matches the verified `gmm_loglik_adj`).

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 ok · R6 n/a · R7 ok · R8 ok · R9 ok
- **R1:** every `z[i][j]` (j ≤ i), `sq` and `sumq` element and `d[j]` is assigned once, inputs are never assigned, and `out` is assigned once.
- **R3:** within each row the order is reversed exactly (`sumq` → `sq` → `z[i][i…1]` → `z[i][0]`), then `sq[0]`, `sumq[0]`, then the `d` loop reversed. The expression text is identical, and the reverse sweep reuses the same `b[i]`.
- **R4:** `b[i]` is computed from `.v` and never re-evaluated.
- **R5:** all loops have `D` as a template-parameter trip count and run backwards in the reverse sweep, with no exit test.
- **R7:** `T(0)` and `T(0.5)`; `k` stays `int` and `x` is `const T (&)[D]`.
- **R8:** every hit of the `= [a-z_]*;` / `= [a-z_]*\[` grep is the start of a binary expression, not a bare copy.
- **R9:** no `atomic`, `__shfl`, `__sync`, `#if` or `aad::shared` tokens, which is correct because the `shared` list is empty.
- **Structure and format:** the body is exactly the TBR block, the forward sweep and the reverse sweep. The signature keeps the forward's order (`k`, `alpha`, `mu`, `q`, `l`, `x`) with a trailing `out`. The TBR/ARGS block is exactly two lines, lists no inputs, and leaves `out` off the ARGS line.

**Tests (as run by me):**
- **Test file:** it includes `verify.hpp` and states no tolerances of its own. The function has no domain constraints, and `k` varies across cases (0, K−1, and 2 with D = 4).
- **Branch coverage:** one hand point puts every row in the `z > 0` arm and another puts every row in the `else` arm, both with |z| ≥ 0.32, far more than 10h from the kink. The `z = 0` point is used only for V2/V3, which is correct.
- **Aliasing:** not needed, because nothing external is written.
- **V1:** max relative error 3.6e-11 / 6.6e-11 / 3.3e-11 (10 points per case).
- **V2:** max absolute error 3.6e-15 / 8.9e-16 / 4.4e-16 (condition factor 1).
- **V3:** ok in all 3 cases. 2852 of 2852 assertions passed.
- **Dependent check:** `adjoint_gmm_loglik`, which calls `gmm_beta_adj`, still passes, and `tools/check_stale.py` reports "registry OK".
- **Not run:** V4 device tests (no CUDA tree was used).

**Findings: none.** Two non-blocking notes on the test:
1. `tests/adjoint/test_gmm_beta.cpp:83`: the `neg_arm` point puts `mu[k*D+2]` at 1.55, outside the declared domain of [−1.5, 1.5]. This is harmless because the function has no constraint there.
2. No hand point mixes the two arms across rows. The 8 random points cover that, and the all-positive and all-negative points already pin down each arm's partial.

I could not check that `verify.hpp` is byte-for-byte unmodified: no reference copy or git history is available, and a search for one was blocked. The harness ran its fixed constants (8 random points, built-in tolerances).

**Summary for reviewer_notes:** Independent SSA/TBR agree; R1–R9 ok (per-iteration z/sq/sumq storage, branch recorded in b[i] from .v and mirrored, all four parameter arrays uniform, no shared); V1 ≤6.6e-11, V2 ≤3.6e-15, V3 ok on 3 cases with all-positive and all-negative hand points and z=0 in V2/V3; gmm_loglik still passes, registry OK.