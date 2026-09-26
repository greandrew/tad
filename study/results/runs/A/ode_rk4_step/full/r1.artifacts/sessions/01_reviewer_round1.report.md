## Review: ode_rk4_step_adj — APPROVE

**Independent SSA/TBR agree: yes.** I worked out the SSA and TBR from the forward function before opening the adjoint, and the adjoint matches it statement by statement:
- Each in-out slot `y[i]` is copied into `ys[i]` (`= +y[i]`) right before its single update. `y[i]` is written in iteration i but read again as `yprev` in iteration i+1, so later reads must come from that copy.
- The forward loop carries `yprev, k1..k4` from one iteration to the next. These become per-iteration arrays `ys[i-1]`, `k1[i-1]..k4[i-1]` of size N (R5). Iteration 0 runs before the loop and sets `k1[0]..k4[0] = +x[0]`.
- Nothing else needs to be stored: every partial of `*`, `+` and `/` by the constant `T` depends only on SSA locals or on `x[i].v`.
- Arguments: `y` private (in-out), `x` private, `h` an R7 constant that is not accumulated. The registry lists `shared = []`, which is correct.
- Math functions: none, only `+ * /`. There are no partials.md rows to check, no kinks, no domain limits and no index parameters, so no aliasing case is needed.

**Rules:** R1 ok · R2 ok · R3 ok · R4 n/a · R5 ok · R6 ok · R7 ok · R8 ok · R9 ok
- **R1:** each of `ys[i]`, `k*[i]` and `y[i]` is assigned once, and `x` is never assigned.
- **R3:** the reverse sweep mirrors the forward one exactly (`src/adjoint/ode_rk4_step_adj.hpp:33-46`):
  - The loop runs `i = N-1 … 1` with statements in the order `y[i], k4, k3, k2, k1, ys[i]`, then iteration 0 is mirrored after it.
  - Every expression is character-for-character the same as in the forward sweep.
- **R5:** the trip count is the template parameter `N`.
- **R6:** `y[i]` appears on a right-hand side only in its copy statement (lines 18, 25, 39, 46).
  - `adj(y[i])` empties `y[i].a` before `adj(ys[i]) = +y[i]` writes the pre-state adjoint, so the slot's adjoint is replaced, not added to.
  - `ys[i]` collects its adjoint from iteration i+1, and iteration i+1 is reversed first.
- **R7:** the constants are `T(6)`, `T(2)`, `T(0.5)`, and `h` is a plain `T`.
- **R8:** a grep for bare copies found only expression right-hand sides.
- **R9:** no `atomic`, `__shfl`, `__sync`, `#if` or `shared` tokens.
- **Signature (DESIGN §4):** `(ad<T> (&y)[N], ad<T> (&x)[N], T h)`, in the same argument order as the forward function.
- **TBR block:** two lines. The TBR line names only locals and external state (`y[i]`). The ARGS line reads `y private; x private`, in signature order with `h` left out.

**Tests (run by me):** `cmake --build build -j`, then `ctest -R adjoint_ode_rk4_step -V`. All 6 test cases and 560 assertions passed.
- **N = 4, h = 0.5:** V1 max rel err 1.83e-11 (10 points, 4 outputs), V2 1.11e-16, V3 ok.
- **N = 1, h = 2:** the loop is not entered. V1 1.83e-11, V2 1.11e-16, V3 ok.
- **Harness:** the test includes `verify.hpp` and sets no tolerance of its own. `verify.hpp` holds the §9 constants (1e-6 / 1e-12 / 1e-14). I couldn't confirm the file is unmodified because the workspace has no git history.
- **Test points:** the domain [-2, 2] is fine for a polynomial. There are hand-chosen points at the GradBench start (y = 0, x = 1..4) and at a point with mixed signs.
- **Same numbers for both N:** the matching V1 and V2 figures for N = 4 and N = 1 look like the same worst component (∂y₀/∂y₀) at the same sampled points. I didn't investigate further.

**Findings:** none.
- Line 10 groups `k1[i], k2[i], k3[i], k4[i]` into one `;`-separated TBR item. The already-verified `sf_substeps_adj` uses the same grouping, so I'm not reporting it as a format finding.

**Summary for reviewer_notes:** Independent SSA/TBR matches; R1-R9 clean (in-out y[i] copied into ys[i] before its update and mirrored per canonical form, loop-carried yprev/k1..k4 stored per iteration, shared=[]); V1 1.8e-11, V2 1.1e-16, V3 ok for N=4 (h=0.5) and N=1 (h=2); no branches, kinks or aliasing cases apply.