## Review: ode_rk4_step_adj — APPROVE

**Independent SSA/TBR agree:** yes. My step-1 SSA matches the adjoint statement for statement; my `y0[i]` is its `yi[i]`. Both treat `y[i]` as in-out slots snapshotted with `+y[i]`, keep stage 0's `k1..k4 = +x[0]` as separate locals, and store `k1..k4[i]`, `ys[i]` and the snapshot per component. The adjoint also keeps the `ys = yi*(1 + 0.1*x[i])` scaling, which is not part of textbook RK4 but is what the forward computes. ARGS `y private; x private` matches my classification, and `h` is R7.

**Rules:** R1 ok · R2 ok · R3 ok · R4 n/a · R5 ok · R6 ok · R7 ok · R8 ok · R9 ok
- **R1, R2:** every local is assigned once, `y[i]` once (lines 26 and 34), and `x` is never assigned. No LHS appears on its own RHS.
- **R3:** the reverse sweep runs the loop `N-1 … 1`, then the stage-0 block in reverse order. Every expression is textually identical to its forward statement (lines 38–51 mirror 21–34).
- **R5:** the loop is fixed by the template parameter `N`, with per-component storage of the loop-carried values.
- **R6:** `y[i]` appears on a RHS only in its snapshot statements (lines 21, 28, 44, 51). In the reverse sweep, `adj(yi[i]) = +y[i]` runs after `adj(y[i])` has consumed the seed.
- **R7:** constants are `T(6)`, `T(2)`, `T(0.5)`, `T(0.1)`, `T(1)`, and `h` is a plain `T`.
- **R8:** every grep hit is a compound expression, not a bare copy; all copies are written `+…`.
- **R9:** no atomic, intrinsic or `#if` tokens. The registry `shared` list is empty and nothing is wrapped.
- **Signature (§4):** `(ad<T>(&y)[N], ad<T>(&x)[N], T h)` keeps the forward's order.
- **Format:** the body is exactly the TBR/ARGS lines plus the two sweep markers. The TBR line is one line of `;`-separated items naming locals only, and the ARGS line is in signature order.
- **Math functions:** only `+ - * /`, so partials.md adds no kink or domain test points.

**Tests (run by me):**

| Check | Result |
|---|---|
| V1 | max rel err 1.01e-14 (10 points, 4 outputs) |
| V2 | max abs err 2.22e-16 (condition factor 1) |
| V3 | ok |
| Overall | 3/3 cases, 490/490 assertions |
| `check_stale.py` | registry OK |
| V4 | not run: no CUDA build tree here |

- The test includes `verify.hpp` and states no tolerance of its own. `verify.hpp` was last modified on 2026-09-27, before this derivation.
- The domain is y ∈ [-1, 1], x ∈ [-2, 2]. The function is a polynomial with no constraints, so this is fine.
- It has two hand-chosen points: the GradBench start state, and all-negative `x` with a nonzero state.
- No aliasing case is needed because no index is a parameter.

**Findings:** none that block approval. One optional note: the test only uses N = 4, so the N = 1 case, where the loop is skipped and `ys` is never used, is not exercised. This breaks no rule and does not affect the verdict.

**Summary for reviewer_notes:** APPROVE: SSA/TBR match an independent derivation; R1–R9 hold (y[i] snapshotted as in-out slots, k1..k4/ys stored per component, the reverse sweep mirrors the forward text exactly); V1 1.0e-14, V2 2.2e-16, V3 ok at N=4 with the GradBench start state and a negative-parameter point; V4 not run (no CUDA tree).

Two of my Bash commands were refused automatically because they needed approval and this session has no way to give it. One used a shell variable and the other chained commands with shell operators. I reran both as simple commands without variables or chaining, so every check above was still carried out. I did not edit any file.