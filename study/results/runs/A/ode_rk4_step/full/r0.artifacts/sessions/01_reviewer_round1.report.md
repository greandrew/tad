## Review: ode_rk4_step_adj — APPROVE

The adjoint is correct and follows the rules. Build, V1, V2 and V3 all pass, and the registry check is clean. One small comment-format issue doesn't block approval.

**Independent SSA/TBR agree: yes.** Before opening the adjoint I worked out the same plan it uses:
- **Snapshot:** each `y[i]` is copied as `ys[i] = +y[i]` before it is overwritten.
- **Per-component storage:** `k1..k4` get one array element per component, so values carried from one loop pass to the next are all kept.
- **Renaming:** `yprev` becomes `ys[i-1]`, which is the value before the step, not the updated `y[i-1]`. The adjoint gets this right at lines 27–30.
- **Math functions:** there are none, only `+ * /` with constants. So no `partials.md` rows are involved, there are no kinks or branches, and there are no index parameters (so no aliasing case is needed).
- **ARGS:** `y private; x private`; `h` is a plain constant (R7) and is correctly left out. The registry's `shared = []` matches, and `bench/gradbench/aad/ode.cpp:45` passes one problem's own `x`, so "private" is right.
- **One small difference:** my TBR analysis finds `k4[i]` is never needed in the reverse sweep (its coefficient is a constant), but it still has to be stored for SSA/R5. So "stored" in the TBR line is accurate.

**Rules:** R1 ok · R2 ok · R3 ok · R4 n/a · R5 ok · R6 ok · R7 ok · R8 ok · R9 ok
- **R1:** each `ys[i]` and `k*[i]` is assigned once, each `y[i]` is written once (lines 24 and 31), and `x` is never assigned.
- **R2:** no left-hand side appears on its own right-hand side.
- **R3:** stage 0 is followed by the forward loop; the reverse is the loop from `N-1` down to 1, then stage 0 in reverse. The expression text is identical in both sweeps, and each `ys[i]` / `k*[i]` has collected every contribution before it is used.
- **R5:** the trip count is the template parameter `N` and the index is `int`.
- **R6:** `y[i]` appears on a right-hand side only in its snapshot (lines 19/26, mirrored at 40/47).
- **R7:** the constants are `T(6)`, `T(2)` and `T(0.5)`, and `h` is a plain `T`.
- **R8:** the grep for bare `ad<T>` copies on a right-hand side found nothing.
- **R9:** no `atomic`, `__shfl`, `__sync`, `#if` or `shared` tokens.
- **Signature and structure:** the signature `(ad<T>(&y)[N], ad<T>(&x)[N], T h)` follows DESIGN.md §4. The function body is exactly the TBR block plus the two marker sections.

**Tests (run by me):**

| Check | Result |
|---|---|
| Build | passes |
| V1 max rel err | 1.83e-11 (10 points, 4 outputs) |
| V2 max abs err | 4.44e-16 |
| V3 | ok |
| `check_stale.py` | registry OK |

The test includes an unmodified `verify.hpp`: its file date is 2026-09-23, before this derivation, and its tolerances match DESIGN.md §9. The test sets no tolerance of its own. Its domain (y in [-1, 1], x in [-2, 2]) is fine for a polynomial. There are hand-chosen points for the GradBench start state and for negative parameters. V4 was not run: this entry has no device test, and the CUDA trees weren't part of this review.

**Findings:**
1. **Format finding, doesn't block approval** — `src/adjoint/ode_rk4_step_adj.hpp:11`. The TBR line puts four locals in one comma-joined item (`k1[i], k2[i], k3[i], k4[i] stored per component (R5)`), but the format asks for one `;`-separated item per local. The last item (`y[i] in-out slots, read only in their snapshot and written once`) is extra wording that repeats the `ys[i]` item. **Fix:** `// TBR: ys[i] snapshot of y[i] before its update (R6), stored per component (R5); k1[i] stored per component (R5); k2[i] stored per component (R5); k3[i] stored per component (R5); k4[i] stored per component (R5)`.
2. **Optional test suggestion, not a rule violation** — `tests/adjoint/test_ode_rk4_step.cpp:18`. Only `N = 4` is tested. Adding `N = 1` would cover the case where the loop body never runs.

**Summary for reviewer_notes:** SSA/TBR match an independent derivation, R1–R9 clean, V1 1.8e-11 / V2 4.4e-16 / V3 ok; minor TBR format finding (k1..k4 grouped into one item, repeated y[i] item).