## Review: rkf45_hnew_adj — APPROVE

I approve this adjoint: it breaks no rule, and V1, V2 and V3 all pass when I build and run them.

**Independent SSA/TBR agree:** yes, no differences. I worked this out from the forward alone before opening the adjoint:
- **Statements:** `D0–D2 = eps_rel*abs(y_i) + T(1e-15)`, then `r0–r2 = abs(err_i)/abs(D_i)`, then `rmax = max(max(max(T(DBL_MIN), r0), r1), r2)`.
- **Branches:** two bools recorded from `rmax.v` (`> 1.1` and `< 0.5`). They are mutually exclusive, so the adjoint's `if / else if / else` over bools recorded up front matches the forward's two early returns.
- **Liveness:** every value a partial needs is an unchanged single-assignment local. Nothing needs to be stored or snapshotted.
- **Arguments:** `h`, `y` and `err` are private; `eps_rel` is a plain non-differentiated value (R7) and gets no adjoint.
- **Math functions:** `abs`, `max` (including the constant-left form), `min`, `pow(u, c)`, `/` and `*` all have rows in `partials.md`. `pow` is only ever called on `rmax > 0`.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 n/a · R6 n/a · R7 ok · R8 ok · R9 ok
- **R1:** `aad::ad<T> r;` is declared once before the branch and assigned exactly once in each branch that uses it; the plain branch never reads it. The default constructor zeroes the adjoint (`T a{}`), so nothing stale is carried in.
- **R3:** the reverse sweep reverses the forward order exactly: branch, `rmax`, `r2`, `r1`, `r0`, `D2`, `D1`, `D0`. Inside each branch, `out` comes before `r`, and every expression's text is identical to its forward line.
- **R7:** constants are written as `T(...)` literals or local `constexpr` values.
- **R8:** no bare `ad<T>` on any right-hand side; `out = +h` is the correct value copy.
- **R9:** no atomics, warp intrinsics or `#if`. The registry's `shared` list is empty and nothing is wrapped in `aad::shared`.
- **Signature and header:** the signature maps correctly: `h, y[3], err[3]` by reference, `eps_rel` as plain `T` in its original position, and a trailing `out`. The TBR and ARGS lines are one line each. ARGS lists `h`, `y`, `err` in order, leaves out the return output, and leaves out the R7 `eps_rel` as other adjoints in the repo do.

**Tests (my run, `ctest -R adjoint_rkf45_hnew -V`):** 1536 of 1536 assertions pass.
- **V1** (finite differences), max relative error per case: shrink 1.1e-9, shrink capped 1.4e-12, keep 0, grow 2.3e-10, grow capped 3.6e-11, grow near the absolute-tolerance floor 7.7e-10.
- **V2** (dot product) passes every point against its scaled tolerance. The largest absolute errors (0.0625 and 9.5e-7) come from cases where the gradients are around 1/D ≈ 1e15, so they are small relative to the scale.
- **V3** (seed, call, reseed) is ok in all 6 cases.
- **Harness and domains:** the test includes `verify.hpp` and sets no tolerance of its own. Each random domain stays inside one regime, at least 10% from the 1.1 and 0.5 thresholds.
- **Kink coverage in V1:** the hand-chosen points sit 8–18% either side of the `max(r, 0.2)` kink (rmax ≈ 1845.28) and the `min(r, 5)` kink (rmax ≈ 3.40e-5). They also cover negative `y` and `err`.
- **Points exactly on kinks** are checked by V2/V3 only: both thresholds, ties between the `r_i`, `y = 0`, `err = 0`, and `rmax = DBL_MIN`.
- **Not needed:** the `max(·, 1)` in the grow branch can never bind (it would need rmax ≥ 0.531, above the 0.5 threshold), and there are no index parameters, so no aliasing case is required.

**Findings:** none.

**Summary for reviewer_notes:** Exact mirror of the forward (recorded if/else-if/else from rmax.v, straight-line SSA, no storage needed); TBR/ARGS correct; V1/V2/V3 pass across all 6 regimes, with V1 points either side of the max(r,0.2) and min(r,5) kinks and V2/V3 on every threshold, tie and abs kink.