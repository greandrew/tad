## Review: shot_residual_adj — APPROVE

I'm approving it: every rule passes, and V1, V2 and V3 all pass when I ran them myself. Two things I could not check, both because a Bash call outside build/test was denied: that `tests/adjoint/verify.hpp` is unmodified (there is no git history, so I had nothing to compare it against), and a grep for `eos_dP_adj`'s signature (I read the file instead).

**Independent SSA/TBR agree:** yes. My SSA and TBR conclusions from the forward alone match the adjoint:
- **Versions:** Mfit has 2 versions. The inside-out state has a core output, the joins `s1` and `s2`, then `*_f`. The outside-in state has `*0`, the joins `so1`, `so2` and `so3`, then `*_f`. `ho` has 3 versions. Each `integrate_layer` call has its own output array.
- **Branches:** every early `return` is a recorded `ok*` guard computed from `.v`. Each skipped layer is a `+x` value-copy join.
- **Plain values:** the `ctl` grid points (Mpr*, Tpr*, Mn*, Pn*, Tn*), the phase ids and `skipped` are plain `T`/`int`. `abs` appears only in predicates and is evaluated on `.v`.
- **Storage:** there is no external state to snapshot and no loop that needs storage, so there is no `<deque>`.
- **Argument classes:** all private; `shared = []`, and there is no `aad::shared` anywhere.
- **Math functions:** abs, min, cbrt and pow(u,c) all have rows in partials.md. The kinks I found are covered by test points: the fitting-mass windows, the layer-skip branches, done_o, both extrapolations and the simplex faces.
- **Differences:** none. `rho1` is used only by a finiteness test, so its `eos_density_adj` call receives a zero seed. That is a faithful mirror and harmless.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 ok (only constant-index `k<4` copies, reversed) · R6 n/a · R7 ok · R8 ok (the only grep hits are `oc[k] = oc_v[k]`, which copies a plain `T` into an `ad<T>`) · R9 ok (no device primitives, no `#if`, no `shared`)
- **Signature:** `(Rp, Pc, Tc, M, fc, fm, T Tsurf, T P0, T ode_tol, ad<T> (&F)[3])` is in forward order and marked `AAD_HOST`.
- **Composite calls:** argument order matches the callee `_adj` signatures I read (`integrate_layer_adj`, `eos_density_adj`, `eos_dP_adj`).
- **Body layout:** exactly the TBR and ARGS lines, then the forward sweep, then the reverse sweep.
- **TBR/ARGS format:** exactly two lines. TBR names locals only, no inputs or outputs. ARGS reads `Rp; Pc; Tc; M; fc; fm; F private` in signature order.

**Tests (run by me, `ctest -R adjoint_shot_residual -V`, 421 s):**

| Check | three-layer spec | water world spec |
|---|---|---|
| V1 max rel err | 1.43e-7 (11 points × 3 outputs) | 2.53e-7 (8 points) |
| V2 max abs err | 7.33e-11 (condition factor 31.7) | 4.4e-15 (factor 1) |
| V3 | ok | ok |

- The "paths" and "failure" cases also pass: 5/5 test cases, 1119 assertions.
- `check_stale.py` reports "registry OK".
- **V1 points:** the hand points at fc=0.2 (moved fitting mass, and the skipped-mantle arm with fm=4e-4) sit ≥10h from every threshold. The water-world domain keeps d within ±(1e-4 − 10h).
- **Domain:** respects 0 < fc and fm ≤ 1−fc.
- **Aliasing:** n/a, because no index is a parameter.
- **Tolerances:** the test states none of its own. The `|F|<0.1` check is a path sanity check, not a derivative tolerance.

**Findings (none reject):**
1. `tests/adjoint/test_shot_residual.cpp:43-48` (documentation): the comment groups the Pc/5 and Rp/1.9 extrapolation points as "V2/V3 only (kinks)" but doesn't say why they skip V1. The real reason is that the forward deliberately does not differentiate the `ctl` previous grid point used in the corrections, so a finite difference disagrees by design. Fix: state that reason in the comment.
2. `src/adjoint/shot_residual_adj.hpp:413,436,462,500,519,531` (note, not a violation): the plain `ctl` arrays (`cc`, `cm`, `cw`, `cow`, `com`, `coc`) are written again by `integrate_layer_adj` in the reverse sweep. They get the same recomputed values, and the composite-call form implies it. No fix needed.

**Summary for reviewer_notes:** Independent SSA/TBR agree; R1–R9 ok, guard-chain early exits and layer joins mirror exactly; V1 ≤2.5e-7, V2 ≤7.3e-11 (cond 31.7), V3 ok on three-layer and water-world specs, failure exits push nothing; test comment should say why the extrapolation points are V2/V3 only.