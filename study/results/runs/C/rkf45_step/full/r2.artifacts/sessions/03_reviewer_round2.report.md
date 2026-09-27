## Review: rkf45_step_adj — APPROVE

**Independent SSA/TBR agree:** yes. Before opening the adjoint I derived the same structure. The reassigned guess `g` becomes the SSA chain `g[0..6]`, with a recorded `b_k = magrathea_finite(rho_k.v)` and arms `+rho_k` / `+g[k-1]`. The stage abscissae are locals (`tk2..tk7`), because `hydro_rhs_adj` needs `ad<T>&`. `y1` is a pure output slot that the stage-7 call then reads as an input. `err` is plain `T` from `.v` with no reverse statement. Nothing needs storage or a snapshot: the 3-element loops are over independent elements. ARGS: t, h, y, k1, Mtot, rho_guess, y1, dydt_out are all private. dir and phase are R7, and `shared = []`. The only operations are `+ − *` and `aad::value`, so partials.md has no rows to check. The only branches are the finiteness guards.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 ok · R6 n/a · R7 ok · R8 ok · R9 ok
- **R3:** the reverse sweep is the exact mirror, statement by statement. Each stage runs in the order g-branch, `hydro_rhs_adj`, `adj(tk_k)`, then the yt loop over i = 2…0. The expression text is identical to the forward.
- **R5:** all loops are fixed at 3 iterations, and the reverse loops run 2…0.
- **R8:** the grep hits are expressions, or `kN[i] = kNv[i]` / `dydt_out[i] = dv[i]` where the right-hand side is a plain-`T` value view. None is an `ad<T>` object copy.
- **R9:** no atomic, `__shfl`, `__sync` or `#if` tokens. No argument is wrapped in `aad::shared`, which matches `shared = []`.
- **Signature:** matches §4. Arguments are in forward order, `err` becomes `T (&)[3]`, and the return value becomes the trailing `ad<T>& out`.

**Tests (run by me):** `adjoint_rkf45_step` passes. There are 16 cases: phases 0–6 plus "Fe liquid below P0", each with dir = +1 and −1. There were 29386 assertions and all passed.
- **V1:** max relative error ≤ 6.54e-8 (worst case PPv out), with 11–12 points and 7 outputs per case.
- **V2:** max absolute error ≤ 5.13e-14 (worst case Fe liquid below P0 in), condition factor 1 everywhere.
- **V3:** ok in all 16 cases.
- **Registry:** `check_stale.py` reports "registry OK". The three pending entries (evolve_step, integrate_layer, shot_residual) are unrelated to this function.
- **Test design:**
  - It includes `verify.hpp` and states no tolerance of its own.
  - The domain respects h > 0 and keeps P high enough that every stage stays on the path where the density solve converges.
  - Units are exact powers of two, so V1 and V2 are not dominated by the cgs scale spread.
  - The else arms of b2..b7 only occur when `eos_density` fails, which puts NaN in the stage derivatives and so in `y1` / `dydt_out`. Finite-difference checks can't use such points, and the test says so. The callee's own switches (the guess reset at 0.5, the reset guess −1, below-P0) are covered by V2/V3 points.
  - The aliasing case is n/a because no index is a parameter.
- **Not checked:** I could not confirm that `verify.hpp` is byte-for-byte unmodified, because I don't have access to a reference copy. V4 (device) was not run because no CUDA tree is configured.

**Findings:** Both are format findings. Neither rejects on its own.
1. **src/adjoint/rkf45_step_adj.hpp:25 (TBR format):** the TBR line names output arguments: `y1[i] (stmt 28) output slots…`, `dydt_out[i] (stmt 30) output slots…` and `err[i] (stmt 33) R7 non-differentiated output…`. They are neither locals nor external state. **Fix:** drop these three items. The output slots are already covered by ARGS, and `err` needs no entry.
2. **src/adjoint/rkf45_step_adj.hpp:25 (TBR format):** the last segment, `no external state updated in place, no snapshot`, is prose rather than an item naming a local. **Fix:** delete it.

Note, not a finding: the composite call with array outputs is written as plain-`T` value views plus element-wise `kN[i] = kNv[i]`, mirrored by a single `hydro_rhs_adj` call. That is the array form of `ad<T> u = g(a.v, …)`, and it is consistent with §4 and with the header comment.

**Summary for reviewer_notes:** Exact mirror of rkf45_step: the guess chain g[0..6] uses recorded b2..b7 with +rho/+g[k−1] arms, stage abscissae tk2..tk7 are locals, and hydro_rhs_adj sits at the mirrored positions (y1 is written once, then read by stage 7). V1/V2/V3 pass on 16 cases (7 phases plus below-P0, × both dir), in power-of-two units. Format findings: the TBR line names output slots y1/dydt_out/err and ends with prose.