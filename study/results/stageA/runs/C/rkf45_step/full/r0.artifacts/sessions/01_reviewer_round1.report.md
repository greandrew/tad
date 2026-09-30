## Review: rkf45_step_adj — APPROVE

I'm approving this adjoint. There is one format finding in the TBR comment line, which doesn't block approval.

**Independent SSA/TBR agree:** yes. I wrote my SSA and liveness conclusions from the forward function before opening the adjoint, and there are no differences in substance.
- **SSA chain:** `g0 = +rho_guess`, then for each stage k = 2…7: the `ytk`/`tsk` locals, the `hydro_rhs` call, the recorded bool `bk = magrathea_finite(rhok.v)`, and `gk` taking one of the two value copies. After that come `y1` (assigned once), the stage-7 call, `err` computed from `.v`, and `out = +g7`.
- **Liveness:** every partial needs only inputs and single-assignment locals. Nothing is overwritten, so nothing needs a snapshot.
- **ARGS:** every argument is private and the registry lists no shared arguments. `dir`, `phase`, `err` and the return value are correctly left off the ARGS line.
- **Math functions:** none are used directly, so no partials.md rows are needed. The callee `hydro_rhs` is already verified.
- **Signature:** matches DESIGN.md §4. `err` is a plain `T (&)[3]` because it isn't differentiated, and the return value is the trailing `ad<T>& out`.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 ok · R6 n/a · R7 ok · R8 ok · R9 ok
- **R3:** the reverse sweep is an exact mirror, with identical expression text in lines 122–154. The loops over three independent elements run backwards, and each `hydro_rhs(…)` becomes `hydro_rhs_adj(x, y, Mtot, guess, dir, phase, k, rho)` at the mirrored position, with the same guess local as the forward call.
- **R4:** b2…b7 are recorded from `.v` and reused in the reverse sweep.
- **R8:** the grep hits are only loop headers or plain-`T` assignments (`k2[i] = k2_v[i]`, `yt2_v[i] = yt2[i].v`); none copies an `ad<T>` object.
- **R9:** no `atomic`, `__shfl`, `__sync`, `#if` or `aad::shared` tokens appear.
- **Plain-T value views:** these pass arrays into the forward `hydro_rhs` call and follow the verified `gmm_loglik_adj` precedent.

**Tests** (after a full rebuild, run with `ctest -R adjoint_rkf45_step -V`):
- **V1** passes in all 10 cases: 5 phases (0, 1, 2, 5, 6) × both `dir` arms, 9–10 points each, 7 outputs. The largest relative error is 9.03e-10.
- **V2** passes; the largest absolute error is 7.1e-15, with condition factor 1.
- **V3** is ok in all 10 cases.
- **Overall:** 13888 of 13888 assertions pass, and `check_stale.py` reports the registry OK.

The test includes `verify.hpp` and sets no tolerance of its own. Its domain respects h > 0 and every stage time staying below Mtot. It has hand points for the callee's internal switches: `rho_guess = -1` in V1, and `0.5` exactly in V2/V3 only. The else arms of b2…b7 only run on a failed density, where every output is NaN, so no test can compare them; I checked those arms textually instead. No aliasing case is needed because no indices are parameters. Phases 3 and 4 aren't exercised, but this layer doesn't depend on the phase and `hydro_rhs` covers all 7, so that doesn't block.

**Findings:**
1. **Format finding** in `src/adjoint/rkf45_step_adj.hpp:25` (normative TBR format). The TBR line should list only locals and external state. It currently also has:
   - items for the output slots `y1[i]`, `dydt_out[i]` and `err[i]`;
   - a closing item, "no external state updated, no snapshot", that names nothing;
   - descriptive notes inside items, such as "values recomputed identically by hydro_rhs_adj" and "written once, read by stmt 24, never updated, no snapshot".

   **Fix:** delete those three output items and the closing item, and cut each remaining item to `<local> (stmt k) live`, `recorded once (R4)` or `plain-T value views (R7)`.

2. **Note, not a violation:** the output `y1[i]` is read after it is written, at line 112 (`y1[i].v`) and line 124 (passed as input to `hydro_rhs_adj`). The skill's snapshot wording ("appears on a RHS only inside its snapshot") could be read literally as forbidding this. But DESIGN.md R6 only covers state updated in place, and `y1` is a pure output assigned once, exactly as the forward reads it. The reverse order is correct: `hydro_rhs_adj` adds into `y1.a` before `adj(y1[i])` consumes it, and V1/V2 confirm this path. The skill text could say explicitly that a pure output read after its single write is not external state under R6.

**Summary for reviewer_notes:** Exact mirror of rkf45_step (6 finiteness guards recorded in b2..b7, hydro_rhs_adj at mirrored positions, plain-T value views for array args, err from .v with no reverse); V1/V2/V3 pass on phases 0,1,2,5,6 × both dir arms; one format finding: TBR line lists output slots and a closing item that names nothing.