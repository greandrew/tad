## Review: integrate_layer_adj — APPROVE

**Independent SSA/TBR agree: yes.** Before opening the adjoint I worked out the analysis myself:
- **Arguments:** all private, since the function is host-only and `shared = []`. Differentiated: m0, y0[3], h0, rho0, m_end, Mtot. Not differentiated (R7): P_stop, ode_tol, dir, layer, phase0. `out[4]` is output slots; `ctl` is `T(&)[4]`.
- **Loop storage:**
  - The outer while loop and the phase-change halving loop are host-only: `std::deque`, with counts `n` and `nd[k]` recorded.
  - The boundary Newton loop is bounded by `nb_max = 8`, with `nN[k]` recorded.
  - Everything carried between iterations is stored per iteration.
- **What is not differentiated:** h after the first step (it comes from `hn`, `dm`, or halving a value), and pM/pP/pT, which only feed `ctl`.
- **Math functions:** arithmetic, `abs` (values only, in the Newton exit test) and `min`/`max` (the differentiated clamp of s to [0,1]).
- **Composite calls:** evolve_step, hydro_rhs, rkf45_step and eos_density are all `verified`. rkf45_hnew, find_phase and finite run on values only.
- **External state:** none is updated in place, so no snapshots are needed.

The adjoint matches all of this.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 ok · R6 n/a · R7 ok · R8 ok · R9 ok
- **R3:** I checked the mirror statement by statement.
  - Outer loop: init, the retry path, the `bnp` and `bfd` failure exits, the bok block, then `evolve_step_adj`.
  - Halving loop: the `bh`, `bz`, `bf`, `bgd`, `bso` and `bnf` arms, with `hydro_rhs_adj` and `rkf45_step_adj` at the mirrored positions.
  - Crossing step: the `bfb` and `bbr` arms, the Newton loop run `nN-1 … 0` with no exit test, and the `bcut` merge.
  - Loops within each statement run in reverse. Expression text is identical in both sweeps.
- **R8:** the grep hits are all plain-T value views or `.v` reads going into `ad<T>` or T. There are no `ad<T>` object copies.
- **R9:** no `atomic`, `__shfl`, `__sync` or `#if` in the body; nothing is wrapped in `aad::shared`, and nothing should be.
- **Signature:** the order matches the forward (DESIGN §4). R7 parameters keep their position; `out` and `ctl` come last.

**Tests (run by me after a full rebuild of the Release tree):**
- V1 max relative error, per case: 7.1e-8, 3.0e-7, 1.9e-7, 8.3e-7, 2.8e-10, 7.9e-11.
- V2 max absolute error ≤ 1.8e-12 (core hcp→liquid); the other cases are ≤ 1.5e-15.
- V3 ok on all 6 cases. doctest: 3727 of 3727 assertions passed.
- `verify.hpp` is included and the test sets no tolerance of its own. This isn't a git repo, so I couldn't diff `verify.hpp`; its timestamp is older than the test's.
- Domains respect the constraints (h0 > 0, positive states). Both `dir` values, every coefficient arm of the boundary (q = 6/5/4/else, both `line1` arms), the halving loop, the chord and the Newton loop are all covered. No aliasing case is needed, because no index is a parameter.

**Findings:**
1. **Format finding, src/adjoint/integrate_layer_adj.hpp:79 (TBR line).**
   - It lists arguments: `out[i] pure output slots … written once, never read; ctl[i] non-differentiated outputs`. The TBR line should name locals and external state only.
   - Its last item, `no external state updated, no snapshot`, names nothing.
   - Several items carry prose such as `values recomputed identically by evolve_step_adj`.
   - **Fix:** remove the `out` and `ctl` items and the closing item, and cut each item down to `<names> stored per iteration (R5)` or `… recorded (R4)`.
   - This does not reject on its own.
2. **Test coverage, tests/adjoint/test_integrate_layer.cpp:40–41.** No test point runs these branches:
   - the badfunc retry (`brt`), which carries a differentiated path (`gx[k+1] = +gxe[k]`) that is never executed;
   - a crossing whose ends don't bracket the boundary (`bx && !bbr`);
   - the failure exits (`bnp`, `bf`, `bnf` → NaN outputs);
   - the clamped arm of `min(max(s − gs/slope, 0), 1)`, which is the kink noted for min/max in partials.md.

   I read each of these arms and they mirror the forward correctly. The test states the gaps openly. **Fix:** add V2/V3 points for the retry if one can be reached, for example a very large h0 near the surface. Add a V3-only point for a find_phase = −1 failure, for example by crossing the Si melting curve. Otherwise, record why each branch cannot be reached. I could not confirm reachability, because I only use Bash to build and run tests.
3. **Forward-design note (not an adjoint defect).** When the chord already meets the tolerance (`nN = 0`), the boundary position's derivative is the derivative of the chord, not the implicit-function derivative. The adjoint reproduces this exactly, and V2 confirms it.

**Summary for reviewer_notes:** Host-only layer-loop adjoint is an exact mirror (deque storage for the outer and halving loops with n and nd[k] recorded, bounded Newton loop with nN[k], every branch recorded, composite _adj calls at mirrored positions, step control on values); R1–R9 ok; V1 ≤ 8.3e-7, V2 ≤ 1.8e-12, V3 ok on 6 cases. Format finding: the TBR line lists out/ctl and a prose item that names nothing. Retry, non-bracketing, failure and s-clamp branches are not exercised by any test.