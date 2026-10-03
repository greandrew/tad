## Review: integrate_layer_adj — APPROVE

**Independent SSA/TBR agree:** yes. Before opening the adjoint I derived the following from the forward:
- **Loops:** the outer pass loop and the halving do-while are host-only, stored in `std::deque` with recorded counts. The Newton loop is bounded, capped at `nb_max`, with a recorded count.
- **Stored per iteration:** m, y, h, rhot, gx, gM, gy, grho and dydt.
- **Plain `T` (R7):** pM/pP/pT, dm, hmax and `size`.
- **Density-guess chain:** the gb chain through the crossing-step `rkf45_step` calls is differentiated; its final value is dead.
- **Arguments:** m0, y0, h0, rho0, m_end and Mtot are private inputs and out is private output slots. P_stop and ode_tol are R7; ctl is a non-differentiated output.
- **Math functions:** `abs`, which appears only on values, and `min`/`max` in the Newton clamp.

The adjoint matches all of this. I checked every recorded branch against the forward and every statement of the reverse sweep against its forward counterpart:
- **Recorded branches:** bd, okA/rt, fpA, pc/bg, hb/rs/fh/fr/bf1/bf2/rj/so/fp2, cr, line1 → cP/c0, fb, br, and the Newton break.
- **Mirrored statements:** the pass, the inner halving iteration, the crossing step, and the Newton loop in the order nN−1…0.
- **Composite calls:** evolve_step, hydro_rhs, rkf45_step and eos_density run on values in the forward sweep, and their `_adj` sit at the mirrored positions. Their outputs are always fresh SSA locals, so no in-out slot passes through a composite call.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 ok (host-only deque + recorded n/nI; Newton bounded, nN) · R6 n/a · R7 ok · R8 ok · R9 ok (no `shared`, which matches the registry's `shared = []`)

**Tests** (after a full rebuild, then `ctest -R adjoint_integrate_layer -V`):
- **V1:** passes on the 6 V1 cases, max rel err 8.9e-7 (Fe liquid→hcp out), 2.9e-7 (Brg→Rwd), ≤ 2e-7 elsewhere.
- **V2:** passes on all 11 cases, max abs err 3.8e-15, condition factor 1 throughout.
- **V3:** ok on all 11 cases; 4577/4577 assertions pass.
- **Registry:** `check_stale.py` reports "registry OK".
- **Test file:** it includes `verify.hpp` and states no tolerance of its own. The domains respect the constraints (h0 > 0, rho0 ≥ 0.5, m_end ≤ Mtot, start inside phase0). There are hand points for m_end < m0 (V1) and the tie m_end == m0 (V2/V3).
- **Aliasing case:** not needed, because no index is a parameter.

**Findings** (none of them reject):
1. `src/adjoint/integrate_layer_adj.hpp:62`, TBR format finding:
   - The closing item "no external state updated, no snapshot" names nothing.
   - "value views of the composite calls plain-T (R7), forward sweep only" is a catch-all rather than named locals.
   - The recorded bools `bd` and `failed` and the loop-body controls `go`, `cntB`, `failk`, `q`, `line1` are missing.
   - Items carry prose ("recomputed identically by …").
   - Fix: list each local by name with its short class only, and drop the no-snapshot item.
2. `tests/adjoint/test_integrate_layer.cpp:42-54`, missing kink test point: the `min`/`max` row in partials.md (tie → first argument) is used in the Newton clamp at adjoint `:399`/`:511`. There is no test point where the clamp is active and no stated reason why it can't be reached. The risk is low: the library node picks the arm itself and the mirror text is identical. Fix: add a V2/V3 point that forces s outside [0,1], or add a comment explaining why the bracket and chord keep Newton inside (0,1).
3. `tests/adjoint/test_integrate_layer.cpp:53-54`, arms without a V1–V3 comparison: `fb = false`, `fr = false`, and the halving loop's `bf1`/`bf2`/`rj` arms. The test documents them as unreachable from physical states. I checked their mirrors by hand (`:546-570`) and they are correct. This is noted for the record; no fix is required.
4. `hK[i][k]` is an `ad<T>` whose adjoint is dead. It has to be one because `rkf45_step_adj` takes `ad<T>& h`, and `evolve_step_adj`'s `hs[i+1] = T(hn)` is the precedent. Not a violation.
5. The V1 margin is thin: 8.9e-7 against the 1e-6 bound on the outside-in core crossing. The test documents that the gap between the executed-step derivative and finite differences grows at other tolerances. If tolerances or domains change, this case will be the first to fail.

**Summary for reviewer_notes:** Independent SSA/TBR agree; R1–R5 and R7–R9 ok (R6 n/a): the host-only pass and halving loops (deque, recorded n/nI), the bounded Newton loop (nN), the crossing step cut at the boundary, and the composite `_adj` calls all mirror the forward exactly. V1 passes on 6 cases (max 8.9e-7), V2/V3 on 11 (max 3.8e-15). Format finding: the TBR line has a closing item that names nothing, a catch-all item, prose, and omits bd/failed. Test gap: no point with the Newton min/max clamp active.