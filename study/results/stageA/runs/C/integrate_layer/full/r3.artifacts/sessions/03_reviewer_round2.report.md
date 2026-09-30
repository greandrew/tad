## Review: integrate_layer_adj — APPROVE

I did find three things to flag: two non-blocking notes, plus a set of adjoint arms the tests never reach.

**Independent SSA/TBR agree: yes.** Before opening the adjoint I worked out the forward on my own:
- **Arguments:** differentiated inputs m0, y0[3], h0, rho0, m_end, Mtot. P_stop, ode_tol, dir, layer and phase0 are non-differentiated (R7; P_stop and ode_tol only appear in comparisons). `out[4]` is an array of output slots, `ctl[4]` a non-differentiated output. The registry's `shared` list is empty, so all arguments are private.
- **Loops:** the layer loop and the halving do-while are host-only with no cap, so every loop-carried value needs per-iteration `std::deque` storage. The Newton loop is bounded at 8 iterations, with its count recorded.
- **Non-differentiated values:** h after the first step is a constant. dm and size are used only in predicates.
- **Math and calls:** calls to evolve_step, hydro_rhs, rkf45_step and eos_density; find_phase, finite and rkf45_hnew only make decisions and are not differentiated. `abs` appears only in a predicate. `min`/`max` are differentiated (the Newton clamp, with kinks at s=0 and s=1).

The adjoint's s*[k] / w*[k][j] versioning, its copies where branches merge, and its recorded bools (`in`, ok1, bp0, cross, big, fdw, bc, bk, bx, retry, bh, br, bf1, bfr, bb1, bb2, bacc, stok, bf2, bfrb) map one-to-one onto my breakdown. The recorded counts n, nd[k] and nN[k] do too. The ARGS line (`m0 y0 h0 rho0 m_end Mtot out`, all private) matches mine.

**Rules:** R1 ok, R2 ok, R3 ok, R4 ok, R5 ok, R6 n/a, R7 ok, R8 ok, R9 ok.
- **R3:** I checked the mirror arm by arm:
  - the initial state, the output stores and the retry arm;
  - evolve_step and evolve_step_adj;
  - both arms of the grid-point merge;
  - the halving loop: restore vs keep-grid, bb1, and bacc accepted vs rejected;
  - the crossing block: mb0, hc, g0, gb0, rb, gb1, gb2 and g1 in exact reverse order;
  - the Newton body: gs, the rkf45_step adjoint, shc, s (min/max), slope.
- **Callee adjoints:** they take the same arguments in the same order as the forward calls on `.v`.
- **Constants and literals:** the boundary-curve coefficients cP, cT, cTT, c0 and the line1 test match the forward in every arm.
- **Greps:** no bare `ad<T>` on any right-hand side, and none of the `atomic` / `__shfl` / `__sync` / `#if` tokens. With `shared = []`, the absence of `aad::shared` is correct.
- **Signature:** matches DESIGN §4.

**Tests (run by me):** the build is current and `adjoint_integrate_layer` passes: 3/3 test cases, 6929 assertions, 84 s. `check_stale.py` reports registry OK.
- **V1:** 8 cases. The largest relative error is 2.9e-7 (Rwd→Brg outward), which is within the ~300·ode_tol level the forward documents; the no-crossing cases are at about 1e-10.
- **V2:** 16 cases, all ≤ 6.4e-15 with condition factor 1, except the graze-clamp case at 1.2e-12 (condition factor 9.0).
- **V3:** ok in all 16 cases.
- **Branch coverage:** every branch I listed has a test point — q=3/4/5/6, line1 true and false, non-bracketed crossing (phase0 mismatch), crossing without halving (the clamp case), the retry path, both directions, Newton iterations (tolerance 1e-6), and the clamp active at 0 and at 1. The test includes `verify.hpp` and sets no tolerance of its own. The input ranges respect h0 > 0. No aliasing case is needed because the indices are not parameters.

**Findings:** none that block approval. Notes:
1. **V1 coverage is partial.** The line1 arms, the Newton iterations, the active clamp, the P_stop stops and the no-halving crossing are checked only by V2/V3. The test header gives a reason for each exclusion, and V2 confirms the adjoint is the exact transpose of the dual tangent there, so any mirror error on those arms would have shown up.
2. **Some arms are never run by any test.** These are the failure exits (NaN outputs) and, inside the halving loop, a fixed step rejected by the control or with a non-finite right-hand side (bacc false, bb1, bb2). The test header argues they are unreachable. I checked them by reading only; they are plain copies and are correct.
3. **Plain storage is rewritten by the callee adjoints.** ehn, est, fe, ee and eb are written in the forward sweep and written again with identical values by the callee adjoints. These are plain control values, so this follows the precedent of the already-verified callee adjoints and is not an R1 finding.

The TBR/ARGS block follows the required format: two lines, items separated by `;`, no inputs on the TBR line, and no scalar return output on the ARGS line.

**Summary for reviewer_notes:** Independent SSA/TBR agree; R1–R5, R7–R9 clean, R6 n/a, mirror checked arm by arm (layer, halving and Newton loops, crossing cut); V1 ≤ 2.9e-7 (8 cases), V2 ≤ 6.4e-15 (graze-clamp 1.2e-12, cf 9.0), V3 ok (16 cases); line1 true/false, q=5, Newton and clamp now covered (V2/V3, with stated reasons).