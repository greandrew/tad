## Review: shot_residual_adj — REJECT

The adjoint code itself breaks none of the rules R1–R9, and V1, V2 and V3 all pass. I'm rejecting because the test has two gaps. One is a forward branch that no test point reaches. The other is a path the test deliberately avoids because the callee's adjoint returns NaN there, which may be a real defect.

**Independent SSA/TBR agree:** yes. I wrote my own SSA list before opening the adjoint, and it matches the writer's renaming: Mfit0→Mfit, mi1/Ri1/Pi1/Ti1→…2→…3, mo1…→…3, and separate locals for every argument expression passed to the composite calls. We agree on the rest:
- **Liveness:** there is no loop in this function's own body, every local is assigned once, and so nothing needs storing or snapshotting.
- **Early returns:** the 13 early returns can't skip the reverse sweep, so they become recorded bools (`ok1…ok13`).
- **Non-differentiated values:** `rho1` and `rho_surf` only feed predicates and are plain `T`. The `ctl` outputs of `integrate_layer` and the phase table are plain `T` too.
- **Arguments:** Rp, Pc, Tc, M, fc and F are private. Tsurf, P0 and ode_tol are R7 constants. Nothing is shared, which matches the registry's `shared = []`.
- **Math functions:** `abs` (used only in a predicate, on `.v`), `min`, `cbrt` and `pow(u,c)` all have rows in `partials.md`.
- **Dead adjoints:** the `ad<T>` slots holding `-1`, `P0`, `Tsurf` and `rs_o0` carry adjoints nobody uses. They exist only because the callees' `_adj` functions take `ad<T>&` there. I accept this: there is no other way to call those adjoints.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 n/a · R6 n/a · R7 ok · R8 ok · R9 ok
- R1: every local is assigned once per path, and F once per path (either the residual or `T(NAN)`).
- R3: the reverse sweep mirrors the forward block by block: ok13…ok1, then bfit, then Mfit0/Mtot/Mm/Mc. The five composite calls line up with their `_adj` calls.
- R5: the only loops are fixed copy loops over `j` and `k`.
- R6: F is a pure output.
- R8: the grep hits are only `T` assignments.
- R9: no forbidden tokens, nothing wrapped in `shared`.
- The signature and argument order are correct.

**Tests (my run, `ctest -R adjoint_shot_residual -V`, 368 s):**
- **V1** max relative error: 1.35e-7 (core), 1.52e-7 (mantle), 5.15e-7 (extrapolation). Pass.
- **V2** max absolute error: 1.34e-11 (core, condition factor 34.4), 1.1e-14 (mantle), 5.8e-11 (extrapolation). Pass.
- **V3:** ok for all three cases.
- `check_stale.py`: registry OK.
- The test includes `verify.hpp` and sets no tolerance of its own. Its domains respect the function's constraints, with fc on both sides of 0.2.
- The fc = 0.2 point is 80 steps (h) from each edge of the fitting-mass shift window.
- No aliasing case is needed, since no index is a parameter.

**Findings:**
1. **No test point for the liquid-iron centre** — `tests/adjoint/test_shot_residual.cpp:66-81`, test requirement (hand points for every branch). Every point has Tc between 555 and 793 K, so the central phase is always solid iron (`ph_c = 0`). The liquid-centre arm (`ph_c = 1`, `shot_residual_adj.hpp:94`, with its own gamma0/beta/gammainf and a different density solve in the callees) is never run. I checked that arm's constants against the forward by eye and they match, but no test exercises them.
   **Fix:** add V2/V3 hand points with a liquid centre (e.g. Pc ≈ 4.3e12 and Tc ≈ 9000 K, above both boundary lines 12.8·P+2424 and 13.7·P+2328 with P in GPa). Add a V1 point too if one exists at least 10·h from that phase boundary. If every such point hits a failure exit, say so in the test header instead.
2. **Test avoids a path where the adjoint returns NaN** — `tests/adjoint/test_shot_residual.cpp:36-40`, missing case. The header says that at the real surface pressure (P0 = 1e5), the inside-out integration can stop on reaching P0 before the fitting mass (the far trial points Pc = 8.7e11 and 2.2e11). On that path `integrate_layer_adj` returns NaN input adjoints. The test works around this by running that case at P0 = 1e10. So on a path the root-finder really takes at the default P0, this adjoint probably gives NaN derivatives.
   `integrate_layer` is marked `verified`, but its reviewer notes say its early exit on reaching the stop pressure was "checked by inspection only, no test points".
   **Fix:** add a V2/V3 point at P0 = 1e5 on that path.
   - If the forward-mode tangent (`f<dual>`) is also non-finite there, the forward itself isn't differentiable at that point: document that and keep the point.
   - If the tangent is finite, `integrate_layer_adj` is wrong on its stop-pressure exit. `integrate_layer` then needs to be marked `failed` and re-derived before this function can be approved.
3. **TBR line format** — `src/adjoint/shot_residual_adj.hpp:48`, format finding (doesn't block approval by itself, but should be fixed):
   - It names the output array `F[j]`.
   - It includes constants and control integers (`mmol … gammainf`, `ph_*`), which aren't values the reverse sweep needs.
   - Many items carry extra prose ("value recomputed identically by eos_density_adj", "dead adjoint forced by …").

   **Fix:** list only the locals, as `name (stmt k) live` or `name recorded once (R4)`, and move the explanations into the header comment.

The ARGS line is correct.

A lower-priority note on the failure exits (not a finding): when the forward returns NaN early, the reverse sweep still runs the blocks that finished, with zero seeds. A callee's NaN partials could then push NaN into the input adjoints, while the forward-mode tangent there is 0. F is NaN on those paths and nothing tests them, so this is only worth knowing about.

**Summary for reviewer_notes:** Independent SSA/TBR agree; R1–R9 ok (13 early returns as recorded ok-bools, composite eos_density/eos_dP/integrate_layer calls correctly mirrored, dead-adjoint slots forced by callee ad<T>&); V1 ≤5.2e-7, V2 ≤5.8e-11 (condition factor ≤34), V3 ok; REJECT: no test point for the liquid-iron centre (ph_c=1), the P0=1e5 inside-extrapolation path is avoided because integrate_layer_adj gives NaN there (check f<dual> and reopen integrate_layer if its tangent is finite), TBR line format finding.