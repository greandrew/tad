## Review: shot_residual_adj — REJECT

**Verdict:** the adjoint body itself is correct and follows every rule, but I reject because the test leaves out a reachable branch that it says gives wrong (NaN) gradients. The build and all three checks (V1/V2/V3) pass.

**Independent SSA/TBR agree:** yes. My step-1 list matches the adjoint's structure:
- The same recorded bools: the `bfit` fitting-mass shift, `bg` and the four arm bools `bml`/`bex`/`bco`/`bex2`.
- The failure `return`s turned into the recorded guard chain `ok1…ok13`.
- The phase ids kept as control ints, and the `ctl` arrays as plain `T`.
- The six composite calls mirrored in order.
- `rho1` and `rho_surf` as plain `T`, since they only feed a failure test.
- No loop state and no snapshots.
- ARGS `Rp, Pc, Tc, M, fc, F private`, with `Tsurf`/`P0`/`ode_tol` as R7. The registry `shared` list is empty.

The only difference: the density guesses that are always `-1` (`rg_*`), and `rs_o0`, `yo[1]`, `yo[2]`, are `ad<T>` locals whose adjoints go unused. The callee adjoints take `ad<T>&` in those positions, so there is no alternative. The already verified `integrate_layer_adj` does the same, so I accept it.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 ok (only fixed element loops, e.g. the `F=NaN` loop mirrored 2…0) · R6 n/a (`F` is a pure output) · R7 ok · R8 ok (grep: every bare right-hand side is a plain `T`/`double`) · R9 ok. The signature, `AAD_HOST` marking and the TBR/ARGS two-line format are fine.

**Tests (ctest `adjoint_shot_residual`, 260 s):** 3 cases, 1042 of 1042 assertions passed.

| Case | V1 max rel err (points) | V2 max abs err | V3 |
|---|---|---|---|
| earth | 8.11e-7 (8) | 7.0e-12 (condition factor 326) | ok |
| fit shift | 5.82e-7 (9) | 7.1e-15 | ok |
| small core | 7.81e-7 (8) | 7.5e-15 | ok |

The V1 errors are within 20% of the 1e-6 bound, so small changes to the integration could tip this suite over.

**Findings:**
1. **Missing, known-failing branch: inside-out extrapolation (`bex`)** — `tests/adjoint/test_shot_residual.cpp:31-34`. This is forward lines 128–135, adjoint lines 236–242 and 393–398.
   - The test's own comment says `shot_residual_adj` returns NaN input adjoints on this arm while the `f<dual>` tangent is finite. The cause is `integrate_layer_adj` at its `P_stop` exit.
   - The arm is reachable: the primal golden set has shots at Pc/5 and Pc/20 (`Pc = 868746155267.51465`, `217186538816.87866`), exactly the low-pressure trial points a shooting solver visits.
   - Fix: set `integrate_layer` back to `failed` and re-derive it so its adjoint matches the tangent at the `P_stop` exit, adding that case to its own test. Then add those two points to this test as V2/V3 points (and V1 points if they sit ≥10h from a loop-count kink).
2. **No point with a liquid core (`ph_c = 1`)** — forward line 75, adjoint line 151. Every domain has Tc ≈ 555–620 K at ≥300 GPa, so all points use the solid-iron constants and phase. Fix: add a case or points above the melting curve, e.g. Pc ≈ 4.34e12, Tc ≈ 8500–9500 K. That stays inside the phase-diagram limits (below 10000 K, and not in the region the port treats as no phase).
3. Not findings:
   - The `bg` arm (`rho_c < 0.01`) and the `min` kink at line 80 (Mc ≈ 1.9e-14 M⊕) are unreachable for the iron EOS, so no points are needed there.
   - The `bex2` arm is tested by V2/V3 only, which the loop-count kink justifies.
   - The `fc = 0.2` kink and the `bfit` band are covered correctly, all points ≥10h from their edges.
   - There are no index parameters, so no aliasing case is needed.

**What I could not do (permission prompts are unavailable in this session):**
- I couldn't compare `verify.hpp`'s hash against the other study trees. I checked by reading instead: its tolerance constants match DESIGN §9, and the test sets no tolerance of its own (its `tol` is the integrator's `ode_tol`).
- I couldn't write a throwaway probe under /tmp to reproduce the NaN on the `bex` arm, so that claim rests on the test's own comment. Finding 1 stands either way, because the branch has no test points.

**Summary for reviewer_notes:** Body passes R1–R9 and V1/V2/V3 (V1 ≤ 8.1e-7), but the reachable inside-out extrapolation arm (`bex`) is untested and documented as giving NaN adjoints via integrate_layer_adj's P_stop exit, and no point covers the liquid core (`ph_c = 1`). Fix integrate_layer first, then add those points.