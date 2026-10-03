## Review: shot_residual_adj — APPROVE

**Independent SSA/TBR agree:** yes. The only differences are in naming: the writer's `bc`/`be_o` are my "outside-in core arm taken" and "outside-in extrapolation" bools. Everything I expected before opening the adjoint matches:
- **Signature and markers:** `AAD_HOST`; Rp, Pc, Tc, M, fc are `ad<T>&`; Tsurf, P0, ode_tol are plain `T` in their forward positions; `F` is `ad<T>(&)[3]`.
- **Recorded bools:** bfit, brg, the mantle/core arm bools and the two extrapolation bools, plus failure bools k1…k15. These stand in for the forward's early returns.
- **Separate callee storage:** each of the four `integrate_layer` calls gets its own `out`/`ctl` arrays (`oi0`/`ci0` … `oo1`/`co1`).
- **Plain-`T` values:** Mprev, Tprev, Mnext, Pnext and Tnext are plain `T` (they come from `ctl`). `rho1` and `rho_surf` are only tested for finiteness, so they stay plain `T`.
- **Forced dead-adjoint locals:** `gneg`, `yo[1]`, `yo[2]` and `rs_o0` are `ad<T>` only because the callee signatures require it. The same pattern was accepted in `integrate_layer_adj`.
- **Output:** `F` is written once on every path, with NaN on the failure paths.
- **No external state:** nothing is updated in place, so no snapshot is needed.
- **Math functions:** min, cbrt, pow(u,c), and abs (inside a predicate only). All have rows in partials.md.
- **Kinks:** the min kinks at fc ≈ 0.2 are masked by the bfit band, which creates jumps at fc = 0.2 ± 1e-4. The kink of `min(1e14, 0.9·Mc·ME)` and cbrt at v = 0 both lie outside the domain.

**Rules:** R1 ok R2 ok R3 ok R4 ok R5 ok R6 n/a R7 ok R8 ok R9 ok
- **R1:** the pairs `mi1…Ti1` (k6 / bs) and `mo2…To2` (k13 / bsc) are each assigned in mutually exclusive branches. No input is ever assigned.
- **R3:** I checked every forward block against its reverse block, statement by statement: same text, reversed order, same bools. The reverse block order is k15 → bsc → k13 → bc → k11 → k10 → k8 → bs → k6 → bm → k4 → k3 → k2 (second half) → k2 (first half) → k1 → bfit → Mfit0 … gneg.
  - Each composite call mirrors `g(… .v …)` to `g_adj(…)` with the same argument order.
  - Array arguments pass through plain-`T` value views; the copy loop `oi0[j] = oi0_v[j]` belongs to the call, and `integrate_layer_adj` consumes `out[].a`.
- **R5:** the only loops are fixed-size value-view copies.
- **R8:** every grep hit has a plain `T` or `double` on the right-hand side (the phase table, the value views, P0/Tsurf). There are no `ad<T>` object copies.
- **R9:** there are no device-primitive tokens, and the registry lists `shared = []`, so nothing should be wrapped — and nothing is.
- **Format:** the TBR block is exactly two lines. The TBR line names no inputs, and the ARGS line lists Rp, Pc, Tc, M, fc, F in signature order.

**Tests (my run, `ctest -R adjoint_shot_residual -V`, 400 s, 1250/1250 assertions passed):**
- **V1 max rel err:** 3.8e-7 (core fit, 9 points), 2.8e-7 (fitting-mass shift, 11 points), 2.2e-7 (mantle fit, 8 points).
- **V2 max abs err:** 8.5e-12 (core fit, condition factor 643), 2.4e-14 (shift, factor 1), 6.7e-11 (mantle fit, factor 1).
- **V3:** ok on all three cases.
- **Registry:** `check_stale.py` reports "registry OK".
- **Test itself:** it adds no tolerance of its own, the domains respect 0 < fc < 1 and M > 0, and no aliasing case is needed because there are no index parameters.
- **bfit band coverage:** V1 has points at 0.2, 0.1997 and 0.2003, all ≥ 1e-4 from the band edges; the step h is about 1.2e-6, so 10h is well inside that. The random draws stay ≥ 2e-5 from the edges, and the edges themselves (0.1999, 0.2001) are tested in V2/V3 only.

**Findings:** none that violate a rule. For the record:
1. **verify.hpp unmodified — not confirmed by comparison.** Reading the sibling study trees to compare hashes was denied, because the command needed approval and this session cannot grant it. I could only confirm by reading that the test includes `verify.hpp` and redefines no constant or driver.
2. **Gap inherited from `integrate_layer_adj`** (test_shot_residual.cpp:28–31). At P0 = 1e5, the inside-out early-stop case (golden rows 71, 72) is not tested, because `integrate_layer_adj` returns NaN input adjoints on its P_stop retry exit. This is a defect in the callee, not in this adjoint, but a follow-up on `integrate_layer` is worth considering.
3. **Arms checked by inspection or V2/V3 only:**
   - `brg` (rho_c < 0.01) can't be reached with iron phases, so it is checked by inspection only.
   - Both extrapolation arms appear in V2/V3 only, because their exits change a loop count, which counts as a kink for V1.
   - The failure paths give a constant NaN and are not tested.

**Summary for reviewer_notes:** Independent SSA/TBR agree; R1–R9 ok (15 recorded failure bools replacing the early returns, F written once per path, four integrate_layer calls with separate out/ctl, forced dead-adjoint locals gneg/yo[1..2]/rs_o0); V1 ≤ 3.8e-7, V2 ≤ 6.7e-11 (condition factor up to 643), V3 ok on 3 cases (core fit, bfit shift, mantle fit at P0 = 1 GPa); no format findings; brg arm by inspection only; extrapolation arms V2/V3 only; be_i at P0 = 1e5 untested because integrate_layer_adj returns NaN on its P_stop retry exit.