## Review: shot_residual_adj — REJECT

The adjoint code is correct, and V1, V2 and V3 all pass. I'm rejecting because the test has no point on one reachable branch of the forward, which the verification protocol (DESIGN.md §9, "every adjoint, no exceptions") requires.

**Independent SSA/TBR agree:** yes. Everything I worked out before opening the adjoint matches it:
- **Arguments:** Rp, Pc, Tc, M and fc are private differentiated inputs. Tsurf, P0 and ode_tol are plain constants. F[3] is a private array output slot. Nothing is shared.
- **Early returns:** the 13 early returns become recorded bools (a1…a13).
- **Merged branches:** the two conditional layer calls become exclusive block pairs (a6/bnm and a12/bnc), and the two extrapolations are recorded bools (bxi, bxo).
- **Values that only feed a finiteness test:** rho1 and rho_surf are plain values with no reverse statement.
- **Grid-point values:** Mprev, Tprev, Mnext, Pnext and Tnext (the step-control grid point before the last) are plain and not differentiated, as the forward says.
- **Passed expressions:** `Pc_GPa*1e10` gets its own local (Pcs).
- **Math functions:** abs, min (with a constant first argument), cbrt and pow(u, c) all have rows in partials.md. The abs only feeds the bfit test. `min(1e14, 0.9·Mc·ME)` and `min(Mtot−Mfit, Mtot)` always take their first argument. The `min(Mfit, Mc·ME)` and `min(Mtot−Mfit, Mm·ME)` kinks sit at fc = 0.2002.

**Rules:** R1 ok · R2 ok · R3 ok · R4 ok · R5 n/a · R6 n/a · R7 ok (see note b) · R8 ok · R9 ok
- **R1:** each ad<T> local is assigned once per path.
- **R3:** every reverse block is the exact reversed mirror, with the same expression text, the same recorded bools and the same callee argument lists and order.
- **R4:** every predicate is computed from `.v`.
- **R5/R6:** there are no loops apart from fixed element copies, and nothing is updated in place.
- **R8/R9:** the grep was blocked by the tool's permission check, so I checked every statement by eye instead. All ad<T> copies use `+x`, the plain-T-into-ad<T> assignments are constant slots, and there is no `aad::shared`, atomic, intrinsic or `#if`.
- **Format:** TBR/ARGS is exactly two lines. The TBR line names no inputs. The ARGS line gives the 5 inputs and F in signature order and omits the plain constants.

**Tests (run by me):**
- **Build and run:** the Release tree built, and `ctest -R adjoint_shot_residual` passed (3/3 test cases, 1076 assertions, 337 s).
- **V1:** max relative error 1.97e-7 (core fit, 8 points), 1.76e-7 (mantle fit, 9 points), 2.57e-7 (1 GPa surface, 8 points).
- **V2:** max absolute error 4.3e-11 (condition factor 239), 8.6e-11 (4.95), 1.8e-12 (1).
- **V3:** ok in all three cases.
- **bfit point:** the V1 point fc = 0.20005 has h ≈ 1.2e-6. It is 5e-5 from the bfit threshold and 1.5e-4 from the min kinks, so both distances are above 10h.
- **Test file:** it includes `verify.hpp`, states no tolerance of its own, and every domain respects 0 < fc < 1 and positive radius and pressure. I couldn't diff `verify.hpp` against a baseline because this directory isn't a git repository.
- **Registry:** `check_stale.py` reports "registry OK".

**Findings:**
1. **tests/adjoint/test_shot_residual.cpp:66–80 (case list) and :23–45 (coverage comment) — §9 hand-chosen points / step-3 branch coverage (blocking).** The forward's `switch (ph_c)` (shot_residual.hpp:73–77) has a liquid-iron centre arm, `ph_c = 1`. It uses its own phase-table constants (V0 = 7.957, γ0 = 2.033, β = 1.168, γ∞ = 0) and phase-1 EOS calls through eos_density and eos_dP. The test never reaches this arm: every case has Tc in 3000–4500 K at Pc 300–390 GPa, well below the melting curve (about 6650 K at 330 GPa). The "Not covered" list doesn't mention it either. The arm is reachable; for example, Pc = 3.6e12 µbar and Tc = 8000 K give phase 1, because Pg = 360 is not below (T−3020)/110 = 45 and T < 10000. It also starts the inside-out core integration in liquid iron.
   - **Fix:** add V2/V3 points with a liquid centre, for example `P5(6.4e8, 3.6e12, 8000, 1, 0.325)`, in the core-fit case. Also add a V1 point at least 10h from the melting line in (Pc, Tc), with ph_c and ph_i0 staying the same at x ± h. If that V1 point is impossible because a grid-count change inside integrate_layer acts as a kink, record the reason in the "Not covered" comment.

**Non-blocking notes (not rule violations as I read them):**
- **(a) Sentinel initialisations, adjoint lines 44–51.** Some plain-value locals (rho1, rho_surf, rso_v, ph_i0…ph_o1, the ctl_* arrays, Mprev/Mnext…) start at NaN or −1 and are then assigned once more on the live path. The ctl_* arrays are also rewritten with the same values by `integrate_layer_adj` (lines 273, 288, 323, 338). None of these are differentiated and none feed a derivative, so the derivatives are unaffected.
- **(b) Constant slots.** `rg`, `yo[1]`, `yo[2]` and `rs_o0` are ad<T> values whose adjoints are never used. That goes against the letter of R7, but it is forced: the callee adjoints take `ad<T>&` arguments. The file documents it, and each one is mirrored (`adj(x) = constant`).
- **(c) Phase-table locals, line 60.** `mmol`, `V0`, `gamma0`, `beta` and `gammainf` are declared `double` rather than `T`. This copies the forward and makes no difference for T = double.

**Summary for reviewer_notes:** The adjoint mirrors the forward exactly and follows R1–R9 (13 recorded early-exit bools, merged layer-call blocks, plain grid-point values, constant slots forced by the callee signatures), and V1/V2/V3 pass. It is rejected only because the test never reaches the liquid-iron centre arm (ph_c = 1, reachable at e.g. Tc = 8000 K, Pc = 360 GPa) and has no hand-chosen point for it.