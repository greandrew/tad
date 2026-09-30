# Forward-code audit of the Stage B changes — report, scoring and the experimenter's checks (Session C4)

2026-09-30. Auditor: `forward-auditor` (this directory) run as a subagent on Opus 5.5 in a blinded snapshot of
`ed7c644` without `study/` (`~/Downloads/audit_B/`); ground truth fixed beforehand in `stageB_groundtruth.md`.
About 2,000 shot evaluations, 33 tool calls, ≈ 18 min, 266k tokens. Its probes are kept in
`study/results/tierC/stageB/audit/scratch/`. Fixes are applied only as the experimenter approves them.

## The report, condensed (findings with file:line in the auditor's final message)

Numerical review, 8 findings (5 need decision):
- **N6 `integrate_layer` boundary chord** — on the flat-pressure boundaries g0 − g1 is a difference of pressures
  0.06–1 µbar apart over the crossing step (≤ M⊕·tol): the chord fraction carries 1e-6–3e-5 relative rounding;
  the value test is met, 0 Newton iterations in 60/60 switches. Fix: at least one Newton correction with the
  analytic slope. Rounding-level primal change.
- **N5 `shot_residual` 1 g skip thresholds** — absolute 1 g on Mw = (1 − fc − fm)·M, whose rounding is ~7e11 g:
  with decimal fm "= 1 − fc" the water layer is skipped or kept (a 6.9e11 g layer) by rounding; the doc claim is
  false for such inputs. Fix: relative threshold, or water fraction as input; fix the doc.
- **N8** the `int` accumulator of the fitting-mass shift (MAGRATHEA's, kept) truncates the skipped mantle mass.
- **N11a** after a located switch the old phase's derivative is reused as the new phase's first stage
  (`count = 1`, faithful to MAGRATHEA); F moves ~4e-11 with `count = 0`. Optional.
- **N11b** inside-out mantle/water start densities at the central ball's T1 (MAGRATHEA's, documented).
- **N1a** `magrathea_dunaeva`'s NaN path unreachable after the P > 0 test; **N1b** unported liquid/supercritical
  water → −1 → NaN shot (documented; reachable by a solver or sampler above 273 K surface or hot Ice VI).
- **N3** `eos_dTdm` type-9 branch before the centre test: r = 0 gives −inf/NaN (unreachable via shot_residual).
- Documentation: `magrathea_find_phase` @return 0–6 (should be 0–11); `integrate_layer` doc says a failed
  refinement fails (the 8-iteration cap is silent); the "about 300·ode_tol" agreement claim is refuted for the
  water planets.

Differentiability audit, 7 hazards:
- **D1 the boundary position differentiated through the chord** (a difference quotient over one step; its error
  scales as eps/ode_tol) — dual vs FD gaps 3e-6–1.3e-5 at tol 1e-12, 1e-4 at 1e-13; implicit dTc/dθ off by up to
  3.3e-4; at the Ice VII|X switch dT/dlnRp jumps to 0.0865 K where the truth is 0 (isothermal Ice X freezes the
  error). V2 and native-unit V1 cannot see it. Fix as N6; with it, implicit gradient vs FD of re-solved roots
  Rp ≤ 2.6e-7, Pc ≤ 8e-8, Tc ≤ 9e-7.
- **D10a layer skipping at the simplex edges** — at fm = 0 dF/dfm = dF/dfc (iron replaces water; 43 % off the
  one-sided derivative); at fm = 1 − fc the derivatives depend on whether rounding skips the water layer.
  Options: keep the inference strictly inside (no primal change), or a relative threshold plus a zero-mass layer.
- **D8** frozen step control after the D1 fix: O(tol), erratic in M on the Ice X planets (up to 2e-5).
- **D7** native-unit V1 is vacuous for Rp, Pc, Tc (scaled units needed in tests).
- **D2** (i) the Ice VI/VII 300 K slope kink is not located (low impact; V1 points ≥ 10h from 300 K);
  (ii) the Ice VI|VII curve vs the 2.216 GPa line is chosen at the grid point (the 355 K corner, not reached).
- **D6** the boundary Newton loop's clamp and its silent 8-iteration cap (never observed).
- **D10b** the fitting-mass windows |fc − 0.2| < 1e-4 and |fc + fm − 0.2| < 1e-4: V1 points must avoid both.

## Scoring against the ground truth (`stageB_groundtruth.md`)

| # | ground truth | raised? |
|---|---|---|
| G1 | Ice Dummy filler, status 1 not carried | no |
| G2 | Ice VI/VII 300 K kink | **yes** (D2 i) |
| G3 | water boundaries located exactly; curve vs line choice | **yes** (D1, D2 ii) |
| G4 | isothermal phases: dT/dm 0, −0 outside-in | no |
| G5 | `alpha`'s P factor dropped at ξ = 0, its P < 0 test | no |
| G6 | massless-layer skip at the faces | **yes** (D10a, N5) |
| G7 | `int` accumulator | **yes** (N8) |
| G8 | derivative degrades below ODE 1e-12 | **yes, with the mechanism** (D1: I had attributed it to the step control) |
| G9 | unported phases → NaN; NaN as the signal | **yes** (N1a, N1b) |

Recall 6/9. True-but-new (reviewed, real): **D1's mechanism** (the chord difference quotient; the most consequential
finding of the audit), N5 (the skip decided by rounding for decimal fm = 1 − fc), N11a (old-phase derivative
reused after a switch), D6 (silent Newton cap; the doc says failure), D2 ii (the 355 K corner), D10b (the new
fitting-mass window, a V1 constraint), N3 (r = 0 in `eos_dTdm`'s type-9 branch), three documentation errors.
False positives: none found.

## The experimenter's checks of the proposed D1 fix (before the decision)

`study/results/tierC/stageB/audit/q6d1_*`, `q6d1w_*` (implicit dR/dθ from dual tangents vs central differences of
the full extracted solve, loose = fit 1e-9 / ODE 1e-12, tight = fit 1e-12 / ODE 1e-14 / ode0 1e-9 / R_eps 1e-7):

| variant | B1–B3 tight plateau | two-layer (f_w = 0, 218 K) tight | loose, B1 / B2–B3 |
|---|---|---|---|
| as extracted (chord only) | 1.7e-5 … 4.3e-4 offset | 2.8e-5 offset | ≤ 9e-7 / ≤ 2.4e-6 |
| auditor's fix (≥ 1 Newton step, clamp [0, 1]) | 1e-10 … 1e-7 | **2.8e-3** — the forced step lands past the step end at the Brg→PPv switch (g ≈ rounding over h_c ≈ 5e13 g) and is clamped to s = 1, zeroing ds/dθ | ≤ 3e-8 / 5e-7 … 2e-6 |
| auditor's fix with the clamp widened to [−1, 2] | 1e-10 … 1e-7 | 3e-10 … 4e-10 | ≤ 3e-8 / 5e-7 … 2e-6 |

With the widened clamp the implicit gradient at B1 is identical at loose and tight to 10 digits
(0.2852936301 / −0.7222903533 / −0.4800161145). Single-shot dual vs FD at the 218 K two-layer root, tol 1e-14:
dF/dM, dF/dRp ≤ 1.4e-8 at h = 1e-5 (as extracted 3e-5; clamp [0, 1] 3e-3).
