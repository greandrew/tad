# Tier C Stage B — plan for the checkpoint (Session C4, Part 1)

2026-09-29 · **Status: draft for the experimenter's checkpoint; nothing extracted, no agent run.** Gate C closed
the same day (the experimenter confirmed the eleven C3 judgement calls). This file sits under `study/`, so no
derivation session can read it. Measurements come from unmodified MAGRATHEA through `study/tierC/stageB/probe_b.cpp`
and `scan.py`; their data are in `study/results/tierC/stageB/` (`domain.jsonl`, `noise.jsonl`).

Sources: brief §5 and §11, assessment §1c/§6/§8, spec (Stage A), PROTOCOL §13 and its amendments from
2026-09-26 on, `study/results/tierC.md`. MAGRATHEA is pinned at `4c560f36`.

---

## 1. Configuration

### 1a. The closest configuration to Rice et al. (2025), and every difference from it

| item | Rice et al. 2025 (assessment §8) | Stage B | difference? |
|---|---|---|---|
| layers | core, mantle, hydrosphere, no atmosphere | same | — |
| core | `Fe_default`: hcp Fe (Smith) + liquid Fe (Dorogokupets) | same (phase ids 0, 1; the core stays solid at every point probed: Tc ≈ 510–560 K) | — |
| mantle | Fo/Wds/Rwd (Dorogokupets), Brg (Oganov), PPv (Sakai) | same, the pinned v2 `Si_default` (ids 2–6) | **code history, §1c** |
| hydrosphere | Dunaeva boundaries; Valencia water, Feistel & Wagner Ice Ih, Bezacier Ice VI/VII, Grande Ice X (isothermal) | v2 `water_legacy` (`PhaseDgm water2`) | the reachable region is identical, §1c |
| surface | 218 K, 100 mbar radius (P_surface = 10⁵ µbar) | same | — |
| temperature | adiabatic, no jumps | same (`isothermal = false`, `Tgap = 0`) | — (see the note below) |
| data | Agol et al. (2021) posterior samples of (M, R): M and R correlated | Gaussian likelihood, M = 1.039 ± 0.031 M⊕, R = 1.045 ± 0.013 R⊕, **independent** (`run/mode8.cfg`, Mode 8's formula) | **yes** |
| method | Mode 4 composition finder: for each (M, R) sample and a fixed refractory core fraction (or partial mass ratio), solve for the water fraction | Bayesian posterior over θ = (M, f_core, f_mantle) with a prior (§5): MAP by L-BFGS plus a Metropolis–Hastings sampler | **yes** |
| "broad" case | the refractory core fraction varies broadly | uniform prior on the open simplex (Mode 8's L = 3 target) (decision B7) | **yes, prior-dependent** |
| "Earth-like ratio" | the mantle-to-core ratio fixed at Earth's (Rice's median model 30.7 / 62.4 gives f_c/(f_c + f_m) = 0.3298) | f_c/(f_c + f_m) = 0.33 fixed (Mode 4's partial mass ratio 67 %), θ = (M, f_water) | small |
| tolerances | MAGRATHEA defaults (fit 10⁻⁴, ODE 10⁻¹⁰) | loose (fit 10⁻⁹, ODE 10⁻¹²) or tight (10⁻¹² / 10⁻¹⁴), depending on the use (§4) | numerics only: R moves by 1.6·10⁻⁷ at the median |
| EOS uncertainty | studied separately (PPv, Ice VII/X posteriors) | not in Stage B | out of scope |

**Note on "adiabatic".** In `water_legacy`, Ice Ih, the Ice Dummy region and Ice X have no thermal model
(thermal type 0), so MAGRATHEA's right-hand side sets dT/dm = 0 in them. The hydrosphere is therefore isothermal
at 218 K down to 0.6324 GPa and again above 30.9 GPa; only Ice VI and VII (Bezacier, thermal type 9: α, c_p) are
adiabatic. This is MAGRATHEA's model, and Rice's.

**The data difference matters most.** Rice's 6.9 % ± 2.0 % (Earth-like ratio) pushes Agol's *correlated*
(M, R) samples through the map. Independent Gaussians of the same widths spread the water fraction more. A
first-order estimate from dR/df_w ≈ 0.4 and dR/dM ≈ 0.29 gives σ(f_w) ≈ 4 % rather than 2 %. This is stated
*before* running and is not tuned toward.

### 1b. Rice's median model reproduced with unmodified MAGRATHEA

`probe_b model 1.039 0.307 0.624` at `4c560f36` (f_water = 0.069, 218 K, `water_legacy`):

| tolerances | R (R⊕) | status | Pc (GPa), Tc (K) | wall (core 2) | shots / steps |
|---|---|---|---|---|---|
| MAGRATHEA default (fit 10⁻⁴, ODE 10⁻¹⁰) | **1.0425046569** | 1 (`Ice Dummy`) | 439.34, 533.05 | 0.90 s | 22 / 7,286 |
| loose (fit 10⁻⁹, ODE 10⁻¹²) | 1.0425045019 | 1 | — | 1.48 s | 24 / 14,749 |
| tight (fit 10⁻¹², ODE 10⁻¹⁴, ode0 10⁻⁹, R_eps 10⁻⁷) | 1.0425045019 | 1 | — | 3.18 s | 31 / 33,913 |

This matches the assessment's 1.0425047 (paper figure: "Rp = 1.04"). Layer radii are 0.5108 / 0.9593 / 1.0425 R⊕.
The hydrosphere, outermost first, runs Ice Ih at 218 K → Ice Dummy at 0.2086 GPa → Ice VI at 0.6324 GPa → Ice VII at
(2.062 GPa, 231.1 K) → base at 8.30 GPa, 277.4 K. It has no liquid water, no Ice X and no Mazevet.

### 1c. MAGRATHEA v2 (pinned) against the publication-era code

The paper appeared in June 2025. I built earlier commits out of the clone (`git archive` into `~/Downloads/magrathea_bisect/`,
clone untouched) and ran the same median model at default tolerances:

| commit | date | R (R⊕) | Tc (K) |
|---|---|---|---|
| `522e27c`, `ed4acec`, `f0bad52` | 2025-03-06 … 2025-07-22 | **1.0443144800** | 511.75 |
| `c9c2864` "Hydrosphere Updates (#23)" | 2025-09-19 | 1.0425046569 | 533.05 |
| `7d670d1` … `4c560f36` (pinned) | 2025-09-23 … | 1.0425046569 (last digits differ at 10⁻¹¹) | 533.05 |

- **Cause.** `c9c2864` changed `find_phase_Si_default`'s bridgmanite from `Pv_Doro` (Dorogokupets, BM3: V₀ 24.45,
  K₀ 252, K₀′ 4.38, Θ₀ 943, γ₀ 1.70, β 3.00) to `Si_Pv` (Oganov, Vinet). The mantle radius changes from 0.96139 to
  0.95934 R⊕, and R by **1.81·10⁻³ R⊕ (0.14 σ_R, ≈ 0.4 % in f_water)**.
- **Other differences.** The EOS rows of every other phase on the path are identical in all these commits. The old
  default water diagram equals today's `water_legacy` wherever our states go: they differ only above 1200 K, and
  above 30.9 GPa at T ≥ 2250 K or P ≥ 700 GPa (supercritical dummy vs Mazevet).
- **Which one Rice used.** The assessment records Rice's mantle as "Brg (Oganov)", from the paper's text, while the
  code of that period used Dorogokupets Pv. Which one Rice ran cannot be settled from the repository.
- **Recommendation (decision B1).** Stay on the pinned v2 (Oganov Brg, already extracted and verified as phase 5).
  Report the Pv_Doro median as a sensitivity number from unmodified MAGRATHEA only (no extraction).

### 1d. The Ice Dummy region (II/III/V)

- **Where it applies.** Below 0.6324 GPa and at T ≤ the Dunaeva curves (≈ 251–273 K), `water_legacy` returns
  `Ice_Dummy`: the Ice VI ExoPlex row (BM3, isothermal), a filler with no II/III/V EOS behind it. `checkdummy()`
  then sets status 1 ("not reliable").
- **Every nominal point reaches it.** At 218 K every planet with a hydrosphere deeper than 0.2086 GPa passes through
  it. That is every probed point with f_water ≥ 0.01, the median model included. Only f_water ≲ 10⁻³ stays in
  Ice Ih.
- **For differentiation, nothing special.** The Dummy is an analytic BM3 row like the others. Its two boundaries are
  vertical lines in P (0.208566 and 0.6324 GPa) and are located exactly like the Stage A switches. The Ih → Dummy
  switch carries a large density jump (V₀ 19.56 → 14.17 cm³/mol, ≈ 30 %). Without the exact location, MAGRATHEA's
  grid-snapped switch would give a derivative error of the Stage A kind (1–3 %). Dummy → VI has almost no jump
  (K₀ 14.01 vs 14.05).
- **Consequence.** The gradient is exact for a model whose 0.21–0.63 GPa layer is a filler. Like Rice, we report
  status 1 and do not treat it as a failure. The driver records whether a model passes through the Dummy (the
  `checkdummy()` equivalent) for every reported model.

### 1e. What else the probes found (`domain.jsonl`: 44 models × 2 tolerance settings, all converged)

- **The ice adiabat does not depend on θ.** T is constant through Ih and the Dummy region. In VI/VII, dT/dP =
  −10⁻⁷·α T/(ρ c_p) depends on (P, T) only, so every hydrosphere follows the same T(P). Every model enters VII at
  (2.062 GPa, 231.1 K) and Ice X at (30.9 GPa, 471.1 K). The switches are at fixed (P, T) and move only in mass
  and radius.
- **Ice X** is reached when the water base passes 30.9 GPa: f_water ≳ 0.3 at the Earth-like ratio, or ≳ 0.16 with
  a small mantle.
- **Ice above 300 K** (Bezacier's T > T₀ branch) is reached at f_water ≳ 0.12. Below T₀ the thermal-expansion
  factor is 1; above it, ρ = ρ_cold·exp(−10⁻⁶α₀(T − 300)). So ρ(T) is C⁰ with a kink in slope at 300 K, crossed
  at a fixed pressure inside Ice VII. It is not a phase switch; §2 says how it is treated.
- **Not reached.** Liquid water (Valencia) and supercritical water (Mazevet, T > 1200 K) are never reached from a
  218 K surface: T stays below every melting curve, with a maximum of 471.1 K.
- **Where the data live in θ.** At M = 1.039 the R = R_obs ridge runs from f_water ≈ 7–8 % at the Earth-like ratio
  (R = 1.0425 at 6.9 %) to ≈ 25 % for iron-rich interiors (f_water = 0.162 gives R = 1.09–1.11 at the Earth-like
  ratio, 0.947 with no mantle). This is consistent with Rice's broad result of 16.2 % ± 9.9 %.

---

## 2. Functions

Least-change rule (spec D3), extended to the hydrosphere: port only what the Stage B path executes.

- **Exact boundaries.** Phase boundaries are located exactly (D3 item 12).
- **Analytic partials.** EOS partials are analytic (D3 item 15; finite-difference partials were unverifiable in C2).
- **Controller.** The step-size controller stays non-differentiated (item 16).
- **Latent bugs.** MAGRATHEA's latent bugs are kept for primal equivalence.

### 2a. New phase ids (in the existing EOS functions; recommended, decision B2)

| id | phase (MAGRATHEA name) | EOS | thermal | reached |
|---|---|---|---|---|
| 7 | Ice Ih | BM3 (V₀ 19.56, K₀ 9.5, K₀′ 5.3) | type 0: dT/dm = 0, P_th = 0 | always |
| 8 | Ice Dummy (Ice VI ExoPlex row) | BM3 (14.17, 14.01, 4) | type 0 | f_w ≳ 2·10⁻³ |
| 9 | Ice VI (Bezacier) | BM3 (14.17, 14.05, 4); ρ·exp(−10⁻⁶α₀(T − T₀)) above T₀ = 300 K; α₀ = 146, c_p = 2.6 | type 9 | f_w ≳ 5·10⁻³ |
| 10 | Ice VII (Bezacier) | BM3 (12.49, 20.15, 4); α₀ = 115.8, c_p = 2.3 | type 9 | f_w ≳ 0.02 |
| 11 | Ice X (Grande) | Vinet (10.18, 50.52, 4.5) | type 0 | f_w ≳ 0.3 (Earth-like ratio), ≳ 0.16 with a small mantle |
| −1 | Water (Valencia), Water SC (Mazevet), no phase | — | — | never from 218 K; failure, as Stage A's unported Fe/Si liquids |

**Alternative (not recommended).** Separate water EOS functions (`eos_press_w`, `eos_dP_w`, `eos_density_w`,
`eos_dTdm_w`), dispatched from `hydro_rhs`. This makes `hydro_rhs` and everything above it stale anyway (§2c), adds
four registered functions and departs from MAGRATHEA's one-EOS-type structure, which the Stage A extraction mirrors.

### 2b. New forward functions: none registered (recommended)

- **Water EOS and partials.** These become arms of the existing registered functions (2c), not new functions.
- **`find_phase_water_legacy`** is a control function. It returns an `int` decided on values, and it is ported into
  the unmarked helper `magrathea_find_phase` as `layer == 2`. There is nothing to differentiate, so it has no
  adjoint. The Dunaeva curve T(P) = a + bP′ + c ln P′ + d/P′ + e√P′ (P′ in bar) is evaluated there on values, and
  once more inside `integrate_layer`'s marked region as the differentiated boundary function (2c).
- **Option (decision B3).** Register the Dunaeva curve as a leaf (`water_melt_curve(P, which)`, `AAD_HD`, level 0)
  so that both uses share one differentiated definition. This adds one derivation (≈ $5), keeps `integrate_layer`
  shorter and gives the curve its own V1–V4. **Recommended: inline,** matching how Stage A writes its (linear)
  boundary curves inside `integrate_layer`.

### 2c. Changes to existing functions

| function | change | marked region changes? |
|---|---|---|
| `magrathea_find_phase` (unmarked helper) | `layer == 2`: port of `find_phase_water_legacy` (ids 7–11, −1) | not hashed |
| `eos_press` | rows 7–11; skip the Debye thermal pressure for thermal types 0 and 9 (MAGRATHEA's `Pth` returns 0) | **yes** |
| `eos_dP` | rows 7–11; ∂P/∂T = 0 and the cold-curve ∂P/∂ρ only, for types 0 and 9 | **yes** |
| `eos_density` | rows 7–11 (m_mol, V₀); after the Newton solve, type 9 with T > T₀: ρ·exp(−10⁻⁶·(1 + K₀′P/K₀)^(−ξ)·(α₀(T − T₀) + ½α₁(T² − T₀²))), ported as written (ξ = α₁ = 0 for both Bezacier rows) | **yes** |
| `eos_dTdm` | type 0 → 0 (MAGRATHEA's `derivs_m2/m3` set dT/dm = 0; returning 0 here keeps `hydro_rhs`'s text unchanged); type 9 → −10⁻⁷ α T G m/(4π r⁴ ρ c_p(T)) in MAGRATHEA's branch order (before the r < 1 test). α's P factor (1 + K₀′P/K₀)^(−ξ) is exactly 1 at ξ = 0, so the signature keeps no P (as Stage A dropped P for the Debye phases); documented | **yes** |
| `hydro_rhs` | none: water phases go through `eos_density`/`eos_dTdm` (outside-in dT/dx becomes −0.0 for type 0; values unchanged). Doxygen text updated above the marker | no |
| `rkf45_step`, `evolve_step` | none | no |
| `integrate_layer` | `layer == 2`; exact boundaries for the water switches actually crossed: vertical lines g = P[GPa] − P_b (Ih/Dummy 0.208566, Dummy/VI 0.6324, VI/VII at 2.216, VII/X 30.9) and the Dunaeva curve g = T − T_t2(P) for VI/VII below 2.216 GPa. The Newton slope takes ∂g/∂P from the curve's closed form. The Bezacier T₀ kink is **not** located (it is not a phase switch in MAGRATHEA; see 2e) | **yes** |
| `shot_residual` | θ gains `fm`: `shot_residual(Rp, Pc, Tc, M, fc, fm, Tsurf, P0, ode_tol, F[3])`. Layer masses (f_c M, f_m M, (1 − f_c − f_m) M). Third layer on both branches: outside-in water → mantle → core; inside-out core → mantle → water when the fitting mass lies there (f_w > 0.8). MAGRATHEA's massless-layer skip for mantle and water (§3). The fitting-mass shift over all layer boundaries, with the `int` `accumulate` latent bug kept | **yes** |
| `debye3`, `rkf45_hnew`, `mode8_loglik` | none | no |

### 2d. Stale adjoints (the prediction `check_stale.py` must reproduce after extraction)

- **Direct `STALE`, forward region changed (6):** `eos_press`, `eos_dP`, `eos_density`, `eos_dTdm`,
  `integrate_layer`, `shot_residual`.
- **`STALE (transitive)` (3):** `hydro_rhs`, `rkf45_step`, `evolve_step`. Their text is unchanged, but they depend
  on stale functions.
- **Not stale (3):** `debye3`, `rkf45_hnew`, `mode8_loglik`. They stay installed.
- **Re-derivation.** The `adjoint-registry` skill (frozen layer) says a transitively stale function is re-derived.
  So **9 functions** are re-derived, leaves first:

| batch | functions | reason |
|---|---|---|
| 1 | `eos_press`, `eos_dP` | direct |
| 2 | `eos_density`, `eos_dTdm` | direct |
| 3 | `hydro_rhs` | transitive |
| 4 | `rkf45_step` | transitive |
| 5 | `evolve_step` | transitive |
| 6 | `integrate_layer` | direct |
| 7 | `shot_residual` | direct |

The transitive three have unchanged forward text and signatures, so their installed Stage A adjoints remain correct
by composition. Re-deriving them costs ≈ $58 and ≈ 5 h. The alternative is to keep them and check them against the
Stage B hidden tests only; once the leaves are re-verified, `check_stale.py` clears transitive staleness by itself.
That departs from the skill's rule and leaves Tier D a mixed Stage A/B set (decision B4; **recommended: re-derive**,
as the rule says).

### 2e. Modifications of MAGRATHEA added in Stage B (documented as D3 items 17–19)

- **17 · Water boundaries located exactly.** As D3 item 12, extended to the water switches of 2c.
- **18 · Massless core not ported.** A coreless planet needs MAGRATHEA's central ball in mantle or water material
  (§3). It returns NaN, as Stage A did.
- **19 · The Bezacier T₀ kink is left as MAGRATHEA has it.** The integrand is C⁰ with a slope kink at 300 K. The
  derivative of the executed step sequence is exact almost everywhere, and a stage straddling T₀ adds an error of
  order the step error to the finite-difference comparison, measured in Part 2 at the wet point.
  - **If Part 2's checks leave the plateau there,** the remedy would be to locate the kink like a boundary. That
    would be a modification of MAGRATHEA's algorithm, which I would bring to you first.

Unchanged Stage A findings carry over: grid-snapped switches, rounding-dominated controller outputs, and replay of
discarded non-finite work (layer 4).

---

## 3. Massless layers and the faces of the simplex

**What MAGRATHEA does.** Every face solves in unmodified MAGRATHEA, and R is continuous across it:

| face | probe (M = 1.039) | R at the face | R at f = 10⁻¹² | one-sided slope near the face |
|---|---|---|---|---|
| f_water = 0 (Earth-like ratio) | skip: two layers | 0.9934306878 | 0.9934306878 | dR/df_w → **1.58** (10⁻⁹…10⁻⁴), 1.04 at 10⁻² |
| f_core = 0 (f_w = 0.069) | skip: centre in the mantle | 1.1139259341 | 1.1139259341 | dR/df_c ≈ −0.226 |
| f_mantle = 0 (f_w = 0.069) | skip: water on iron | 0.8661252376 | 0.8661252376 | dR/df_m ≈ +0.42 |

MAGRATHEA skips a layer whose mass is below 1 g (`M_Comp[i]*ME < 1`). Near a face the thin layer is integrated in
one or a few clipped steps (MAGRATHEA's first outside-in step at the surface is ≈ 5·10¹⁶ g, i.e. f ≈ 10⁻¹¹ of the planet). The derivative
is finite and continuous as f → 0⁺.

**What Stage B does at each face (recommended, decision B5):**

- **f_water → 0.** The shooting problem stays well posed: the water layer thins to one clipped step, then to the
  skip.
  - *Skip ported.* At f_water = 0 exactly, `shot_residual` takes the skip and **becomes Stage A's program bitwise**:
    with f_m = fl(1 − f_c), 1 − f_c − f_m is exactly 0 and M_tot is unchanged. So Stage A's primal and hidden points
    carry over as the f_w = 0 branch.
  - *Adjoint.* For f_w > 0 it gives the derivative with the thin layer present, and converges to the one-sided
    limit (1.58).
  - *At the face.* At f_w = 0 it gives the skip branch's derivative, a different branch that ignores the water
    layer's existence. It is not the one-sided derivative into the simplex.
- **f_mantle → 0.** The same skip is ported (water directly on iron, as MAGRATHEA does); the same statements hold.
- **f_core → 0.** Not ported: NaN (D3 item 18). C3's failure is now explicit instead of a side effect of
  M1 = 0.9·M_c = 0. For f_c > 0, however small, the central ball is min(10¹⁴ g, 0.9 M_c) of iron and the solve
  works (probed down to 10⁻¹²).
- **Inference domain.** The open simplex.
  - *Optimiser.* L-BFGS works in additive log-ratio coordinates u = (M, ln(f_c/f_w), ln(f_m/f_w)), or
    (M, logit f_w) at the Earth-like ratio. Faces are at infinity; nothing is clipped.
  - *Samplers.* A proposal with any f_i ≤ 0 has prior density zero and is **rejected before solving** (the C3
    correction). The uncorrected Mode 8 copy re-draws instead (its L = 3 rejection loop), which never lands on a
    face with probability > 0 but truncates the proposal (§5b).
  - *V1 stencils.* Only at points with every f_i ≥ 10³·h, and h ≤ 10⁻⁴. No stencil straddles a face; a centred
    stencil at a face would evaluate an infeasible f < 0, where MAGRATHEA's skip silently changes M_tot.
  - *Near faces.* Domain checks include near-face points (f_w, f_c, f_m = 10⁻³ in turn), and one V2/V3 hidden point
    at f_w = 0 exactly (the skip branch).

---

## 4. Tolerances and cost

### 4a. Measured noise (unmodified MAGRATHEA, `noise.jsonl`: 420 solves)

**Method.** 21-point fine grids at spacing 2·10⁻⁷ (relative in M, absolute in f_c and f_m) at two points: the
median (1.039, 0.307, 0.624) and "wet" (1.039, 0.20, 0.638: f_w = 0.162, ice above 300 K). The noise is the residual
from a least-squares quadratic.

| point | setting | max \|ΔR\| (R⊕), M / f_c / f_m | max \|Δ log 𝓛\| | wall per solve (load 20) |
|---|---|---|---|---|
| median | loose (fit 10⁻⁹, ODE 10⁻¹²) | 3.2e-13 / 3.7e-13 / 4.0e-13 | ≤ 5.9e-12 | 2.0 s |
| median | tight (10⁻¹² / 10⁻¹⁴, ode0 10⁻⁹, R_eps 10⁻⁷) | 3.6e-15 / 3.1e-15 / 2.9e-15 | ≤ 5.4e-14 | 4.4 s |
| wet | loose | 1.7e-11 / 4.7e-11 / 7.6e-12 | ≤ 1.8e-8 | 1.8 s |
| wet | tight | 1.2e-13 / 1.8e-13 / 2.6e-13 | ≤ 9.8e-11 | 5.1 s |

(log 𝓛 noise = |R − R_obs|/σ_R² × R noise; the wet point is off the ridge, R = 1.108, which amplifies it 370×.)

**Centred differences of R** (relative spread over h = 10⁻⁴…10⁻⁶):

| setting | median | wet |
|---|---|---|
| loose | ≤ 2.5·10⁻⁷ | ≤ 5·10⁻⁶ (at h = 10⁻⁶; ≤ 1.5·10⁻⁶ at h = 10⁻⁴…10⁻⁵) |
| tight | ≤ 8.5·10⁻⁸ | ≤ 1.7·10⁻⁷ |

At h ≤ 10⁻⁷ only the tight setting holds the plateau.

**The C3 premise does not hold for this configuration.** "Smooth only at fit 10⁻¹² / ODE 10⁻¹⁴, ≈ 20 s per
solve" was measured with `water_default`, which has SeaFreeze/IAPWS tables (C⁰ bilinear) and 106–257 switches per
solve. `water_legacy` is analytic with 3–4 switches. Here, at the loose setting, R is 10⁴× quieter than Stage A's
default-tolerance noise (3·10⁻⁹). A tight solve takes 3.2 s on an idle core (loose 1.5 s), not 20 s.

**What Part 2 re-measures.** Our pipeline (Brent round 1 + hybrids on the extracted `shot_residual`) has exact
boundaries, so its noise and times are measured again there. In Stage A it took about half MAGRATHEA's time, so I
expect ≈ 0.8 s loose, ≈ 1.6 s tight, and ≈ 1.3 s for a loose gradient.

### 4b. One tolerance per use (recommended, decision B6)

| use | setting | why | wall estimate |
|---|---|---|---|
| derivation tests (writers' and hidden, per function) | as Stage A: ode_tol 10⁻¹² for layers (10⁻¹⁴ for the inside-out core), 10⁻⁶ for the boundary-Newton case | per-function V1–V3; no fitting tolerance involved | seconds per test |
| domain checks (primal equivalence, h-sweeps 10⁻²…10⁻¹⁰, directions, event counts) | **tight** | the plateau must extend to h = 10⁻⁶–10⁻⁷ | ≈ 65 solves per point × ≈ 2–3 s ≈ 3 min; ≈ 15 points ≈ 1 h on one core |
| MAP (L-BFGS) | **loose** | log 𝓛 noise ≤ 2·10⁻⁸ ≪ any line-search decrease; AD gradient vs FD ≈ 10⁻⁷ | ≈ 20–60 gradient evaluations × ≈ 1.3 s per start |
| sampler and grid reference | **loose** | the same objective as the MAP (C3 decision 1); acceptance ratios need O(10⁻²) | §4c |

The domain checks also run the loose gradient at h ≥ 10⁻⁴, to show that the objective used for the MAP and the
sampler is on its own plateau.

### 4c. The sampler: loose tolerance, full length, Metropolis–Hastings (recommended)

- **No 28 h chain.** A C3-sized chain (4 × 5,000 steps) at the loose setting is 20,000 solves × ≈ 0.8–1.5 s ≈
  **4.5–8.3 core-h per variant**, i.e. ≈ 1.1–2.1 h wall with the 4 chains in parallel. Nothing needs shortening.
- **Variants:**
  - corrected sampler, broad prior;
  - corrected sampler, Earth-like ratio;
  - Mode 8's uncorrected L = 3 copy, broad prior.
  In total ≈ 14–25 core-h, ≈ 2 h wall on 12 cores.
- **Grid references:**
  - Earth-like (2-D in M, f_w): 61 × 61 = 3,721 solves ≈ 1–1.5 core-h.
  - Broad (3-D): 31 points in M × the interior nodes of a 31 × 31 simplex grid ≈ 15,000 solves ≈ 4–6 core-h
    (≈ 30 min on 12 cores).
- **HMC/NUTS (not recommended as the primary).** ≈ 10–20 leapfrog gradients per iteration × 2,000 iterations × 4
  chains × ≈ 1.3 s ≈ 30–60 core-h, several times the Metropolis–Hastings cost at 3 parameters. The brief allows it
  but does not require it. Offered as an optional later demonstration (decision B8).

---

## 5. Inference design (Part 2, for approval now)

### 5a. Priors and parameterisation (decision B7)

- **Broad.** Uniform on the open simplex in (f_c, f_m, f_w), flat in M. This is Mode 8's L = 3 target once its
  sampler is corrected. Rice's broad prior is over the *refractory* core fraction; as a sensitivity check (no new
  solves) I reweight the chain to a prior uniform in (f_c/(f_c + f_m), f_w), with weights ∝ 1/(1 − f_w).
- **Earth-like ratio.** f_c = 0.33(1 − f_w), f_m = 0.67(1 − f_w), f_w ~ U(0, 1), flat in M. θ is effectively
  (M, f_w); the three-parameter gradient is chained through.

### 5b. Samplers

The comparison copy of Mode 8's L = 3 sampler (`compfind.cpp` `metropolis_hastings`) has these properties:
- initial state (M_obs, c ~ U, m ~ U·(1 − c));
- mass proposed from N(M_obs, σ_M) independently of the current state;
- (f_c, f_m) random walk with N(0, 0.1) steps, **re-drawn until inside the simplex**.

The **corrected** variant changes three things:
1. the Hastings term for the independence mass proposal, as in C3;
2. an out-of-simplex proposal is rejected (prior density zero) instead of re-drawn;
3. no truncation, since the re-draw loop truncates the proposal to the simplex. Its normaliser Z(θ) depends on the
   current state near a face, which biases the chain toward the faces unless Z(θ)/Z(θ′) enters the ratio.
   Rejection removes the need.

The Earth-like setting uses the corrected sampler with a random walk in f_w; Mode 8 has no fixed-ratio option. For
both, the same diagnostics as C3: 4 × 5,000 steps, 1,000 warm-up, R̂ and bulk/tail ESS after Vehtari et al., and a
grid reference.

### 5c. The MAP: two data, three parameters

- **Earth-like.** Two parameters and two data. The MAP is the exact fit (M = M_obs, R = R_obs, log 𝓛 = 0), unique,
  as in C3. L-BFGS from ≥ 3 starts; Laplace curvature vs the chain covariance.
- **Broad.** With a flat prior, −log p = −log 𝓛 is minimised on a **curve**: M = M_obs, R(θ) = R_obs, the ridge of
  §1e. L-BFGS from different starts ends at different ridge points, all with log 𝓛 ≈ 0, and the Hessian has a zero
  eigenvalue along the ridge. I propose to report both of the following:
  1. **Density in θ, C3's convention (no Jacobian).** The ≥ 3 starts land on distinct ridge points, which documents
     the non-identifiability, together with the Hessian's eigenvalues.
  2. **Density in u, including ln(f_c f_m f_w) from the additive log-ratio Jacobian.** This is the density the
     sampler explores in u, with a unique interior mode. L-BFGS from ≥ 3 starts, its Laplace covariance in u
     compared with the chain's covariance of u.

### 5d. The comparison with Rice

Posterior f_w (median ± sd, 16/84 %) under both priors, against 16.2 % ± 9.9 % (broad) and 6.9 % ± 2.0 %
(Earth-like). Every difference in §1a is stated. The expected direction is a wider Earth-like posterior (the
independent Gaussians); it is not adjusted.

---

## 6. Hidden tests (designed now, frozen before the first run)

**Pattern as C1/C2:**
- scaled units (P in GPa, T in 10³ K, r in 10⁸ cm, m in 10²⁷ g, …; the Stage A units kept);
- `tests/adjoint/verify.hpp` drivers;
- 8 random points per spec;
- packs with the DESIGN §4 signature.

There are no template sizes or caps, so there is no "smallest" instantiation (as C2 found). The instantiations are
`double` with the specs below, and `float` is covered by the primal tests only (C1: meaningless below `eos_density`'s
10⁻¹¹ stop). V1 points are placed only where the step, iteration and switch counts are stable inside the stencil
(checked with the counts build); branch and count-change points are V2/V3 only.

**Re-freeze in place, as C2 did.** For the 9 re-derived functions, `study/hidden_tests/tierC/<name>_points.hpp` and
`test_<name>.cpp` get the Stage A points unchanged plus the Stage B points below. `SHA256SUMS` is re-frozen, and its
sha256 is recorded in PROTOCOL §13 before the first run. The three unchanged functions keep their files.
`hidden_verify.py --tier C` needs no change.

The Stage A records of the 9 functions (`study/results/runs/C/<name>/`, with `.hidden.json` and artefacts) move to
`study/results/stageA/runs/C/`, as the layer moves did. Otherwise `run_batch.sh` would skip Stage B repeats as
already recorded. `tierC_report.py` reads both places.

| function | Stage B specs added | V2/V3 points on (Stage B) | V1 |
|---|---|---|---|
| `eos_press` | phases 7–11 | η = 1; ∂/∂T ≡ 0 (V1 absolute branch); Vinet vs BM3 arms | every phase |
| `eos_dP` | (7–11) × (ρ, T) | ∂P/∂T ≡ 0 (exact zeros); η = 1 | every arm |
| `eos_density` | phases 7–11 | T = 300 K exactly (type-9 branch not taken), T = 300 ± 10⁻³ K; guess resets; the surface state (Ih, 10⁻⁵ GPa, 218 K) | ±5 K from T₀, both sides |
| `eos_dTdm` | phases 7, 9, 10 | type 0 → 0; type 9 at r = 0.5 cm and 1 cm (MAGRATHEA's branch order) | type 9 |
| `hydro_rhs` | (−1, 7), (−1, 9), (−1, 10), (−1, 11), (+1, 10) | isothermal and type-9 phases; 0.002 GPa either side of 0.208566 | clear of switches |
| `rkf45_step` | (−1, 10), (−1, 7) | an 8× step; a 10⁻³ step | typical steps |
| `evolve_step` | (0, 10⁻¹², −1, 10), (1, 10⁻⁸, −1, 7) | **EBADFUNC: an attempt whose stage density is NaN** (stage P < 0 near the surface, inside-out); rejections and retries; the final-step clip | clear of retries |
| `integrate_layer` | whole hydrosphere outside-in from the surface (Ih→Dummy→VI→VII, 3 located switches, 1e-12); VII→X (30.9 GPa); VI→VII curve at ode_tol 10⁻⁶ (boundary Newton); the T₀ = 300 K crossing in VII; inside-out water layer | **the EBADFUNC halving path** (inside-out to P_stop with a first step that overshoots to P < 0: the halving and the zero-seed skip of discarded NaN work, C2's gap); located water switches; the Dummy region | layers across located switches, counts stable |
| `shot_residual` | signature with `fm`; Tsurf 218 and 300 | x* at B1–B3 (below); **f_w = 0 exactly (skip branch = Stage A's x* points)**; f_m = 0 (skip); the fitting-mass shift at f_c ≈ 0.2 with water; fitting mass in the water (f_w > 0.8, inside-out into water) | at B1–B3 x* and a perturbed x |

**Coverage gap closed.** C2 recorded that the non-finite retry paths were never reached. They are now reached:
- evolve_step's EBADFUNC;
- integrate_layer's halving;
- a stage with non-finite density, which is exactly the evolve_step point (in V2/V3).

The test asserts the path was taken: the pack checks `status == 2` or a halving count > 0 in the forward, or the
point fails its own spec check.

**Before freezing (as `check.sh` in C2):**
- every spec passes V1–V3 through the real drivers with forward-mode reference adjoints;
- the `dual<double>` derivative is checked against `long double` differences at every V1 point;
- all tests compile against signature-only stubs.

Then `SHA256SUMS` is frozen.

**Nominal points (spec D6 analogue):**

| point | θ = (M, f_c, f_m) | what it reaches |
|---|---|---|
| B1, Rice median | (1.039, 0.307, 0.624) | Ih, Dummy, VI, VII; base 8.3 GPa, 277 K |
| B2, on the ridge, ice above 300 K | f_w ≈ 0.16, iron-rich | chosen in Part 2 so that R ≈ R_obs |
| B3, Ice X | (1.039, 0.10, 0.45) | base 40 GPa, 471 K |

Each gets a 7-point star (M ± 5 %, f_c ± 0.03, f_m ± 0.03), plus the near-face points of §3.

---

## 7. Auditor

The forward-code audit (`study/auditor/`) is a draft whose three decisions are still open in the handoff: one agent
or two, placement, and evaluation. **I will not run it unless you approve the proposal** (question at the
checkpoint). If approved for Stage B, it would audit the six changed forward regions before extraction is
registered. It must then be blinded like a derivation (snapshot without `study/`, faithful forwards only) and
scored against a ground-truth list fixed beforehand. That list has seven hazards:

1. the Dummy filler;
2. the T₀ kink;
3. the vertical-P and Dunaeva boundaries;
4. isothermal type-0 phases with dT/dm = 0;
5. `alpha()`'s P dependence dropped at ξ = 0;
6. massless-layer skips;
7. the `int` `accumulate`.

---

## 8. Run cost

C2's installed-layer costs for 5 repeats per function, with Stage B scaling:
- ×1.3 for the four EOS functions (five more phases, new branches);
- ×1.0 for the three with unchanged text;
- ×1.3 for `integrate_layer`;
- ×1.5 for `shot_residual`, whose C2 layer-3 cost with failures was $61.75.

| batch | functions | C2 $ (5 repeats) | Stage B estimate |
|---|---|---|---|
| 1 | `eos_press`, `eos_dP` | 11.80, 9.33 | 15, 12 |
| 2 | `eos_density`, `eos_dTdm` | 18.58, 9.10 | 24, 12 |
| 3 | `hydro_rhs` | 11.54 | 12 |
| 4 | `rkf45_step` | 15.73 | 16 |
| 5 | `evolve_step` | 30.41 | 30 |
| 6 | `integrate_layer` | 68.74 | 90 |
| 7 | `shot_residual` | 38.19 | 57 |
| | **9 functions, 45 runs** | 213 | **≈ $270** (range $220–$360 with C2-level failure rates in batches 6–7) |

- **Wall time.** ≈ 20 h. The batches run sequentially: C2's median minutes per run × 5 × 1.2.
- **Composite re-derivations.** `hydro_rhs`, `rkf45_step` and `evolve_step` are transitive only (≈ $58, §2d).
  `integrate_layer` and `shot_residual` are genuine.
- **Optional.** The `water_melt_curve` leaf (decision B3) adds ≈ $5.
- **Everything else in Part 2 is local compute** (§4), ≈ 1 day in total.

---

## 9. Proposed Stage B gate ("Gate C-B")

1. **Registry.** `check_stale.py` after extraction names exactly the 6 direct + 3 transitive adjoints of §2d, and
   nothing after installation.
2. **Verification.** Every re-derived function has a verified repeat installed (layer 4); pass rates, first
   APPROVEs and failures are reported.
3. **Hidden tests.** Every repeat passes the re-frozen hidden tests, including the non-finite retry points; any
   failure is reported as a post-hoc failure.
4. **Primal equivalence.** The EOS arms are bitwise equal to MAGRATHEA where the operation order is kept.
   `integrate_layer`/`shot_residual` are within the documented ode_tol bounds. The whole model at B1–B3 and their
   stars is within 10⁻¹² relative in R (tight). The f_w = 0 branch is bitwise equal to Stage A's `shot_residual`.
5. **Gradient.** At B1–B3, the near-face points and points in Ice VI/VII/X, the AD gradient is on the tight FD
   plateau for every parameter, ≥ 5 random directions agree, and event counts are recorded (any non-zero count
   explained).
6. **Inference.**
   - Earth-like MAP = exact fit from ≥ 3 starts.
   - Broad: ridge documented, u-density mode unique.
   - Chains: R̂ ≤ 1.01, bulk ESS ≥ 400 per parameter, chain vs grid within 3 MCSE.
   - The Rice comparison is reported, not gated.
7. **V4.** The changed `AAD_HD` functions pass on `build-cuda-nofmad` under max(1e-14, 10·d)·c.
8. **Judgement calls** reviewed by the experimenter.

---

## 10. Decisions for the checkpoint

| # | decision | recommendation |
|---|---|---|
| B0 | the auditor proposal: approve for Stage B? | your call (§7); without approval, not run |
| B1 | pinned v2 (Brg Oganov) vs publication-era Pv Dorogokupets | pinned v2; Pv_Doro median reported as sensitivity only |
| B2 | water phases as new ids 7–11 in the existing EOS functions vs separate water functions | new ids in the existing functions |
| B3 | Dunaeva curve inline in `integrate_layer` vs a registered leaf | inline |
| B4 | re-derive the transitive three vs keep their Stage A adjoints (hidden tests only) | re-derive (the registry rule) |
| B5 | faces: skip ported for mantle and water, massless core → NaN; inference on the open simplex | as §3 |
| B6 | tolerance per use | §4b: tight for domain checks, loose for MAP, sampler and grid |
| B7 | priors: broad = uniform simplex (with the refractory-cmf reweighting), Earth-like = f_c/(f_c + f_m) = 0.33 | as §5a |
| B8 | sampler: corrected MH, full length, loose; NUTS optional later | as §4c |
| B9 | broad-case MAP: report the ridge (θ-density) and the u-density mode | as §5c |
| B10 | Stage B gate | as §9 |
| B11 | Stage A records of the 9 functions move to `study/results/stageA/runs/C/`; hidden tests re-frozen in place | as §6 |

## 11. Judgement calls so far (Part 1)

1. **Probes on unmodified MAGRATHEA.** Its grid-snapped switches are measured; the extraction's noise and times are
   re-measured in Part 2.
2. **Noise estimator.** A 21-point grid at 2·10⁻⁷ spacing, residual from a least-squares quadratic; log 𝓛 noise
   computed from R through Mode 8's formula.
3. **Publication-era build.** `git archive` of old commits under `~/Downloads/magrathea_bisect/` with the same probe
   (`water_default` there, equal to today's `water_legacy` wherever our states go); the clone was not modified.
4. **Scan points.** The "wet" noise point (0.20, 0.638) is off the ridge (R = 1.108); it was chosen to cross T₀,
   not to fit.
5. **"Reached" thresholds in 2a and 1e** are interpolated (water-base pressure ≈ linear in f_w: 1.25 GPa at f_w = 0.01, 8.3 GPa at 0.069) from the 44-model probe at M = 1.039, not from a dense scan.

---

## 12. Part 2 record (Session C4, 2026-09-30; updated as the steps complete)

**Checkpoint decisions (experimenter, 2026-09-30):** B0–B11 approved as proposed. Auditor approved for Stage B
with the draft's defaults (one agent, two skills; before `/derive-adjoint`; evaluated outside the Tier A–C layer).
Audit decisions: D1 applied with the clamp widened to [−1, 2]; the 1 g skip kept, documentation corrected; no
optional departure from MAGRATHEA (N8, N11a, N11b, D6 kept); domain checks at the tight setting.

**Extraction** (`ed7c644`, `635b44a`), spec D3 items added for Stage B:
- **17 · Water boundaries located exactly** (as item 12): vertical lines P = 0.208566, 0.6324, 2.216, 30.9 GPa and
  the Dunaeva Ice VI|VII curve T = T_t2(P) below 2.216 GPa, chosen at the grid point.
- **18 · Massless core not ported** (NaN); the mantle and water skips (< 1 g) are MAGRATHEA's.
- **19 · The Bezacier 300 K kink is not located** (measured: layers crossing it differ from MAGRATHEA by up to
  144·ode_tol at ODE 1e-12; the domain gradient is not biased, only noisier at h ≤ 1e-6).
- **20 · The boundary solve takes at least one Newton step, s kept in [−1, 2]** (audit D1): the chord through a
  crossing step of at most M⊕·ode_tol made each switch's derivative a rounded difference quotient (error
  ∝ eps/ode_tol, present in Stage A too). Values move at rounding level.

**Primal regression:** `tests/primal/test_<name>_water.cpp` (7 files, golden rows of unmodified MAGRATHEA from
`study/tierC/stageB/golden_b.cpp`): ice arms of `eos_press`, `eos_dTdm`, `magrathea_find_phase` bitwise;
`eos_dP` 1.2e-10 vs MAGRATHEA's central differences, 1.2e-15 vs the dual tangent; `eos_density` 5e-16;
`hydro_rhs` 6e-16; layers 2·ode_tol below 300 K, up to 144·ode_tol across it; shots 210·ode_tol·max(1, |F|).
Whole model (`check_b equiv`, 25 points): R 9.3e-14 (tight), 6.2e-11 (loose). f_water = 0 reproduces Stage A's
`shot_residual` (bitwise before D1; within 0.2·ode_tol after it). `check_stale.py` after extraction: exactly the
6 direct + 3 transitive stale adjoints of §2d.

**Tolerances (finding, revises §4a).** Before D1 the implicit gradient drifted from the truth as the ODE tolerance
tightened (B1: 1e-7 at 1e-12, 5e-6–1.3e-4 at 1e-14; Stage A's two-layer program the same). With D1 it agrees with
central differences of the full solve to 1e-10–1e-8 at tight and 1e-8–2e-6 at loose (the 300 K kink's noise
limits B2/B3 at h ≤ 1e-6). fit 1e-12 with ODE 1e-12 is not usable (some solves fail to reach the fit).

**Hidden tests** re-frozen (sha256 of `SHA256SUMS` 56cd18c4…, PROTOCOL §13 and the amendment of 2026-09-30).

**Derivation batch:** `STAGE=B study/run_tierC.sh`, started 2026-09-30 06:52 UTC (7 levels, 45 runs).
