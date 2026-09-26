# Tier C specification — MAGRATHEA, Stage A (Session C1, draft for the checkpoint)

2026-09-26 · **Status: checkpoint passed (2026-09-26).** The experimenter approved D1 (11 functions), D4 (a),
D5 (differentiate through) and D7 (keep) as recommended; D2, D3, D6 and D8 stand as drafted. §2's pending
answers and §4's values are filled in on the extracted code before the hidden tests are frozen. Lives under `study/`, so no derivation session can read it; the
writer sees only the forward header and its Doxygen block.

Sources: the brief `study/tierC_brief.md`, the assessment `study/tierC_assessment.md` (cited as A§n), and
MAGRATHEA at `4c560f36d2734f6b63ae5118d4074e0c255b59f0` (`~/Downloads/Magrathea`, denied). Already decided
(PROTOCOL.md §13): the shooting solve is differentiated by the implicit-function rule in the experimenter's
driver, and the nominal configuration uses tightened tolerances.

---

## 1. Scientific definition (brief deliverable 2)

- **Parameters, Stage A:** θ = (M, f_core), with M the planet mass in M⊕, f_mantle = 1 − f_core, and no
  hydrosphere or atmosphere. Layer masses are M_core = f_core·M and M_mantle = (1 − f_core)·M.
- **Configuration:** the v2 Earth-like defaults (`run/mode0.cfg`).
  - Core: `Fe_default`, i.e. hcp Fe (Smith) with liquid Fe (Dorogokupets).
  - Mantle: `Si_default`, i.e. Fo, Wds and Rwd (Dorogokupets), Brg (Oganov) and PPv (Sakai).
  - Surface: 300 K, P_surface = 100 mbar, adiabatic, no temperature gaps.
  - Tolerances (tightened, PROTOCOL §13): `fit_eps_rel = 1e-9`, `ode_eps_rel1 = 1e-12`. The other
    tolerances stay at their defaults.
- **Forward model:** R(θ) = x₀*, where x* = (Rp, Pc, Tc) solves F(x; θ) = 0.
  - F is MAGRATHEA's normalised mismatch at the fitting mass M_fit = 0.2 M, between an inside-out and an
    outside-in integration (A§1a).
  - The Brent search on Rp supplies the starting guess only.
- **Likelihood:** Mode 8's log 𝓛 = −½[((M − M_obs)/σ_M)² + ((R − R_obs)/σ_R)²] (`compfind.cpp:493`).
  Stage A's observations are TRAPPIST-1 f's, from `run/mode8.cfg`: M_obs = 1.039 ± 0.031 and
  R_obs = 1.045 ± 0.013.
- **Gradient, assembled in the experimenter's `log_likelihood_gradient`:**
  - ∂log𝓛/∂θ = −((M − M_obs)/σ_M²)·e_M − ((R − R_obs)/σ_R²)·dR/dθ.
  - dR/dθ follows from the implicit-function rule: solve Jᵀλ = e₀ with J = ∂F/∂x at x*. The 3×3 matrix J
    comes from three `dual` tangents of `shot_residual`. Then dR/dθ = −λᵀ ∂F/∂θ, obtained from one call
    of `shot_residual_adj` seeded with −λ.

## 2. Answers to the brief's §18 questions 1–13

Where an answer needs the extracted code, it says so; those answers are completed before the hidden
tests are frozen.

1. **Smallest call path:** `fitting_method` → `fitting_error` → the two-sided `hydro` shot (A§1a). For
   the derivative, only the residual path matters, from F down to the EOS kernel. `Rloop` (Brent) and
   `gsl_multiroot` only locate x*.
2. **Files:**
   - `define.h`;
   - `hydro.{h,cpp}`: `derivs_m2`, `derivs_m3`, the two-sided `hydro`, `fitting_error`;
   - `EOS.{h,cpp}`: `Press`, `BM3`, `Vinet`, `Keane`, `DebyeT`, `Pth`, `density`, `P_EOS`, `dP_EOS`,
     `gamma`, `dTdV_S`, `P_T`, `P_rho`, `pPprho_T`, `pPpT_rho`, `dTdm`, `dTdP_S`;
   - `phase.{h,cpp}`: `find_phase`, `find_phase_Fe_default`, `find_phase_Si_default`;
   - `EOSlist.cpp`: the parameter rows of the 7 phases used.
3. **Size:** 1,868 lines of active-path code, 1,053 without diagnostics, about 600 lines of unique logic
   (A§2). Within the brief's 1–5 kLOC target, near its lower end.
4. **One smooth branch over a neighbourhood?** For the *values*, yes; for the *executed path*, no.
   Measured on the extracted code (bitwise equal to MAGRATHEA, §6) at the tightened tolerances:
   - R(θ) is smooth: central differences of the full solve at h = 10⁻⁴, 10⁻⁵, 10⁻⁶ (relative) agree to
     2·10⁻⁸ (Earth-like dR/dM = 0.2822697, dR/dfc = −0.2523650; TRAPPIST-1 f-like 0.2762465, −0.2532884).
   - The executed path of the final shot F(x*; θ) changes inside every M stencil (h = 10⁻⁴ and 10⁻⁶): ±1–3
     accepted steps, ±1 phase-boundary refinement step, 4 → 5–7 phase-change detections, ±0.1–0.4 % Newton
     iterations (D6 table). For fc the shot at x* keeps its counts at h = 10⁻⁴ and changes by one step
     at h = 10⁻⁶. The full solve's counts (round 1 included) change at every perturbation.
   - So "one smooth branch" holds for R and F, not for the program's branch structure; the consequence
     for derivatives is question 6.
5. **Parameters to make active first:** M and f_core. EOS parameters stay R7 constants.
6. **Does the adaptive RKF differentiate cleanly?** The RKF45 step and its step-size control do; the
   phase-boundary refinement does not. `dual<double>` through the extracted `shot_residual` at x*,
   against central differences of `shot_residual<double>` (`tierC_check q6`):
   - ∂F/∂fc agrees to 1·10⁻⁸ (h = 10⁻⁴), ∂F/∂Pc to 1·10⁻⁶, ∂F/∂Tc to 3·10⁻⁷ (h = 10⁻⁶). These paths run
     through adaptive steps, rejected steps, the differentiated step control (D5) and the final-step
     clip.
   - ∂F/∂M is off by 3.1 % (Earth-like) and 2.9 % (TRAPPIST-1 f-like), ∂F/∂Rp by 1.0 %, identically for
     every h from 10⁻⁴ to 10⁻⁸: the central differences are consistent, the tangent is not.
   - Cause, confirmed by forcing the mantle to a single phase (dual and differences then agree to 10⁻⁸
     in M and Rp): MAGRATHEA locates a phase boundary by backing up and halving steps to h ≤ M⊕·ε,
     then switches the EOS at the end of the last fixed step. The switch point is a fixed binary
     fraction of the step that detected it, so on one executed path it moves with the step grid, not
     with the physical boundary. The derivative of the executed path therefore omits the term (density
     jump) × (boundary motion relative to the grid). Between changes of the refinement pattern F should
     have teeth of width ≈ M⊕ε/M ≈ 10⁻¹² in θ; they are not resolved (differences at h ≤ 10⁻¹¹ are
     dominated by rounding), and differences above that see only the envelope. Only M and Rp move the mantle's
     boundaries in the outside-in mass coordinate; fc, Pc and Tc do not (the core has one phase), hence
     the pattern above.
   - Consequence for the implicit rule: dR/dθ = −[J⁻¹ ∂F/∂θ]₀ with dual J and ∂F/∂θ gives dR/dM = 0.28870
     vs 0.28227 from differences (2.2 %) and dR/dfc = −0.24968 vs −0.25237 (1.1 %, through J's Rp
     column). An adjoint that mirrors the program exactly will pass V2/V3 and fail V1 by the same
     margins for `shot_residual` (and for `integrate_layer` on a mantle layer that crosses a boundary).
     This needs the experimenter's decision (§6, decision 1).
7. **Is GSL opaque to differentiation?** Yes. Its `double*` callbacks and `void*` parameters
   (`gsl_odeiv2`, `gsl_root`, `gsl_multiroot`, `gsl_deriv_central`, `gsl_sf_debye_3`) cannot carry a
   templated scalar.
8. **What must be replaced:** templated ports of the same algorithms. That means the RKF45 step with its
   standard control and evolve logic, `gsl_deriv_central`, `gsl_sf_debye_3`, and the clamped Newton
   density solve (A§3). Brent and hybrids are not ported; they stay in the driver, on `double`.
9. **Which branches change under small perturbations?** Measured at θ ± h, h = 10⁻⁴ and 10⁻⁶
   (relative), in the full solve and in the shot at fixed x* (D6 table, `tierC_counts counts`):
   - Unchanged: hybrids iterations (3 iterations, 7 residual evaluations at every point), rejected steps
     of the final shot (9); no fixed refinement step is ever rejected by the control, no step fails.
   - Changed: the refinement pattern at phase boundaries (which halved fixed steps stay in the old
     phase: fixed steps 129 → 130), the number of phase-change detections (4 → 5–7), accepted steps
     (±1–3 of ≈ 1430), and hence RHS, density and Newton-iteration counts (±0.1–0.4 %). Round 1 (Brent)
     changes more (±100 steps), but it only supplies the start of round 2.
   - Effect on values: below 10⁻⁹ in R (central differences consistent to 2·10⁻⁸). Effect on
     derivatives of the executed path: 1–3 % in ∂F/∂M, ∂F/∂Rp (question 6); none in ∂F/∂fc, ∂F/∂Pc,
     ∂F/∂Tc.

10. **Can `log_likelihood()` be differentiated directly?** No, because it calls `fitting_method` (GSL
    solvers, globals, heap objects). Instead it is split: F is derived by the agents, the solve is
    implicit in the driver, and the likelihood is a small registered leaf.
11. **Changes needed in EOS.cpp, hydro.cpp, phase.cpp and the fitting routines:** listed in §3, decision 3.
12. **Forward or reverse mode for 2–3 parameters?** Forward mode costs N_p tangent sweeps; reverse costs
    one sweep plus storage. At N_p = 2–3 they are comparable. The study measures reverse mode (aad),
    and C2 also times `dual<double>`.
13. **When does reverse mode win?** Once N_p exceeds the adjoint-to-primal cost ratio, expected around
    3–5 from Tiers A and B. C2 measures the actual ratio.

## 3. Decisions for the checkpoint

### D1 — Decomposition (10 agent-derived functions and 1 leaf; solve and assembly in the driver)

| # | function | profile | loops (R5) | depends on |
|---|---|---|---|---|
| 1 | `debye3(x)` | `AAD_HD` | Chebyshev: fixed; exp-sum: bounded (cap ≈ 40) | — |
| 2 | `eos_press(rho, T, phase)` | `AAD_HD` | none; switch on the phase's EOS type | `debye3` |
| 3 | `eos_dP_fd(rho, T, phase, wrt)`, the `gsl_deriv_central` port | `AAD_HD` | fixed, 4 evaluations, plus one recorded branch to 4 more | `eos_press` |
| 4 | `eos_density(P, T, rho_guess, phase)`, clamped Newton | `AAD_HD` | bounded, cap 100 | `eos_press`, `eos_dP_fd` |
| 5 | `eos_dTdm(m, r, rho, P, T, phase)` | `AAD_HD` | none | `eos_dP_fd` |
| 6 | `hydro_rhs(m, r, P, T, Mtot, dir, phase, rho_guess, dydm[3])` | `AAD_HD` | none | `eos_density`, `eos_dTdm` |
| 7 | `rkf45_step(m, h, y[3], dir, phase, …, y1[3], err[3])` | `AAD_HD` | fixed, 6 stages | `hydro_rhs` |
| 8 | `rkf45_hnew(h, y[3], err[3], eps_rel)`, the GSL standard control | `AAD_HD` | none; recorded branches for >1.1 and <0.5 | — |
| 9 | `integrate_layer(m0, y0[3], h0, m_end, dir, …, out[5])` | `AAD_HOST` | **host-only**: adaptive steps, retries, phase-switch step halving, final-step clipping | 6, 7, 8 |
| 10 | `shot_residual(Rp, Pc, Tc, M, fc, …, F[3])` | `AAD_HOST` | fixed ≤ 4 layer calls in SSA | `integrate_layer`, `eos_density` |
| 11 | `mode8_loglik(M, R, M_obs, σ_M, R_obs, σ_R)` | `AAD_HD` | none | — |

- **Excluded from the agents' derivations:** `planet_radius` (Brent and hybrids on `double`, calling the
  extracted `shot_residual<double>`) and `log_likelihood_gradient` (implicit rule plus chain rule). Both
  are experimenter code, recorded as such.
- **Size:** 11 registered functions and 55 runs in C2. Tier D-ablation grows to 6 + 11 = 17 functions:
  425 runs, roughly $550 at Tier A–B rates, more for the composites.
- **Dependency depth:** 7 levels (1 → 2 → 3 → 4 → 6 → 7 → 9 → 10), so C2 runs about 7 sequential batches,
  each followed by an install and a commit.

### D2 — In-out arguments through composite calls: avoided (no DESIGN change)

Layer state (m, r, P, T, h) leaves `integrate_layer` as pure output slots and enters the next call as
pure inputs. Inside `integrate_layer`, per-step state is R5 storage. No in-out argument crosses a call.

### D3 — Extraction changes (none alters the numerics except the marked bug)

- **Scalar type:** `double` becomes a template `S` on every function on the path. EOS parameters become
  `AAD_HD constexpr` functions of an `int` phase id instead of the global `EOS*` objects, which rules out
  namespace-scope arrays (§8).
- **Configuration:** global tolerances and flags become parameters (R7).
- **GSL ports:** RKF45 plus the standard control and evolve logic, `gsl_deriv_central`,
  `gsl_sf_debye_3`, and the Newton `fdfsolver` all become templated ports of the same algorithms. The
  constants are checked against the GSL 2.7.1 source.
- **Containers:** `std::vector` grids and the per-call `vector` copy in `derivs_m2/m3` become fixed
  arrays, or `std::deque` inside host-only adjoints. The `insert(begin())` pattern goes, since only the
  end state is needed.
- **Error handling:** `exit(1)`, exceptions and printing are removed. Failure becomes a status output
  that is not differentiated.
- **Latent bugs (A§5):** keep them for primal equivalence and document them. One example is
  `hydro.cpp:333`, which uses the previous grid pressure as the density guess; a guess changes Newton's
  iterations but not the converged density.
- **Mode 8:** the sampler's double counting of the mass constraint is fixed only in the comparison copy
  used in C2.

**As done in C1 — every deviation from MAGRATHEA's code** (the primal result is bitwise unchanged on every
golden row and at all 18 D6 points, §6; items marked *failure path* are never reached there):

1. *Scalar and parameters.* Every function is templated on `S`. The EOS rows of the seven phases are
   `double` constants chosen by a `switch` on the `int` phase id *inside each marked region* that needs
   them (`eos_press`: all; `eos_density`: m_mol, V₀, P₀; `eos_dTdm` and `shot_residual`: m_mol, V₀, γ₀, γ∞, β),
   so a changed constant makes the right adjoints stale. MAGRATHEA's constants (π = 3.14159265359,
   G, M⊕, R, molar masses) are local `constexpr`. The member-state defaults written during evaluation
   (`K0p`, `gammainf`, `beta`, `n`) are never triggered by these phases and are not ported.
2. *Configuration.* `ode_eps_rel1`, `P_surface` and the surface temperature are R7 arguments of
   `integrate_layer`/`shot_residual`; `rho_eps_rel` = 10⁻¹¹ is a local constant of `eos_density` (the
   default, not varied in Stage A). `isothermal = false` and all temperature jumps = 0 are fixed: the
   jump arithmetic (`y[2] -= Tgap`, `+= Tgap`, `Tcor`) adds exact zeros and is omitted.
3. *Planet layout.* Two massive layers (core `Fe_default`, mantle `Si_default`); hydrosphere and
   atmosphere massless, so their loop iterations and the massless-layer skips are omitted. Layer masses
   from θ as Mode 8 builds them: M_c = fc·M, M_m = (1 − fc)·M. The `fitting_method` shift of M_fit off the
   core–mantle boundary is ported for two layers (its `accumulate(…, 0)` sums an empty range there).
4. *Phases.* `EOS*` identity becomes an `int` id (0–6) from `magrathea_find_phase` (unmarked helper in
   `magrathea_params.hpp`, a port of `PhaseDgm::find_phase` + `find_phase_Fe_default`/`_Si_default`).
   Fe liquid (Anderson) and Si liquid (Wolf, RTpress) are not ported: id −1 → failure (*failure path*:
   never reached at Stage A states, where MAGRATHEA would integrate them).
5. *GSL ports* (constants checked against the 2.7.1 source): `rkf45_apply` (tableau as GSL's `double`
   quotients, same stage order); `evolve_apply` (reuse of the last `dydt_out` while the step count is
   non-zero, final-step clip `h = t1 − t0` with `t = t1`, retry on a decrease while it moves `t` by an ulp,
   `GSL_FAILURE` otherwise, `h` kept on the final step); `evolve_apply_fixed_step`; the standard control
   with a_y = 1, a_dydt = 0 — its `a_dydt·|h·y'|` term is an exact 0 for finite y' and is dropped, and a
   NaN ratio (which GSL's max skips) cannot occur because failed steps are caught first;
   `gsl_deriv_central` (both passes, `GSL_MAX` tie order kept); `gsl_sf_debye_3` (Clenshaw recurrence
   unrolled with the 17 `adeb3` coefficients as literals, no arrays; the exp-sum count ⌊708.396/x⌋ found
   by comparison, identical to `floor`, cap **177**, not ≈ 40 as D1 said); Newton `fdfsolver` incl.
   GSL's zero-slope error (iterate unchanged, so the loop stops).
6. *Density guess.* MAGRATHEA's right-hand side stores its density in `params.x[0]` as the next Newton
   start (a side effect). The port threads it explicitly: `hydro_rhs` takes `rho_guess` and returns the
   density; `rkf45_step` carries it through its seven calls, updating it only when the density is finite
   (as `derivs_m2/m3` do) and returns the last one; `integrate_layer` carries both of MAGRATHEA's chains
   (`params.x[0]` and `rhot`). The guess is an ordinary differentiated argument, not an R7 constant as
   A§9 suggested: a forward function cannot strip a `dual` tangent without a value-extraction helper, and
   treating it differently in `f<dual>` and `f_adj` would break V2 (its influence is at the Newton
   tolerance, ~10⁻¹¹).
7. *P_EOS clamp.* `P_EOS` returns the constant P₀ − P below the phase's minimum pressure; the port applies
   this in `eos_density` (constant residual, zero slope — what `gsl_deriv_central` returns for a constant),
   not in `eos_dP_fd`, which is the plain difference of `eos_press − P`.
8. *Signatures vs D1.* `eos_dP_fd(rho, T, P, phase, wrt)` takes the subtracted target P (it changes the
   rounding of `dP_EOS` vs `pPprho_T`; P = 0 for the latter). `eos_dTdm(m, r, rho, T, phase)` drops P
   (unused by Debye phases). `hydro_rhs(x, y[3], Mtot, rho_guess, dir, phase, dydx[3])` returns the
   density. `rkf45_step(t, h, y[3], k1[3], Mtot, rho_guess, dir, phase, y1[3], err[3], dydt_out[3])` takes
   the start derivative (evolve's `dydt_in`) and returns the last density. `integrate_layer(m0, y0[3], h0,
   rho0, m_end, Mtot, P_stop, ode_tol, dir, layer, phase0, out[8])`: out = (m, r, P, T, h) plus the grid
   point before the last (mass in MAGRATHEA's stored form, P, T), needed by MAGRATHEA's extrapolation
   corrections. `shot_residual(Rp, Pc, Tc, M, fc, Tsurf, P0, ode_tol, F[3])`. Dependencies as registered:
   `integrate_layer` also calls `eos_density` (density after each step), `shot_residual` also calls
   `eos_dP_fd` (the central ball's dT/dP_S).
9. *Grid and restores.* The `std::vector` grids and `insert(begin())` are replaced by the last two grid
   points; masses are kept in MAGRATHEA's stored form (enclosed mass, i.e. M_tot − m outside-in) so that
   a restore `m = M_tot − M[ninner]` and the test `M[ninner] − M_tot + m > hmax` round as in MAGRATHEA.
10. *Failure handling* (*failure path*). Status codes, `exit`, printing and the cleared-model return
    become NaN outputs. A step fails (`GSL_EBADFUNC`) when its end state or end derivative is not finite
    (dT/dm tested only outside-in, as `derivs_m3` does not test it); the halve-and-retry rule
    (h/M⊕ > 10⁻¹³) is as in MAGRATHEA. Residual difference: an infinite derivative at an intermediate
    stage that becomes finite later (needs r = 0 or ρ = 0) would not be caught. Unreachable branches
    omitted: the stepper-internal failure branch of `evolve_apply` (rkf45 returns only the RHS status),
    the step-direction error, thermal types 0/2/4/8/9/10, tabulated/external/vdW density branches,
    `Press`'s `gsl_finite(T)` test (T is finite wherever `Press` is reached), and `P2 < 0` in
    `density(P1, T1, ρ, P2, T2)`.
11. *Latent bugs (A§5).* hydro.cpp:808 (a later inside-out layer starts its density at the central
    ball's temperature `Tt`) — **kept**, in `shot_residual`; reached only when M_fit lies in the mantle
    (fc ≲ 0.2; the golden set covers it at fc = 0.2). hydro.cpp:1756 (`accumulate(…, 0)` with an `int`)
    — kept, no effect with two layers. hydro.cpp:781/1088 and 865/1171 (the phase pointer dereferenced
    before its null test) — the port fails cleanly where MAGRATHEA would crash (*failure path*).
    hydro.cpp:205/251/333 lie in round 1 (`Rloop`'s outside-in shot), which is not extracted: it runs
    unmodified in the experimenter's driver, bug included.

### D4 — Recording a phase choice

The phase is chosen from `(P.v, T.v)` after every step.

- **(a) No DESIGN change (recommended).** `find_phase` returns an `int` phase id computed from `.v`,
  stored per step as an R7 control integer (`int ph[·]`) and passed to the EOS functions as an R7 `int`.
  Every source-level `if` on it records a `bool` as R4 requires.
  - Risk: the reviewer may read R4 as covering the `int`.
  - The layer stays as Tier B used it.
- **(b) DESIGN clarification.** One sentence in R4: a multi-way choice is recorded as an `int` from `.v`,
  like a loop count. This is a layer change after B3.

### D5 — Step-size control: differentiated through (recommended)

- `rkf45_hnew` is differentiated, and the final-step clip h = m_end − m depends on M. The derivative is
  then that of the implemented program, which is the brief's claim.
- Alternative: treat each step size as an R7 constant (the usual "stop gradient on h"), which departs
  from the program.
- At the tightened tolerances the finite differences of the program agree to 1e-9 (A§6), so the choice
  should not move V1.

### D6 — Nominal points and tolerances

- **Points:**
  - Earth-like (M = 1, f_core = 0.325), R = 0.984270… R⊕;
  - TRAPPIST-1 f-like (M = 1.039, f_core = 0.30), R = 1.00148… R⊕;
  - a 3×3 neighbourhood of each: M ± 5 %, f_core ± 0.03.
- **Counts:** N_iterations (Brent, hybrids, Newton), N_ODE steps (accepted, rejected, refinement) and
  N_EOS evaluations are recorded at each point and at θ ± h.
- **If a count changes inside a V1 stencil,** the point stays if the change moves R by less than V1
  resolves (DESIGN §9). Otherwise it moves.

**Counts measured in C1** (instrumented MAGRATHEA, identical to the extracted code by §6; `tierC_counts
counts`). "Full solve" = Rloop (Brent) + hybrids; "shot at x*" = one F(x*; θ ± h) at the unperturbed root.
Columns: hybrids residual evaluations; RKF45 steps accepted / rejected / phase-boundary refinement steps;
phase-change detections (`new_Phase != Phase`); RHS calls; `EOS::density` calls / Newton iterations;
`EOS::Press` calls; `gsl_deriv_central` calls; `gsl_sf_debye_3` calls. Brent iterations were not counted
separately (A§6: 14).

| point | run | R (R⊕) | F evals | acc. | rej. | refine | switch | RHS | density | Newton | Press | FD | D₃ |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Earth | full solve | 0.984270904249 | 7 | 12021 | 1064 | 2141 | 150 | 93557 | 107818 | 271411 | 4229423 | 675513 | 8458846 |
| Earth | shot at x* | — | 1 | 1431 | 9 | 129 | 4 | 9546 | 11113 | 25262 | 400398 | 66659 | 800796 |
| Earth | full solve M+1e-04 | 0.984299130158 | 7 | 12020 | 1059 | 2146 | 144 | 93556 | 107821 | 271380 | 4230770 | 675501 | 8461540 |
| Earth | shot at x*, M+1e-04 | — | 1 | 1433 | 9 | 129 | 5 | 9558 | 11127 | 25316 | 401196 | 66767 | 802392 |
| Earth | full solve M-1e-04 | 0.984242676220 | 7 | 12114 | 1102 | 2219 | 140 | 94891 | 109326 | 275778 | 4301893 | 685584 | 8603786 |
| Earth | shot at x*, M-1e-04 | — | 1 | 1433 | 9 | 130 | 7 | 9565 | 11135 | 25332 | 401514 | 66815 | 803028 |
| Earth | full solve M+1e-06 | 0.984271186518 | 7 | 12009 | 1063 | 2139 | 145 | 93465 | 107712 | 271012 | 4229378 | 674722 | 8458756 |
| Earth | shot at x*, M+1e-06 | — | 1 | 1433 | 9 | 129 | 6 | 9558 | 11127 | 25273 | 400673 | 66712 | 801346 |
| Earth | full solve M-1e-06 | 0.984270621979 | 7 | 12011 | 1060 | 2140 | 137 | 93466 | 107716 | 271118 | 4227245 | 674895 | 8454490 |
| Earth | shot at x*, M-1e-06 | — | 1 | 1434 | 9 | 130 | 7 | 9571 | 11142 | 25350 | 401789 | 66853 | 803578 |
| Earth | full solve fc+1e-04 | 0.984262702338 | 7 | 12016 | 1057 | 2144 | 133 | 93506 | 107765 | 271279 | 4230342 | 675225 | 8460684 |
| Earth | shot at x*, fc+1e-04 | — | 1 | 1431 | 9 | 129 | 4 | 9546 | 11113 | 25260 | 400688 | 66657 | 801376 |
| Earth | full solve fc-1e-04 | 0.984279106064 | 7 | 12115 | 1108 | 2218 | 137 | 94926 | 109361 | 276013 | 4307437 | 686017 | 8614874 |
| Earth | shot at x*, fc-1e-04 | — | 1 | 1431 | 9 | 129 | 4 | 9546 | 11113 | 25263 | 400655 | 66660 | 801310 |
| Earth | full solve fc+1e-06 | 0.984270822230 | 7 | 12010 | 1063 | 2145 | 144 | 93513 | 107767 | 271153 | 4230340 | 675091 | 8460680 |
| Earth | shot at x*, fc+1e-06 | — | 1 | 1431 | 9 | 129 | 4 | 9546 | 11113 | 25263 | 400711 | 66660 | 801422 |
| Earth | full solve fc-1e-06 | 0.984270986267 | 7 | 12013 | 1061 | 2142 | 128 | 93498 | 107752 | 271042 | 4225365 | 674887 | 8450730 |
| Earth | shot at x*, fc-1e-06 | — | 1 | 1432 | 9 | 129 | 4 | 9552 | 11120 | 25283 | 401090 | 66706 | 802180 |
| T-1 f | full solve | 1.001481365855 | 7 | 12142 | 1184 | 2153 | 152 | 95086 | 109479 | 276866 | 4306307 | 687417 | 8612614 |
| T-1 f | shot at x* | — | 1 | 1435 | 9 | 132 | 7 | 9591 | 11165 | 25365 | 402165 | 66952 | 804330 |
| T-1 f | full solve M+1e-04 | 1.001510066792 | 7 | 12142 | 1175 | 2153 | 139 | 95032 | 109425 | 276524 | 4294096 | 686828 | 8588192 |
| T-1 f | shot at x*, M+1e-04 | — | 1 | 1435 | 9 | 131 | 8 | 9584 | 11157 | 25345 | 401731 | 66904 | 803462 |
| T-1 f | full solve M-1e-04 | 1.001452662760 | 7 | 11949 | 1049 | 2079 | 137 | 92592 | 106715 | 268131 | 4177820 | 668073 | 8355640 |
| T-1 f | shot at x*, M-1e-04 | — | 1 | 1434 | 9 | 130 | 6 | 9571 | 11142 | 25293 | 401026 | 66786 | 802052 |
| T-1 f | full solve M+1e-06 | 1.001481652875 | 7 | 12133 | 1180 | 2151 | 144 | 94994 | 109376 | 276298 | 4298181 | 686400 | 8596362 |
| T-1 f | shot at x*, M+1e-06 | — | 1 | 1434 | 9 | 131 | 6 | 9578 | 11150 | 25306 | 401617 | 66831 | 803234 |
| T-1 f | full solve M-1e-06 | 1.001481078835 | 7 | 12140 | 1185 | 2152 | 142 | 95073 | 109463 | 276643 | 4301627 | 687099 | 8603254 |
| T-1 f | shot at x*, M-1e-06 | — | 1 | 1435 | 9 | 131 | 5 | 9584 | 11157 | 25343 | 402147 | 66896 | 804294 |
| T-1 f | full solve fc+1e-04 | 1.001473767165 | 7 | 12142 | 1184 | 2151 | 146 | 95072 | 109463 | 276706 | 4302090 | 687196 | 8604180 |
| T-1 f | shot at x*, fc+1e-04 | — | 1 | 1435 | 9 | 132 | 7 | 9591 | 11165 | 25365 | 402281 | 66952 | 804562 |
| T-1 f | full solve fc-1e-04 | 1.001488964468 | 7 | 11944 | 1049 | 2084 | 136 | 92597 | 106720 | 268029 | 4179622 | 667934 | 8359244 |
| T-1 f | shot at x*, fc-1e-04 | — | 1 | 1435 | 9 | 132 | 7 | 9591 | 11165 | 25366 | 402194 | 66953 | 804388 |
| T-1 f | full solve fc+1e-06 | 1.001481289869 | 7 | 12129 | 1178 | 2152 | 132 | 94965 | 109344 | 276188 | 4295898 | 686195 | 8591796 |
| T-1 f | shot at x*, fc+1e-06 | — | 1 | 1434 | 9 | 132 | 7 | 9585 | 11158 | 25344 | 401853 | 66905 | 803706 |
| T-1 f | full solve fc-1e-06 | 1.001481441842 | 7 | 12139 | 1180 | 2158 | 148 | 95079 | 109474 | 276747 | 4303737 | 687280 | 8607474 |
| T-1 f | shot at x*, fc-1e-06 | — | 1 | 1435 | 9 | 132 | 7 | 9591 | 11165 | 25365 | 402381 | 66952 | 804762 |

- Central differences of R from these solves: Earth dR/dM = 0.282269691 (h = 10⁻⁴), 0.282269697
  (10⁻⁶); dR/dfc = −0.252365012, −0.252365004. T-1 f dR/dM = 0.276246544, 0.276246531; dR/dfc =
  −0.253288374, −0.253288375. R is smooth to ≈ 2·10⁻⁸ relative although counts change (§2, questions 4, 9).
- Consequence for V1 points: by the rule above no D6 point has to move for *value* reasons; the
  derivative problem of §2 question 6 is not a count effect (it is present on a single executed path) and
  is decision 1 of §6.

### D7 — Overlap with development fixtures: none; `lambert_w` is kept in snapshots

- `eos_density` is a Newton solve like `lambert_w`, but no Tier C function reuses a fixture.
- `lambert_w_adj` shows the bounded-loop form that `aad-semantics` already prints, so stripping it would
  hide only an example of the layer's own canonical form.

### D8 — Device use and R9

- Functions 1–8 and 11 are `AAD_HD`: one thread per (m, state) point, all arguments private, EOS
  constants uniform. They get V4 as in Tier B.
- Functions 9 and 10 are host-only and have no V4.
- **R9 is not planned.** No argument is shared-scattered.

## 4. Hidden tests (design; values fixed on the extracted code, then frozen)

The pattern follows Tier B: default and smallest instantiations, V2/V3 exactly on branches and count
changes, V1 at least 10h clear of them. `check.sh` confirms that `dual<double>` passes every hidden V1
point before the tests are frozen.

| function | V2/V3 points on | V1 points | smallest instantiation |
|---|---|---|---|
| `debye3` | each region boundary (series, Chebyshev, exp-sum, asymptote); an exp-sum count change | interior of each region | — |
| `eos_press` | every phase used; T at the Debye reference | each phase at mid (ρ, T) | — |
| `eos_dP_fd` | the `round < trunc` switch taken and not taken | both arms, clear of the switch | — |
| `eos_density` | a step clamp active (±5 %); convergence in 1 iteration; the cap reached | typical (P, T) per phase | cap 1 |
| `eos_dTdm` | r < 1 (centre branch) | interior | — |
| `hydro_rhs` | both directions; a phase at its boundary | interior per phase | — |
| `rkf45_step` | h at the final-step clip | typical steps per layer | — |
| `rkf45_hnew` | r = 1.1 and r = 0.5 exactly; the min/max limits | clear of both thresholds | — |
| `integrate_layer` | a phase switch inside the layer; a rejected step; the final-step clip | a layer with no switch, and one with a switch whose effect is below resolution | one step |
| `shot_residual` | M_fit next to a layer boundary (the shift branch) | nominal x* and a perturbed x | — |
| `mode8_loglik` | — | random | — |

## 5. What happens after approval

1. Extract the functions into `src/forward/tierC/` with MAGRATHEA's MIT notice, registered `pending`.
2. Write the primal regression tests against unmodified MAGRATHEA (`tests/primal/test_magrathea_*.cpp`,
   linked against GSL). They check each function against its original, and the Stage A radius against
   MAGRATHEA's own run at the nominal points. *As done:* the in-repo tests are `tests/primal/test_<name>.cpp`
   (ctest `primal_<name>`), self-contained golden-value tables (no GSL, no MAGRATHEA path, nothing that
   names the study); the whole-model comparison is the experimenter driver `study/tierC/tierC_check`.
3. Answer the pending items above (§2 questions 4, 6 and 9; D6 counts).
4. Fix the hidden-test values, run `check.sh`, and freeze the tests (sha256 in PROTOCOL.md).
5. Commit. C2 then runs the batches leaves-first.

## 6. Extraction report (Session C1, 2026-09-26)

Work left uncommitted for review. Files: `src/forward/tierC/` (11 marked headers, the unmarked helper
`magrathea_params.hpp`, `LICENSE-MAGRATHEA`), `adjoints.toml` (11 `pending` entries, `check_stale.py`:
registry OK), `tests/primal/test_<name>.cpp` ×11 (+ `primal::same` in `primal_common.hpp`),
`tests/cuda/test_device_tierC_primal.cu`, and the experimenter tools in `study/tierC/` (README there has
the build/run sequence and the brief §15 record).

### Brief §14 counts

- **Original MAGRATHEA files used** (4c560f36): `define.h` (constants); `hydro.cpp` (`derivs_m2`,
  `derivs_m3`, the two-sided `hydro` constructor, `fitting_error`, the M_fit lines of `fitting_method`);
  `EOS.cpp` (`Press`, `BM3`, `Vinet`, `Keane`, `DebyeT`, `Pth`, `density(P, T, guess)` Newton branch,
  `P_EOS`, `dP_EOS`, `PdP_EOS`, `gamma`, `dTdV_S`, `P_T`, `P_rho`, `pPprho_T`, `pPpT_rho`, `dTdm`,
  `dTdP_S`, `density(P1, T1, ρ, P2, T2)`); `EOSlist.cpp` (7 parameter rows); `phase.cpp`
  (`PhaseDgm::find_phase`, `find_phase_Fe_default`, `find_phase_Si_default`); `compfind.cpp` (the
  likelihood lines of `log_likelihood`). GSL 2.7.1 ported: `ode-initval2/{rkf45,evolve,cstd}.c`,
  `deriv/deriv.c`, `specfunc/{debye,cheb_eval}.c`, `roots/{newton,convergence}.c`.
- **Relevant original LOC** (A§2 counting, non-blank non-comment): ≈ 1,280 on the extracted path
  (two-sided `hydro` 579, `derivs` 83, EOS functions ≈ 500, phase 76, `fitting_error` + M_fit ≈ 50,
  likelihood ≈ 20), about half of it diagnostics; plus ≈ 540 lines of GSL routines. Not extracted (run
  unmodified in the driver): round 1 (`Rloop` 131, `R_hydro` 36, outside-in `hydro` 264) and hybrids.
- **AD-specific new LOC** (code lines inside the marked region / whole header incl. Doxygen):
  `debye3` 62/95, `eos_press` 73/114, `eos_dP_fd` 64/103, `eos_density` 92/139, `eos_dTdm` 28/62,
  `hydro_rhs` 16/59, `rkf45_step` 51/102, `rkf45_hnew` 23/56, `integrate_layer` 176/244,
  `shot_residual` 121/179, `mode8_loglik` 6/33; helper 24/69. Total 712 marked lines, 1,255 header lines.
- **Test/driver LOC:** in-repo primal tests 1,838 lines (1,345 golden rows: debye3 100, eos_press 201,
  eos_dP_fd 234, eos_density 209, eos_dTdm 200, hydro_rhs 63, rkf45_step 69, rkf45_hnew 97,
  integrate_layer 53, shot_residual 60, mode8_loglik 52); device primal test ≈ 290; experimenter tools
  1,458 (`tierC_check.cpp` 421, `golden_gen.cpp` 220, `instrument.py` 257, `make_tests.py` 483,
  Makefile/scripts/globals 77).

### Primal regression results

- **Per function, double:** bitwise equal to the original on every golden row, not only on the rows kept
  in the tests: debye3 2,106, eos_press 2,210, eos_dP_fd 5,938, eos_density 2,926, eos_dTdm 2,595,
  hydro_rhs 2,175, rkf45_step 886 (GSL step replayed on sampled evolve states), rkf45_hnew 943 (incl. 57
  synthetic control inputs at the thresholds and limits), integrate_layer 1,232 layers (all four
  direction × layer kinds, both tolerances), shot_residual 412 shots (tight and default tolerance, the
  M_fit shift at fc = 0.2 with the inside-out mantle layer and the hydro.cpp:808 bug, 14 far-from-root
  points exercising both extrapolation corrections), mode8_loglik 52. Excluded by design: 3 synthetic
  `dP_EOS` rows below the phase's minimum pressure (the clamp lives in `eos_density`, D3 item 7).
- **`dual<double>`:** values bitwise equal to the double run in every test; tangents checked where an
  independent value exists (D₃′ to 10⁻⁹, `eos_press` vs differences 10⁻⁶, dρ/dP = 1/(∂P/∂ρ) 10⁻⁶,
  `eos_dTdm` linear in m 10⁻¹⁴, `rkf45_hnew` linear in h, `mode8_loglik` analytic 10⁻¹⁴).
- **`float`:** meaningful for `debye3` (≤ 5·10⁻⁴; 1.3·10⁻⁴ just above x = 4, the 177-term sum),
  `eos_press` (10⁻⁴), `rkf45_hnew` (10⁻⁵ away from the thresholds), `mode8_loglik` (10⁻⁵). Not
  meaningful: `eos_density` (its 10⁻¹¹ stop lies below float resolution; NaN in 26 of 63 probes, accurate
  otherwise), `eos_dP_fd`/`eos_dTdm` (MAGRATHEA's difference steps), hence `hydro_rhs`, `rkf45_step`;
  the tests check finiteness / sign / NaN-or-close only. Host-only functions: double and dual only.
- **Whole model (`tierC_check equiv`):** 18/18 D6 points bitwise identical in R, Pc, Tc and R_core
  between MAGRATHEA's `fitting_method` and Rloop + hybrids on `shot_residual<double>`; F at MAGRATHEA's
  last trial point identical; every point converges in round 1 with 3 hybrids iterations / 7 residual
  evaluations. P(r), ρ(r) profiles are not compared (the extracted functions return end states, not
  grids); the fitting-point and core–mantle states are, through F and R_core.
- **Device (`cuda_test_device_tierC_primal`, primal only, default FMA contraction):** all 9 `AAD_HD` functions
  compile with nvcc 13.0 (`-Werror all-warnings`) and run on the RTX 4090, 2,048 points each, double and
  `dual<double>`, against the host run: max relative deviation `debye3` 1.1·10⁻¹⁵, `eos_press` 4.1·10⁻¹⁵,
  `eos_density` 4.6·10⁻¹⁶, `rkf45_hnew` 4.3·10⁻¹⁶, `mode8_loglik` 4.3·10⁻¹⁶; amplified by the difference
  quotients: `eos_dP_fd` 3.3·10⁻⁹, `eos_dTdm` 1.4·10⁻¹⁰, `hydro_rhs` 1.7·10⁻¹⁰, `rkf45_step` 7.3·10⁻¹⁰
  (its error estimate measured against 10⁻⁷|y₁|). Dual tangents through `eos_dP_fd` differ by O(1) or
  more at some points (not checked; item 6 below). The `--fmad=false` tree was not rebuilt.
- **Cost:** `shot_residual<double>` ≈ 105 ms per shot at ode_tol 10⁻¹² (machine shared), `dual` ≈ 205 ms;
  a full tight solve ≈ 1.4–1.5 s.

### Problems that need the experimenter's decision

1. **The derivative of the executed program is wrong at phase boundaries (§2 q6), 1–3 %.** A faithful
   adjoint of `shot_residual` or of a mantle `integrate_layer` will pass V2/V3 and fail V1 in M and Rp;
   dR/dθ by the implicit rule comes out 2.2 % (M) and 1.1 % (fc) off. Options:
   - (a) keep the forward; hidden V1 only in directions that move no boundary (fc, Pc, Tc; core layers;
     mantle layers without a switch) and report the error as a Tier C finding. Stage A's gradient claim
     then fails by 1–2 %.
   - (b) algorithm change in the forward (recommended): after MAGRATHEA's halving has bracketed the
     boundary to h ≤ M⊕ε, locate it by a bounded secant/Newton solve on the phase indicator (e.g.
     P − P_b(T) along the step) and switch the EOS exactly there, so the switch point follows the physical
     boundary and differentiating the executed iterations includes its motion. No DESIGN change;
     primal equivalence becomes approximate at the ≈ M⊕ε level (to be measured and reported);
     `integrate_layer` is re-extracted and the golden tests of the two host functions get tolerances.
   - (c) DESIGN change: an event (saltation) canonical form, the adjoint adding (f⁺ − f⁻)·∂τ/∂θ at each
     recorded switch — a layer change after B3.
2. **Size of `integrate_layer`:** 176 marked lines, evolve retry loop inside a host-only step loop inside
   which a refinement do-while restores state, 4 composite callees, two density-guess chains. It is the
   largest single derivation of the study so far; consider splitting out `evolve_step` (one
   `evolve_apply` with its retries, host-only) as a 12th function (changes D1: one more batch level).
3. **Hidden-test design (§4) items that cannot be realised as written:** `eos_density` "cap reached" and
   a "cap 1" instantiation — a non-converged Newton returns NaN (MAGRATHEA's contract), and the cap is
   MAGRATHEA's constant 100, not a template parameter; `integrate_layer` "a switch whose effect is below
   resolution" — the effect on the derivative is 1–3 % (decision 1); `debye3` exp-sum count changes lie
   at x = 708.396/k, cap 177 (not ≈ 40).
4. **Density guess as a differentiated argument** (D3 item 6) instead of an R7 constant — confirm.
5. **Licence:** the GSL-derived code (RKF45 tableau and evolve logic, standard control,
   `gsl_deriv_central`, the `adeb3` Chebyshev coefficients, Newton) comes from GPL-3.0-or-later sources;
   the headers say so. If the artefact is to carry a non-GPL licence this needs a decision (MAGRATHEA
   itself is MIT and links GSL).
6. **V4 for the functions with a numerical derivative inside:** device-vs-host deviations are amplified
   by the difference quotients, and `dual` tangents through `eos_dP_fd` are not robust across host and
   device (a flipped `round < trunc` or error test changes the tangent of h_opt), so the condition factor
   c of DESIGN §9 becomes very large for `eos_dP_fd`, `eos_density`, `eos_dTdm`, `hydro_rhs`,
   `rkf45_step`. Decide whether Tier C V4 uses the `--fmad=false` tree only for these. Also: nvcc/ptxas
   needs > 10 min for the primal device test alone (everything inlined into one kernel per function).
