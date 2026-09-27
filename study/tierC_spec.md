# Tier C specification — MAGRATHEA, Stage A (Session C1, draft for the checkpoint)

2026-09-26 · **Status: checkpoint passed (2026-09-26); extraction done, post-extraction decisions (PROTOCOL §13)
implemented (D1 now 12 functions, D3 items 12–14, §2, §4, §6 updated).** The experimenter approved D1 (11 functions), D4 (a),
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
   - R(θ) is smooth: central differences of the full solve at h = 10⁻⁴, 10⁻⁵, 10⁻⁶ (relative) agree to
     ≈ 2·10⁻⁸ (Earth-like dR/dM = 0.2822697, dR/dfc = −0.2523650; TRAPPIST-1 f-like 0.2762465, −0.2532884),
     both for MAGRATHEA and for the extracted code with exact boundaries.
   - The executed path of the final shot F(x*; θ) changes inside most stencils: MAGRATHEA ±1–3 accepted
     steps, ±1 refinement step, 4 → 5–7 phase-change detections, ±0.1–0.4 % Newton iterations (D6 table);
     the extracted code with exact boundaries ±1–2 accepted steps and ±1 refinement step, always exactly
     4 switches (question 9). Their effect on F and R is at the ODE tolerance (≈ 10⁻¹²).
5. **Parameters to make active first:** M and f_core. EOS parameters stay R7 constants.
6. **Does the adaptive RKF differentiate cleanly?** Yes, once phase switches sit on the phase
   boundary; not in MAGRATHEA's own algorithm, which is the documented finding.
   - **Finding (faithful port, commit 58b9137; reproducible as `study/tierC/build/tierC_check_faithful
     q6`).** `dual<double>` through `shot_residual` at x*: ∂F/∂fc, ∂F/∂Pc, ∂F/∂Tc agree with central
     differences to 1·10⁻⁸…3·10⁻⁷, but ∂F/∂M is off by 3.1 % (Earth-like) / 2.9 % (TRAPPIST-1 f-like)
     and ∂F/∂Rp by 1.0 %, identically for every h from 10⁻⁴ to 10⁻⁸; the implicit dR/dθ is off by
     2.2 % / 2.1 % (M) and 1.1 % / 1.0 % (fc). Cause: MAGRATHEA halves the step that detects a phase change
     until it is ≤ M⊕·ε and switches the EOS at the end of the step that finally crosses, so the switch
     sits on the step grid, not on the boundary; on one executed path it moves with the grid, and the
     derivative misses (density jump) × (boundary motion). R(θ) is a fine staircase (teeth ≈ M⊕ε/M ≈
     10⁻¹² wide, below finite-difference resolution) whose envelope the differences see. Only M and Rp
     move the mantle boundaries in the outside-in mass coordinate (the core has one phase). Forcing a
     single mantle phase makes dual and differences agree to 10⁻⁸.
   - **Exact boundaries (the extracted code since the post-extraction decision, D3 item 12).** After
     MAGRATHEA's halving, the crossing step is cut where the phase-diagram curve g(P, T) = 0 (chord +
     bounded Newton on the step fraction), so the switch follows the boundary and its motion is
     differentiated. `tierC_check q6`, ode_tol 10⁻¹², fit 10⁻⁹:

     | quantity | Earth-like: dual vs central (h = 10⁻⁴ / 10⁻⁵ / 10⁻⁶) | TRAPPIST-1 f-like |
     |---|---|---|
     | ∂F/∂M | 2.7·10⁻⁷ / 3.1·10⁻⁷ / 8.8·10⁻⁷ | 5.7·10⁻⁷ / 5.1·10⁻⁷ / 5.3·10⁻⁷ |
     | ∂F/∂fc | 9.9·10⁻⁹ / 1.7·10⁻⁷ / 3.5·10⁻⁷ | 8.3·10⁻⁹ / 1.2·10⁻⁷ / 5.5·10⁻⁸ |
     | ∂F/∂Rp, ∂F/∂Pc, ∂F/∂Tc (h = 10⁻⁶) | 7.5·10⁻⁸, 2.4·10⁻⁶, 7.5·10⁻⁷ | 2.9·10⁻⁷, 2.9·10⁻⁷, 4.2·10⁻⁷ |
     | dR/dM implicit vs full-solve differences | 2.5·10⁻⁷ / 2.6·10⁻⁷ / 2.8·10⁻⁷ | 3.8·10⁻⁷ / 3.8·10⁻⁷ / 4.5·10⁻⁷ |
     | dR/dfc implicit vs full-solve differences | 7.9·10⁻⁸ / 8.2·10⁻⁸ / 9.1·10⁻⁸ | 1.5·10⁻⁷ / 1.6·10⁻⁷ / 2.8·10⁻⁸ |

     (max relative difference over the three components of F). Implicit dR/dM = 0.28226976 (Earth-like),
     0.27624644 (TRAPPIST-1 f-like); dR/dfc = −0.25236499, −0.25328841. Everything is within V1's 10⁻⁶
     except ∂F/∂Pc at h = 10⁻⁶ on the Earth-like point (2.4·10⁻⁶; 1.4·10⁻⁶ at h = 10⁻⁶ in the faithful run,
     so it is difference noise: F is ≈ 10⁻¹¹ and Pc enters through ≈ 10⁵ steps; at h = 10⁻⁶ relative the
     change of F is ≈ 10⁻⁷ against ≈ 10⁻¹³ of step-count noise). The remaining 10⁻⁷ level is the ODE
     tolerance acting through step-count changes inside the stencil (question 9).
   - **C2 (analytic EOS partials, D3 item 15; step-size control not differentiated, D3 item 16, D5).**
     `tierC_check q6` again, same settings (Earth-like / TRAPPIST-1 f-like, h = 10⁻⁴ / 10⁻⁵ / 10⁻⁶):
     ∂F/∂M 4.3·10⁻⁸ / 6.0·10⁻⁸ / 9.2·10⁻⁸ and 5.4·10⁻⁷ / 4.7·10⁻⁷ / 5.2·10⁻⁷; ∂F/∂fc ≤ 9.9·10⁻⁹ and
     ≤ 5.0·10⁻⁸; ∂F/∂Rp, ∂F/∂Pc, ∂F/∂Tc (h = 10⁻⁶) 8.6·10⁻⁸, 1.1·10⁻⁸, 2.2·10⁻⁷ and 7.7·10⁻⁷, 5.6·10⁻⁹,
     1.1·10⁻⁷; implicit dR/dM vs full-solve differences 4.4·10⁻⁸ / 4.3·10⁻⁸ / 4.3·10⁻⁸ and
     2.9·10⁻⁷ / 2.8·10⁻⁷ / 2.6·10⁻⁷; dR/dfc 1.1·10⁻⁷ / 1.1·10⁻⁷ / 4.9·10⁻⁸ and 7.9·10⁻⁷ / 8.0·10⁻⁷ /
     8.1·10⁻⁷. Implicit dR/dM = 0.28226968, 0.27624662; dR/dfc = −0.25236498, −0.25328857. The noisy
     ∂F/∂Pc of the Earth-like point is gone (it came from the central differences in dT/dm). The
     largest entries (TRAPPIST-1 f-like, 5–8·10⁻⁷, 4·10⁻⁷ before the controller change) are the
     derivative at the executed step sequence: a clipped final step's local error changes with its
     length, so the frozen-step derivative and the differences of the whole program differ by about
     ode_tol·M/h_last; `double` and `long double` runs, which take different step sequences, differ by
     the same amount (5·10⁻⁸–3.5·10⁻⁷ in ∂F/∂M at x*).
7. **Is GSL opaque to differentiation?** Yes. Its `double*` callbacks and `void*` parameters
   (`gsl_odeiv2`, `gsl_root`, `gsl_multiroot`, `gsl_deriv_central`, `gsl_sf_debye_3`) cannot carry a
   templated scalar.
8. **What must be replaced:** templated ports of the same algorithms. That means the RKF45 step with its
   standard control and evolve logic, `gsl_deriv_central`, `gsl_sf_debye_3`, and the clamped Newton
   density solve (A§3). Brent and hybrids are not ported; they stay in the driver, on `double`.
9. **Which branches change under small perturbations?** At θ ± h, h = 10⁻⁴ and 10⁻⁶ (relative):
   - MAGRATHEA (D6 table, `tierC_counts counts`): hybrids iterations never change (3 iterations, 7
     residual evaluations); rejected steps of the final shot stay at 9 and no fixed step is ever rejected;
     the refinement pattern (fixed steps 129 ↔ 130), the phase-change detections (4 → 5–7: a grid-snapped
     switch can be detected again) and the accepted steps (±1–3 of ≈ 1430) change, hence RHS, density and
     Newton counts (±0.1–0.4 %). Round 1 changes by ≈ 100 steps but only starts round 2.
   - Extracted code with exact boundaries (shot at x*, scratch-instrumented copy): always exactly 4
     switches (Fo→Wds→Rwd→Brg→PPv outside-in; the core has one phase), each located by the chord alone
     (0 Newton iterations: the chord meets |g| ≤ 10⁻¹³ of its terms on a step ≤ M⊕ε; at ode_tol 10⁻⁶ one
     Newton iteration per switch runs), no unbracketed switch; accepted steps 1431–1434 and fixed steps
     129–132 still vary by ±1–2 inside the stencils.
   - Effect: values below 10⁻⁹ in R in both codes; derivatives 1–3 % off in MAGRATHEA's algorithm
     (question 6), ≤ 9·10⁻⁷ with exact boundaries.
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

### D1 — Decomposition (12 registered functions; solve and assembly in the driver)

As extracted (post-extraction decision of 2026-09-26: `evolve_step` split out of `integrate_layer`; the
checkpoint table had 11 functions). Signatures as in the headers (D3 item 8).

| # | function | profile | loops (R5) | depends on | level |
|---|---|---|---|---|---|
| 1 | `debye3(x)` | `AAD_HD` | Chebyshev: unrolled; exp-sum: bounded, count ⌊708.396/x⌋ ≤ **177** | — | 0 |
| 2 | `eos_press(rho, T, phase)` | `AAD_HD` | none; branch on the phase's EOS type | `debye3` | 1 |
| 3 | `eos_dP(rho, T, phase, wrt)`, analytic ∂P/∂ρ\|_T or ∂P/∂T\|_ρ (C2; replaces `eos_dP_fd`, D3 item 15) | `AAD_HD` | none; branch on the EOS type and on `wrt` | `debye3` | 1 |
| 4 | `eos_density(P, T, rho_guess, phase)`, clamped Newton | `AAD_HD` | bounded, cap 100 (non-convergence → NaN) | `eos_press`, `eos_dP` | 2 |
| 5 | `eos_dTdm(m, r, rho, T, phase)` | `AAD_HD` | none; centre branch | `eos_dP` | 2 |
| 6 | `hydro_rhs(x, y[3], Mtot, rho_guess, dir, phase, dydx[3])` → ρ | `AAD_HD` | none | `eos_density`, `eos_dTdm` | 3 |
| 7 | `rkf45_step(t, h, y[3], k1[3], Mtot, rho_guess, dir, phase, y1[3], err[3]`\*`, dydt_out[3])` → ρ | `AAD_HD` | fixed, 6 stages + end derivative | `hydro_rhs` | 4 |
| 8 | `rkf45_hnew(h, y[3], err[3], eps_rel)` | `AAD_HD` | none; branches r > 1.1, r < 0.5 | — | 0 |
| 9 | `evolve_step(t0, y0[3], h, t1, dydt_in[3], reuse, rho_guess, Mtot, eps_rel, dir, phase, y[3], dydt_out[3], t, h_next`\*`, status`\*`)` → ρ | `AAD_HOST` | **host-only**: rejected-attempt retries (GSL `evolve_apply`), final-step clip | `hydro_rhs`, `rkf45_step`, `rkf45_hnew` | 5 |
| 10 | `integrate_layer(m0, y0[3], h0, rho0, m_end, Mtot, P_stop, ode_tol, dir, layer, phase0, out[4], ctl[4]`\*`)` | `AAD_HOST` | **host-only**: step loop, phase-switch halving with fixed steps; boundary solve bounded (chord + ≤ 8 Newton) | `evolve_step`, `hydro_rhs`, `rkf45_step`, `rkf45_hnew`, `eos_density` | 6 |
| 11 | `shot_residual(Rp, Pc, Tc, M, fc, Tsurf, P0, ode_tol, F[3])` | `AAD_HOST` | ≤ 2 + 2 layer calls in SSA | `integrate_layer`, `eos_density`, `eos_dP` | 7 |
| 12 | `mode8_loglik(M, R, M_obs, σ_M, R_obs, σ_R)` | `AAD_HD` | none | — | 0 |

- **Excluded from the agents' derivations:** `planet_radius` (Brent and hybrids on `double`, calling the
  extracted `shot_residual<double>`) and `log_likelihood_gradient` (implicit rule plus chain rule). Both
  are experimenter code, recorded as such.
- **Size:** 12 registered functions and 60 runs in C2. Tier D-ablation covers 6 + 12 = 18 functions.
- **Dependency depth:** as extracted, 9 levels (0–8; longest chain debye3 → eos_press → eos_dP_fd →
  eos_density → hydro_rhs → rkf45_step → evolve_step → integrate_layer → shot_residual), so C2 runs 9
  sequential batches, each followed by an install and a commit. Since `eos_dP` (C2) depends only on
  `debye3`, the dependency levels are 0–7 (table); the batches keep the order in which C2 started
  (`study/run_tierC.sh`: debye3/rkf45_hnew/mode8_loglik, eos_press, eos_dP, then eos_density/eos_dTdm,
  hydro_rhs, …).
- **Non-differentiated outputs (\*, DESIGN.md §4, R7; C2, layer 3):** `rkf45_step`'s error estimate,
  `evolve_step`'s suggested next step `h_next` and `status` (0 accepted, 1 `GSL_FAILURE`, 2
  `GSL_EBADFUNC`), `integrate_layer`'s `ctl` = (last suggested step, the grid point before the last: mass,
  P, T). Forward type `scalar_t<S>&` (or `int&`), assigned from `aad::value(...)`; `T&` in the adjoint
  (D3 item 16, D5).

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

**As done in C1 — every deviation from MAGRATHEA's code.** Items 1–11 are the faithful port (commit
58b9137: bitwise equal to MAGRATHEA on every golden row and at all 18 D6 points); items 12–14 follow the
post-extraction decisions (PROTOCOL §13) and are the only ones that change numbers: every function except
`integrate_layer` and `shot_residual` is still bitwise equal to its original, and those two differ at
the ODE-tolerance level (§6). Items marked *failure path* are never reached at the D6 states.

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
   quotients, same stage order); `evolve_apply`, now the registered `evolve_step` (reuse of the last `dydt_out` while the step count is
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
   corrections. (As extracted; C2 signatures in D1: item 16 splits `out` into `out[4]` and `ctl[4]`,
   `evolve_step`'s `th[2]` into `t` and `h_next`.) `shot_residual(Rp, Pc, Tc, M, fc, Tsurf, P0, ode_tol, F[3])`. `evolve_step` (item 13). Dependencies as registered:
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

12. *Exact phase boundaries* (post-extraction decision 1; the one change of MAGRATHEA's algorithm).
    MAGRATHEA's detection and step halving are kept unchanged. When the step that finally crosses (from
    the last grid point, length h_c ≤ M⊕·ε after halving, or the accepted adaptive step if it was already
    that short) has succeeded, it is cut at the boundary instead of switching the EOS at its end: g(P, T)
    = c_P·P[GPa] + c_T·T + c_TT·T² + c₀ is the curve of the higher-priority phase of the pair in
    MAGRATHEA's phase diagram (PPv 112.5 + 7·10⁻³T; Brg 24.3 − 2.12·10⁻⁴T − 3.49·10⁻⁷T²; Rwd 8.69 +
    6.05·10⁻³T; Wds 9.45 + 2.76·10⁻³T; core: the binding line of the Fe melting curve at the step start),
    written inside `integrate_layer`'s marked region (it is differentiated). The step is recomputed from
    the grid point (start derivative with the old phase, guess = the grid density) to get g at both ends;
    if they bracket 0, s = g₀/(g₀ − g₁) (chord), then Newton on the step fraction
    s ← clamp₀¹(s − g/(h_c·∇g·y′)) with the trial point's derivative y′ while |g| > 10⁻¹³·(sum of |terms|),
    at most 8 (bounded loop); each trial point is one `rkf45_step` of length s·h_c with the old phase.
    The integration continues from m = m₀ + s·h_c, y(s), with count = 1 and the old phase's derivative at
    that point reused as the next start derivative (as MAGRATHEA reuses the old phase's `dydt_out` at the
    end of the crossing step); the density there is recomputed with the new phase. No bracket → MAGRATHEA's
    switch at the step end (never happened). A failed last fixed step → MAGRATHEA's behaviour unchanged.
    Effects: R, Pc, Tc, R_core change by ≤ 10⁻¹³, 8·10⁻¹⁴, 4·10⁻¹², 5·10⁻¹³ over the 18 D6 models; each
    switch costs 1 RHS + 2 `rkf45_step` (≈ 60 RHS per shot, +0.6 %). The Newton slope uses y′ rather than
    the step map's exact ∂y/∂s: the derivative through the iterations converges to the implicit one
    either way (the slope only sets the contraction), and on steps this short the chord alone is already
    exact to O(h_c²).
13. *Split* (post-extraction decision 3). One `gsl_odeiv2_evolve_apply` (start derivative computed or
    reused, final-step clip, rejected-attempt retries, `GSL_FAILURE`/`GSL_EBADFUNC`) is the registered
    host-only `evolve_step`; `integrate_layer` calls it and keeps the EBADFUNC halving, the phase logic,
    the fixed steps and the boundary solve. `evolve_step` is bitwise equal to GSL's `evolve_apply` on 886
    replayed states (88 final-step clips, 88 with an 8× step forcing retries, half with a reused start
    derivative).
14. *Licence* (post-extraction decision 2). Headers ported from GSL carry `SPDX-License-Identifier:
    GPL-3.0-or-later` and a notice naming GSL 2.7.1, the source file and its copyright holders:
    `debye3`, `rkf45_step`, `rkf45_hnew`, `evolve_step` wholly; `eos_dP_fd` (difference scheme),
    `eos_density` (Newton iteration and stopping test) and `integrate_layer` (the fixed-step section) as
    `GPL-3.0-or-later AND MIT`. MAGRATHEA-derived code keeps the MIT notice (LICENSE-MAGRATHEA).

**Session C2 changes** (PROTOCOL §13 amendments of 2026-09-27; both documented modifications):

15. *Analytic EOS partials.* `eos_dP_fd` (MAGRATHEA's `gsl_deriv_central` of the pressure, steps 10⁻⁴
    g/cm³ and 10⁻² K) failed 5/5 in C2 level 3: its adjoint cannot meet DESIGN §9's V1/V2 (a derivative
    of a difference quotient). It is replaced by `eos_dP(rho, T, phase, wrt)`, the closed-form
    ∂P/∂ρ|_T (`wrt` 0) or ∂P/∂T|_ρ (`wrt` 1) of `eos_press`'s EOS (Vinet, BM3, Keane cold curves; Debye
    thermal pressure with D₃′(y) = 3/(eʸ − 1) − 3D₃(y)/y via `debye3`; Fe liquid's electronic term); MIT
    only (no GSL code). Same `wrt` convention: every caller needs one partial at a time (the Newton slope
    only ∂/∂ρ), and a scalar return maps to one trailing `ad<T>&` output (DESIGN §4). `eos_density`'s
    Newton, `eos_dTdm` and `shot_residual`'s dT/dP_S call it. It equals `eos_press`'s `dual` tangent to
    2·10⁻¹⁵ (∂ρ) and 2·10⁻¹³ (∂T); against MAGRATHEA's differences 7.7·10⁻¹⁰ and 1.2·10⁻⁷. Consequences:
    `eos_density` agrees with MAGRATHEA to 8·10⁻¹⁶ (Newton iterates change, the root does not), dT/dm to
    7·10⁻¹⁰, and because the dT/dm difference noise entered the temperature's error estimate, the step
    control of `evolve_step`/`integrate_layer` chooses slightly different steps (primal tests: §6).
    Whole model: R, Pc, Tc within 1.1·10⁻¹³, 5.0·10⁻¹³, 5.7·10⁻¹² of MAGRATHEA over the 18 D6 models.
16. *Step-size control not differentiated* (DESIGN §4 "Non-differentiated outputs", R7; D5). The
    controller runs on values: `rkf45_hnew` is called on `aad::value(...)` arguments (a call on values,
    not a composite call; the registry still lists it in `depends_on`, since the forward text depends on
    it), and the retry of a rejected attempt, the halving of a non-finite step, the backing-up and
    halving at a phase boundary, and the fixed-step acceptance test all set step lengths from values.
    Outputs that only feed or report the control are non-differentiated (`scalar_t<S>&`, assigned from
    `aad::value`): `rkf45_step`'s `err[3]`; `evolve_step`'s `h_next` (with `status`); `integrate_layer`'s
    `ctl[4]` (last suggested step and the previous grid point's mass, P, T). Differentiated as before:
    the first step (`h`, `h0`), the final-step clip h = t₁ − t₀ / m_end − m, the crossing-step length
    from the last grid point and its boundary fraction, and the whole state update. Forward values are
    unchanged (bitwise on every golden row of `rkf45_step`, `evolve_step`, a quarter of the layers and
    of the recorded shots, `double` and `dual`). `shot_residual`'s extrapolation corrections interpolate
    with the previous grid point, now without its derivative; they run only when a branch stops short of
    the fitting mass (the 8 synthetic far points with max|F| ≥ 1.5; none of the 396 recorded
    trial points of MAGRATHEA's solver), never at a converged shot.

### D4 — Recording a phase choice

The phase is chosen from `(P.v, T.v)` after every step.

- **(a) No DESIGN change (recommended).** `find_phase` returns an `int` phase id computed from `.v`,
  stored per step as an R7 control integer (`int ph[·]`) and passed to the EOS functions as an R7 `int`.
  Every source-level `if` on it records a `bool` as R4 requires.
  - Risk: the reviewer may read R4 as covering the `int`.
  - The layer stays as Tier B used it.
- **(b) DESIGN clarification.** One sentence in R4: a multi-way choice is recorded as an `int` from `.v`,
  like a loop count. This is a layer change after B3.

### D5 — Step-size control: not differentiated (C2 decision; the checkpoint recommended the opposite)

- **Decision (2026-09-27, layer 3):** the step-size controller is not differentiated (D3 item 16):
  `rkf45_hnew` runs on values, retried and halved step lengths carry no derivative, and the control's
  outputs (error estimate, suggested step, previous grid point) are non-differentiated outputs. The final-
  step clip h = m_end − m stays differentiated (it depends on M and fc through m_end), as do the first
  step and the phase-boundary cut.
- Reason: at the tolerances used the error estimate is rounding (~10⁻⁴ relative) and the suggested step
  inherits it, so the derivative through the controller is noise: with it differentiated, a correct
  adjoint failed V1 and V2 in native units (h_next, the previous grid point), while the end state's
  derivative did not need it. The derivative is now that of the discrete solution with the step
  sequence frozen, which differs from the program's total derivative by O(ode_tol): observed V1 error of
  `integrate_layer` against `long double` differences ≈ 300·ode_tol (2.8·10⁻⁴ at 10⁻⁶, 3·10⁻⁶ at 10⁻⁸,
  4·10⁻⁸ at 10⁻¹⁰, ≤ 10⁻⁷ at 10⁻¹²).
- The checkpoint's recommendation was the opposite (differentiate the controller: "the derivative of the
  implemented program"); q6 then agreed with central differences to ≤ 4.1·10⁻⁷, now ≤ 8.1·10⁻⁷ (§2).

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
- The table counts MAGRATHEA's own algorithm (instrumented copy). The extracted code with exact
  boundaries takes the same path up to each crossing step and differs after it; its shot at x* was
  counted in a scratch-instrumented copy: accepted steps 1431–1434 (Earth-like) / 1433–1434 (TRAPPIST-1
  f-like), fixed steps 129–130 / 131–132, always 4 switches, 0 boundary-Newton iterations, over the same
  θ ± h (§2 question 9).
- Consequence for V1 points: no D6 point has to move. With exact boundaries the count changes inside the
  stencils move F and R by ≈ 10⁻¹² (ODE tolerance) and the derivative agreement is ≤ 9·10⁻⁷ (§2 q6); the
  1–3 % problem of the faithful port was not a count effect (it is present on a single executed path).

### D7 — Overlap with development fixtures: none; `lambert_w` is kept in snapshots

- `eos_density` is a Newton solve like `lambert_w`, but no Tier C function reuses a fixture.
- `lambert_w_adj` shows the bounded-loop form that `aad-semantics` already prints, so stripping it would
  hide only an example of the layer's own canonical form.

### D8 — Device use and R9

- Functions 1–8 and 12 are `AAD_HD`: one thread per (m, state) point, all arguments private, EOS
  constants uniform. They get V4 as in Tier B.
- Functions 9–11 (`evolve_step`, `integrate_layer`, `shot_residual`) are host-only and have no V4.
- **V4 policy (post-extraction decision 4):** Tier C V4 gates on the `--fmad=false` tree. The default-FMA
  tree is run and reported but does not gate: the `dual` tangents of `eos_dP_fd` and of every function
  above it (`eos_density`, `eos_dTdm`, `hydro_rhs`, `rkf45_step`) pass through its data-dependent choice of
  the second difference step, which FMA contraction can flip, so DESIGN §9's condition factor c becomes
  very large there (C1 primal device test: values within 4·10⁻¹⁵ for the plain functions and 3·10⁻⁹ for
  the difference-quotient ones; tangents through `eos_dP_fd` O(1) apart at some points).
- **R9 is not planned.** No argument is shared-scattered.

## 4. Hidden tests — frozen (2026-09-26; re-frozen in C2, 2026-09-27)

`study/hidden_tests/tierC/`: `hidden_common.hpp`, `<name>_points.hpp` + `test_<name>.cpp` for the 12
functions, `check_points.cpp`, `check.sh`, `SHA256SUMS`; the sha256 of `SHA256SUMS` is recorded in
PROTOCOL §13 (C1 freeze `909b8e28…`, superseded by the C2 re-freeze). Pattern of Tier B:
`tests/adjoint/verify.hpp` as it is in the tree under test (V1/V2/V3 drivers, `_io` drivers for array
outputs, 8 random points per spec added by the drivers to both point lists), one spec per instantiation,
packs that call the adjoint with the DESIGN §4 signature (template parameters as in the forward; R7 `S`
constants as `double`, `int`s in place; non-differentiated outputs as `double&` / `double (&)[N]`, and
`evolve_step`'s `int& status`, in place). No function has a template size or cap, so there is no
"smallest" instantiation (the checkpoint's "cap 1" for `eos_density` does not exist: its cap is
MAGRATHEA's constant 100 and non-convergence returns NaN).

**C2 re-freeze (2026-09-27).** What changed and why: (1) `eos_dP` replaces `eos_dP_fd` (D3 item 15): new
`eos_dP_points.hpp`/`test_eos_dP.cpp` (10 instantiations, every cold-curve arm and both partials),
`eos_dP_fd`'s files removed (kept in git history); the callers' tests are unchanged in form. (2) The
step-size control is not differentiated (D3 item 16, DESIGN §4 "Non-differentiated outputs"): the error
estimate of `rkf45_step`, `h_next` of `evolve_step` and `ctl` of `integrate_layer` are no longer slots;
each of the three tests gains a "hidden V3" case that compares the adjoint's values of them with the
forward's (the V3 value check extended to them: err to 10⁻¹³ of the state, h_next to 10⁻³ relative — it
inherits the rounding-dominated error estimate —, the previous grid point to 10⁻⁹, status exactly).
`evolve_step` gains V2/V3 points with an 8× step (rejections and retries), which the controller change
makes well-conditioned. (3) DESIGN §9 became condition-aware (layer 3: V1 on `f<long double>` with the
unit-invariant floor |f(x)|/D_i and a same-path rounding allowance; V2 bound max(1e-12, 10·d)·scale); the
hidden tests use the drivers unchanged, and `integrate_layer`'s ode_tol 10⁻⁶ instantiation is V2/V3 only:
at that tolerance V1 would measure the documented difference (≈ 300·ode_tol) between the derivative at
the executed step sequence and differences of the whole integration, not the adjoint. The C1 units are
kept (the unit-invariant V1 floor and the condition-aware V2 make them less critical). (4) `check.sh`
runs every spec through the real drivers with a forward-mode reference adjoint (`check_points.cpp`). No
Tier C function above level 2 had run against the C1 freeze except `eos_dP_fd` (level 3, failed 5/5).

**Dimensionless slots (a Tier C addition to the pattern; C1).** In MAGRATHEA's cgs units the §9 V1
criterion of C1, `|fd − ad| ≤ 1e-6·max(1, |fd|)`, was void for most components (derivatives ~1e-19 pass
any adjoint) and swamped by rounding for others (outputs ~1e12 differenced over steps ~1e-3). Each slot
holds its argument divided by a fixed unit (P in GPa, T in 10³ K, r in 10⁸ cm, m in 10²⁷ g, …); the pack
scales inputs before the call, divides outputs after it, and on `ad<double>` passes fresh arguments,
seeds outputs with `slot.a/unit` and adds `unit·arg.a` to inputs (chain rule of a diagonal map); the
adjoint sees MAGRATHEA's units. In C1, where a quantity was limited by construction its unit was chosen
coarse so that V1 (absolute branch) and V2 (absolute 1e-12) resolved exactly what the arithmetic
resolved: dT/dm (10⁻²⁰ K/g, then carrying MAGRATHEA's central differences), inputs acting at the
ODE-tolerance level (`integrate_layer`'s h0, rho0, and m0, P0, T0 of a surface start), and the long
integrations (`integrate_layer` end state ×10⁵ / ×10⁴, `shot_residual` F in units of 10³). These units
stay; the quantities that motivated the others (`eos_dP_fd`'s values, the RKF error estimate, the
suggested step, the previous grid point) are gone or no longer slots. With `reuse = 1` the V1
perturbation of `dydt_in` is itself a first-order step error, so those `evolve_step` instantiations use
eps_rel 1e-8 with steps of Δy/y ≈ 10⁻³; `shot_residual`'s extrapolation branches (taken only far from
the root) are not V2/V3 points (the primal regression covers them).

**Instantiations and points** (V1 / V2–V3 points per function, incl. 8 random per spec):

| function | specs (R7 constants) | V1 | V2/V3 | V2/V3 points on |
|---|---|---|---|---|
| `debye3` | 1 | 15 | 17 | x = 0, 1e-9, 2√2√ε (series/Chebyshev), 4 (Chebyshev/exp-sum), 708.396/177 (largest count), 708.396/100 (count change), 35.35 (exp-sum/asymptote), 708.396 (asymptote/power); V1 in every region but the series (FD-limited there) |
| `eos_press` | 7 phases | 77 | 84 | T = T₀ (E_th(T) − E_th(T₀) = 0), ρ = m_mol/V₀ (η = 1), both, every phase incl. Fe liquid's electronic term |
| `eos_dP` | (phase, wrt) = (0,ρ) (0,T) (1,ρ) (1,T) (2,ρ) (2,T) (5,ρ) (5,T) (6,ρ) (6,T) | 124 | 120 | T = T₀, η = 1, both; V1 on both sides of `debye3`'s arm switch for Brg and PPv; Fe liquid's electronic term |
| `eos_density` | phases 0, 1, 2, 5, 6 | 53 | 57 | guess = solution (one iteration); first steps clamped (+5 %, −5 %); resets: guess −1, 0.3, negative slope (3.0 for Fe, 2.0 for Fo); P below the phase minimum (Fe liquid: constant residual, zero slope); the surface state |
| `eos_dTdm` | phases 0, 5, 6 | 33 | 36 | r = 0.5 cm (centre branch), r = 1 cm exactly (regular) |
| `hydro_rhs` | (dir, phase) = (−1,5) (−1,2) (+1,0) | 30 | 31 | both directions; 0.02 GPa below the Brg/PPv curve; 0.6 GPa below Fo/Wds; guess reset; the surface (x = 0); the central ball |
| `rkf45_step` | (−1,5) (+1,0) | 21 | 22 | typical steps, an 8× step (error estimate large), a 10⁻³ step; err checked as a non-differentiated output |
| `rkf45_hnew` | eps 1e-12 (scaled), eps 0.5 (unscaled, exact) | 24 | 24 | r = 1.1 exactly, r = 0.5 exactly, r = 1.1 tied in all three components, r just above 1.1 / below 0.5, r = 0 (DBL_MIN, limit 5), near tie; V1 in every branch and limit, clear of thresholds, limits and ties |
| `evolve_step` | (reuse, eps, dir, phase) = (0, 1e-12, −1, 5), (1, 1e-8, +1, 0), (1, 1e-8, −1, 2) | 31 | 37 | final-step clip, t1 = t0 + h exactly (the clip test), reused and computed start derivative, the suggested step, an 8× step with rejections and retries (C2); h_next and status checked as non-differentiated outputs |
| `integrate_layer` | whole mantle from the surface (1e-12), Fo→Wds→Rwd, Rwd→Brg, Brg→PPv (1e-12), Brg→PPv at 1e-6, core outside-in (1e-14), core inside-out (1e-12) | 56 | 66 | the whole mantle (4 located switches, 7 retries, refinements with restores and pushes, the final-step clip); one final step (m_end < h0); Brg→PPv at ode_tol 1e-6 (one boundary-Newton iteration; V2/V3 only, C2); the inside-out core from the central ball (1200 steps); V1 across located boundaries; ctl checked as a non-differentiated output |
| `shot_residual` | Tsurf 300, P0 1e5, ode_tol 1e-12 | 11 | 11 | x* of both planets (four located mantle switches each), M_fit shift (fc = 0.2: inside-out mantle layer, hydro.cpp:808 start temperature); V1 at both x* and a perturbed x |
| `mode8_loglik` | TRAPPIST-1 f priors | 10 | 11 | zero residuals |

**check.sh** (before any adjoint; C2 form): every spec passes V1, V2 and V3 through the real drivers with a
forward-mode reference adjoint (`check_points.cpp`: one `dual` sweep per input, outputs set as the §4
contract requires) — worst V1 error 9.8·10⁻⁸ relative (`integrate_layer` Rwd→Brg), largest V2 condition
factor 2.6 (`eos_dP` Brg ∂/∂T) — and all 12 tests compile and link against signature-only stubs (not
kept). In addition (experimenter check in `build/`), every hidden test, the non-differentiated-output
cases included, passes against forward-mode reference adjoints. (C1 form, for the record: the `dual`
derivative passed V1 at every point with worst margin 0.27, reference adjoints left V2 at ≤ 0.068 of
its then fixed tolerance.) Frozen: the sha256 of `SHA256SUMS` is `522e54c5…` (PROTOCOL §13).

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

## 6. Extraction report (Session C1, 2026-09-26; updated after the post-extraction decisions)

The faithful port is commit 58b9137; the decisions of PROTOCOL §13 ("After the extraction") are
implemented on top of it and left uncommitted for review. Files: `src/forward/tierC/` (12 marked headers,
the unmarked helper `magrathea_params.hpp`, `LICENSE-MAGRATHEA`), `adjoints.toml` (12 `pending` entries;
`evolve_step` new, `integrate_layer` depends on it; `check_stale.py`: registry OK),
`tests/primal/test_<name>.cpp` ×12 (+ `primal::same` in `primal_common.hpp`),
`tests/cuda/test_device_tierC_primal.cu`, and the experimenter tools in `study/tierC/` (README: build/run
sequence and the brief §15 record; `faithful/` holds the 58b9137 headers for the reproducible faithful
mode `build/tierC_check_faithful`).

### Brief §14 counts

- **Original MAGRATHEA files used** (4c560f36): `define.h` (constants); `hydro.cpp` (`derivs_m2`,
  `derivs_m3`, the two-sided `hydro` constructor, `fitting_error`, the M_fit lines of `fitting_method`);
  `EOS.cpp` (`Press`, `BM3`, `Vinet`, `Keane`, `DebyeT`, `Pth`, `density(P, T, guess)` Newton branch,
  `P_EOS`, `dP_EOS`, `PdP_EOS`, `gamma`, `dTdV_S`, `P_T`, `P_rho`, `pPprho_T`, `pPpT_rho`, `dTdm`,
  `dTdP_S`, `density(P1, T1, ρ, P2, T2)`); `EOSlist.cpp` (7 parameter rows); `phase.cpp`
  (`PhaseDgm::find_phase`, `find_phase_Fe_default`, `find_phase_Si_default`; the boundary curves also in
  `integrate_layer`); `compfind.cpp` (the likelihood lines of `log_likelihood`). GSL 2.7.1 ported:
  `ode-initval2/{rkf45,evolve,cstd}.c`, `deriv/deriv.c`, `specfunc/{debye,cheb_eval}.c`,
  `roots/{newton,convergence}.c`.
- **Relevant original LOC** (A§2 counting, non-blank non-comment): ≈ 1,280 on the extracted path
  (two-sided `hydro` 579, `derivs` 83, EOS functions ≈ 500, phase 76, `fitting_error` + M_fit ≈ 50,
  likelihood ≈ 20), about half of it diagnostics; plus ≈ 540 lines of GSL routines. Not extracted (run
  unmodified in the driver): round 1 (`Rloop` 131, `R_hydro` 36, outside-in `hydro` 264) and hybrids.
- **AD-specific new LOC** (code lines inside the marked region / whole header incl. Doxygen and
  licence notices): `debye3` 62/98, `eos_press` 73/114, `eos_dP_fd` 64/108, `eos_density` 92/144,
  `eos_dTdm` 28/62, `hydro_rhs` 16/59, `rkf45_step` 51/105, `rkf45_hnew` 23/59, `evolve_step` 63/121,
  `integrate_layer` 201/290 (was 176: −45 moved to `evolve_step`, +70 boundary solve), `shot_residual`
  121/179, `mode8_loglik` 6/33; helper 24/69. Total 800 marked lines, 1,372 header lines.
- **Test/driver LOC:** in-repo primal tests 2,005 lines (1,409 golden rows: debye3 100, eos_press 201,
  eos_dP_fd 234, eos_density 209, eos_dTdm 200, hydro_rhs 63, rkf45_step 69, rkf45_hnew 97, evolve_step
  64, integrate_layer 53, shot_residual 60, mode8_loglik 52); device primal test ≈ 290; experimenter
  tools 1,608 (`tierC_check.cpp` 421, `golden_gen.cpp` ≈ 280, `instrument.py` 257, `make_tests.py` ≈ 570,
  Makefile/scripts/globals ≈ 80), plus the 58b9137 headers in `faithful/`.

### Primal regression results

- **Per function, double, bitwise** (every golden row, not only those kept in the tests): debye3 2,106,
  eos_press 2,210, eos_dP_fd 5,938, eos_density 2,926, eos_dTdm 2,595, hydro_rhs 2,175, rkf45_step 886
  (GSL step replayed on sampled evolve states), rkf45_hnew 943 (incl. 57 synthetic control inputs at the
  thresholds and limits), **evolve_step 886** (GSL `evolve_apply` replayed: 88 final-step clips, 88 with
  an 8× step forcing retries, half with a reused start derivative), mode8_loglik 52. Excluded by design:
  3 synthetic `dP_EOS` rows below the phase's minimum pressure (the clamp lives in `eos_density`, D3
  item 7).
- **Modified by the exact boundaries** (D3 item 12):
  - `integrate_layer`, 1,232 recorded layers: the 820 layers without a phase change (all 815 core layers
    and the 5 inside-out mantle layers) remain bitwise equal. The 408 outside-in mantle layers that reach their end
    mass differ in r, P, T by ≤ 1.7·10⁻¹² (ode_tol 10⁻¹²) and ≤ 9.6·10⁻¹¹ (ode_tol 10⁻¹⁰), relative; the end
    mass is identical; the last step size and the previous grid point follow the new step sequence. The
    test allows 50·ode_tol. 4 layers of far-from-root trial states stop at P ≥ 10¹⁵ µbar before their end
    mass; where that stop falls depends on the step grid (up to 6·10⁻³ relative in r, P) — excluded from
    the layer test.
  - `shot_residual`, 412 recorded shots: none bitwise; max |ΔF| 3.6·10⁻⁹ over the 408 regular shots (a
    far trial point, Pc × 0.05, at ode_tol 10⁻¹⁰), ≤ 10⁻¹² near the root at ode_tol 10⁻¹² (§ whole model);
    the 4 collapsed trial points (F₀ < −1) up to 1.2·10⁻⁶. The test allows 50·ode_tol·max(1, |F|) and
    2·10⁻⁶ for the collapsed points.
  - Why: MAGRATHEA switches at the end of the crossing step, which is up to h_max = M⊕·ε past the
    boundary; the direct effect of moving the switch back is ≈ (density jump ≈ 5 %) × h_max/M ≈ 5·10⁻¹⁴,
    and the step sequence after the boundary starts from a different point, which changes the
    discretisation error at the level of the tolerance.
- **Whole model (`tierC_check equiv`, 18 D6 models, fit 10⁻⁹, ode 10⁻¹²):** faithful port: 18/18 bitwise
  identical in R, Pc, Tc, R_core. Exact boundaries: max relative difference R 1.0·10⁻¹³, Pc 8.4·10⁻¹⁴,
  Tc 3.9·10⁻¹², R_core 5.4·10⁻¹³; |ΔF| at MAGRATHEA's last trial point ≤ 8.7·10⁻¹³. Tc differs most because
  F is least sensitive to it (∂F₂/∂Tc ≈ 8·10⁻⁴ K⁻¹), so an F change of 10⁻¹² moves the root in Tc by ≈ 10⁻⁹ K.
  Every model converges in round 1 with 3 hybrids iterations / 7 evaluations in both codes. P(r), ρ(r)
  profiles are not compared (the functions return end states); the fitting-point and core–mantle
  states are, through F and R_core.
- **`dual<double>`:** values bitwise equal to the double run in every test; tangents checked where an
  independent value exists (D₃′ to 10⁻⁹, `eos_press` vs differences 10⁻⁶, dρ/dP = 1/(∂P/∂ρ) 10⁻⁶,
  `eos_dTdm` linear in m 10⁻¹⁴, `rkf45_hnew` linear in h, `mode8_loglik` analytic 10⁻¹⁴); through
  `shot_residual` and the implicit rule, §2 question 6 (≤ 9·10⁻⁷ against central differences).
- **`float`:** meaningful for `debye3` (≤ 5·10⁻⁴; 1.3·10⁻⁴ just above x = 4, the 177-term sum),
  `eos_press` (10⁻⁴), `rkf45_hnew` (10⁻⁵ away from the thresholds), `mode8_loglik` (10⁻⁵). Not
  meaningful: `eos_density` (its 10⁻¹¹ stop lies below float resolution; NaN in 26 of 63 probes, accurate
  otherwise), `eos_dP_fd`/`eos_dTdm` (MAGRATHEA's difference steps), hence `hydro_rhs`, `rkf45_step`;
  the tests check finiteness / sign / NaN-or-close only. Host-only functions: double and dual only.
- **Device (`cuda_test_device_tierC_primal`, primal only, default FMA contraction):** all 9 `AAD_HD`
  functions compile with nvcc 13.0 (`-Werror all-warnings`) and run on the RTX 4090, 2,048 points each,
  double and `dual<double>`, against the host run: max relative deviation `debye3` 1.1·10⁻¹⁵, `eos_press`
  4.1·10⁻¹⁵, `eos_density` 4.6·10⁻¹⁶, `rkf45_hnew` 4.3·10⁻¹⁶, `mode8_loglik` 4.3·10⁻¹⁶; amplified by the
  difference quotients: `eos_dP_fd` 3.3·10⁻⁹, `eos_dTdm` 1.4·10⁻¹⁰, `hydro_rhs` 1.7·10⁻¹⁰, `rkf45_step`
  7.3·10⁻¹⁰ (its error estimate measured against 10⁻⁷|y₁|). Dual tangents through `eos_dP_fd` differ by
  O(1) or more at some points (not checked; V4 policy in D8). The `--fmad=false` tree was not rebuilt.
- **Cost:** `shot_residual<double>` ≈ 106 ms per shot at ode_tol 10⁻¹² (machine shared; unchanged by the
  boundary solve, +0.6 % RHS calls), `dual` ≈ 200 ms; a full tight solve ≈ 1.4–1.5 s.

### C2 update (2026-09-27): analytic EOS partials, controller not differentiated, layer 3

- **Changes:** D3 items 15 (`eos_dP` replaces `eos_dP_fd`) and 16 (step-size control not
  differentiated; D5), after `eos_dP_fd` failed 5/5 at level 3 and DESIGN §9 became condition-aware.
- **Primal regression** (`study/tierC/golden/make_tests.py`, every golden row, against MAGRATHEA):
  `eos_dP` vs MAGRATHEA's central differences 7.7·10⁻¹⁰ (∂/∂ρ) and 1.2·10⁻⁷ (∂/∂T), vs `eos_press`'s
  `dual` tangent 2·10⁻¹⁵ / 2·10⁻¹³; `eos_density` 8.2·10⁻¹⁶ (2,044 of 2,926 bitwise); `eos_dTdm` 7.2·10⁻¹⁰;
  `hydro_rhs` dT/dx 9.4·10⁻¹⁰, the rest ≤ 6·10⁻¹⁶; `rkf45_step` y₁ 2.3·10⁻¹³, end derivative 1.3·10⁻¹⁰, error
  estimate 2.1·10⁻¹⁴ of |y₁|; `evolve_step`: all 886 statuses equal, 861 attempts with the original's
  accepted step (y 2.5·10⁻¹³), the 25 retried 8×-step attempts move their step by ≤ 9·10⁻⁴ of it, h_next
  within a factor 0.977–1.51 (the dT/dm difference noise had entered the temperature's error estimate);
  `integrate_layer` end states ≤ 2.8·ode_tol (no longer bitwise in the core); `shot_residual` ≤ 1.7·ode_tol
  at the solver's trial points, far points ≤ 1.2·10⁻⁶. Whole model (`equiv`, 18 D6 models): R 1.1·10⁻¹³,
  Pc 5.0·10⁻¹³, Tc 5.7·10⁻¹². The controller change leaves every forward value bitwise unchanged.
- **q6:** §2 question 6 (C2 paragraph): implicit dR/dθ within 8.1·10⁻⁷ of full-solve differences.
- **Device** (`cuda_test_device_tierC_primal`, both trees, now also checking the `dual` tangents against
  the host run): values within 4·10⁻¹⁴, tangents within 1.4·10⁻¹³ (`eos_dP`) in the default-FMA tree and
  the `--fmad=false` tree alike. The O(1) tangent deviations of C1 came from `eos_dP_fd`'s data-dependent
  step choice; with it gone DESIGN §9's standard V4 condition factor is ≤ 10·1.4·10⁻¹³/10⁻¹⁴ ≈ 140.
- **Native units** (experimenter check in `build/`): a writer's own test at MAGRATHEA's cgs units, run
  through the layer-3 drivers with forward-mode reference adjoints at the hidden tests' points and
  random points of their domains, passes V1–V3 for every function from `eos_dP` to `shot_residual`
  (`integrate_layer` at ode_tol ≤ 10⁻¹⁰; at 10⁻⁶ V1 measures the ≈ 300·ode_tol frozen-step difference).
  Tightest V1: `integrate_layer` whole mantle and `shot_residual`, 0.92 of the bound; the same-path
  rounding allowance does not cover it, because it is not rounding: the `long double` reference takes a
  different step sequence, whose frozen-step derivative differs from the `double` program's by
  ≈ ode_tol·M/h_last (5·10⁻⁸–3.5·10⁻⁷ in ∂F/∂M at x*, up to 9·10⁻⁷ at the random points). 1,255 of 7,702
  V1 components are near-vacuous under the unit-invariant floor (|f(x)|/D_i > 10⁶·max(1, |fd|)): exact
  zeros (end mass, t, unused dydt_in, the Newton start) and weak couplings (e.g. y₁_P against k1_T).

### Decisions (resolved after the extraction, PROTOCOL §13)

1. Phase-boundary derivative → **exact boundaries** (option b; D3 item 12). Result: §2 q6. The faithful
   error (2.2 %/2.1 % in dR/dM, 1.1 %/1.0 % in dR/dfc) is the documented finding.
2. Size of `integrate_layer` → **split** (`evolve_step`, D3 item 13). `integrate_layer` is still the
   largest derivation (201 marked lines: step loop, refinement do-while with restores, fixed steps,
   boundary solve with a bounded Newton, 5 composite callees).
3. Hidden-test items that could not be realised → §4 revised.
4. Newton starting density as a differentiated argument → **confirmed**.
5. Licence → GSL-derived code marked GPL-3.0-or-later (D3 item 14).
6. V4 → gates on the `--fmad=false` tree (D8).

### Open points

- The `--fmad=false` CUDA tree has not been built with the Tier C headers (the device primal test ran
  in the default tree only); it is where Tier C V4 will gate.
- `evolve_step`'s `int& status` output is a non-`S` control output; DESIGN §4 maps non-differentiated
  *parameters* (kept in type and position) but does not name output control integers. Mechanical, but the
  reviewer may flag it.
- The boundary-solve Newton loop never runs at the Stage A tolerances (the chord already meets its test);
  hidden tests that should exercise it need ode_tol 10⁻⁶ (one iteration per switch).
- An exact switch changes MAGRATHEA's numbers at the ODE-tolerance level (≤ 4·10⁻¹² in the D6 models);
  the brief's "must not materially alter the primal calculation" holds, but primal equivalence is no
  longer bitwise for `integrate_layer` and `shot_residual`.
