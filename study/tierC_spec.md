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
4. **One smooth branch over a neighbourhood?** Empirically yes at the tightened tolerances: R is smooth
   to about 1e-15, and central differences for h from 1e-4 to 6e-6 agree to 1e-9 (A§6). The discrete
   events are still there, about 150 phase switches and a varying number of steps, but their effect falls
   below V1's resolution. *Still to measure on the extracted code:* the step and switch counts at θ ± h
   (brief §8).
5. **Parameters to make active first:** M and f_core. EOS parameters stay R7 constants.
6. **Does the adaptive RKF differentiate cleanly?** *To be measured* by running `dual<double>` through the
   templated RKF45 port and comparing with central differences of the extracted `shot_residual`.
7. **Is GSL opaque to differentiation?** Yes. Its `double*` callbacks and `void*` parameters
   (`gsl_odeiv2`, `gsl_root`, `gsl_multiroot`, `gsl_deriv_central`, `gsl_sf_debye_3`) cannot carry a
   templated scalar.
8. **What must be replaced:** templated ports of the same algorithms. That means the RKF45 step with its
   standard control and evolve logic, `gsl_deriv_central`, `gsl_sf_debye_3`, and the clamped Newton
   density solve (A§3). Brent and hybrids are not ported; they stay in the driver, on `double`.
9. **Which branches change under small perturbations?** *To be measured:* phase-switch positions, step
   counts, rejected steps and Newton iteration counts at θ ± h. At the tightened tolerances their effect
   on R is below 1e-9 (A§6).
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
   MAGRATHEA's own run at the nominal points.
3. Answer the pending items above (§2 questions 4, 6 and 9; D6 counts).
4. Fix the hidden-test values, run `check.sh`, and freeze the tests (sha256 in PROTOCOL.md).
5. Commit. C2 then runs the batches leaves-first.
