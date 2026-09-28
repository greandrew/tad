# Tier C Stage A — `log_likelihood_gradient(θ)` from the agents' adjoints

Experimenter code: `study/tierC/grad/tierC_grad.cpp` (brief §6, spec §1). Library: layer 4 (2a8c8e0).
Adjoints: the installed layer-3 r0 derivations of all 12 Tier C functions, used verbatim.
θ = (M, f_core). The objective is MAGRATHEA's Mode 8 log-likelihood with the TRAPPIST-1 f priors
(M = 1.039 ± 0.031 M⊕, R = 1.045 ± 0.013 R⊕), computed at the radius R = Rp/R⊕ of the solved model.

## Method (one call returns log L and ∇θ log L)

1. **Solve.** Solve F(x; θ) = 0 for x* = (Rp, Pc, Tc) as MAGRATHEA does:
   - MAGRATHEA's `Rloop` (round 1, Brent, its own code);
   - then `fitting_method`'s round 2 (GSL hybrids, same control flow) on `shot_residual<double>`;
   - at the tightened tolerances: fit 10⁻⁹, ODE 10⁻¹² (the driver of `tierC_check equiv`).
2. **Likelihood adjoints.** `mode8_loglik_adj`, seeded with 1, gives ∂logL/∂M (direct) and ∂logL/∂R.
3. **J = ∂F/∂x at x\*.** Two routes:
   - **dual3 (default):** three `dual<double>` tangents of `shot_residual`, one column each.
   - **adj3:** three `shot_residual_adj` calls seeded with e_i, one row each.
   - The two J agree to 1.5·10⁻¹⁴.
   - dual3 is the default because it is cheaper: a dual shot costs 1.9 primal shots, while a
     `shot_residual_adj` call costs 10.3.
4. **λ.** Solve Jᵀλ = (∂logL/∂R / R⊕, 0, 0) by Gaussian elimination with partial pivoting.
5. **Gradient.** Call `shot_residual_adj` once with its F outputs seeded with −λ. Its M and f_core adjoints,
   plus `mode8_loglik_adj`'s direct M adjoint, give ∇θ log L. So the θ-derivative always comes from the
   agents' reverse-mode adjoints. In adj3 the gradient is also the λ-combination of the three rows; both
   forms are reported.

## Validation at the 18 D6 points (fit 10⁻⁹, ODE 10⁻¹²)

Run with `tierC_grad_counts check k` for k = 0…17. Errors are |g − g_AD| / |g_AD| with g_AD from adj3.

| reference | max over the 18 points |
|---|---|
| −λ-seeded adjoint call (dual3 route) | 5.6·10⁻¹⁵ |
| dual3 (J by dual, one adjoint call) | 1.1·10⁻¹⁴ |
| dual/implicit gradient (all dual, `tierC_check q6`'s route) | 9.2·10⁻¹⁵ |

**Central differences of log L of the full solve** (step h relative to θ_k):

| h | max (median) over 18 points |
|---|---|
| 10⁻² | 4.8·10⁻⁴ (1.7·10⁻⁴) |
| 10⁻³ | 4.5·10⁻⁶ (1.7·10⁻⁶) |
| 10⁻⁴ | 6.4·10⁻⁷ (3.4·10⁻⁷) |
| 10⁻⁵ | 6.4·10⁻⁷ (3.5·10⁻⁷) |
| 10⁻⁶ | 7.3·10⁻⁷ (3.3·10⁻⁷) |
| 10⁻⁷ | 1.6·10⁻⁶ (7.9·10⁻⁷) |
| 10⁻⁸ | 2.3·10⁻⁵ (1.0·10⁻⁵) |

- **Plateau.** The error is flat at 10⁻⁴ to 10⁻⁶, at 3–7·10⁻⁷.
  - Above that range it is the O(h²) truncation error of the difference.
  - Below it the solve's own noise dominates: fit 10⁻⁹, ODE 10⁻¹², and step counts changing with θ.
  - The plateau level is the documented frozen-step difference: the derivative is taken at the executed step
    sequence, and agrees with differences of the whole program to O(ode_tol) (spec D5, §2 question 6).
- **Directional derivatives.** 5 random unit directions per point (90 in total), h = 10⁻⁴ in θ scaled by θ.
  The worst gives |D_fd − D_AD| / (|g|·|Δθ|) = 6.3·10⁻⁷.
- **Finiteness.** Every solve converged in round 1. All adjoints and gradients are finite; every
  `shot_residual_adj` call leaves its F adjoints at 0.
- **Event counts.** These come from an instrumented copy of the forward headers
  (`grad/instrument_counts.py`; the numerics are unchanged). They cover 39 extracted solves per point (the gradient's
  solve with its adjoint calls, 28 difference solves and 10 directional solves), 702 in all.
  All counts are **0**:
  - `evolve_step` non-finite returns;
  - `integrate_layer` retries after a non-finite step, and non-finite fixed steps;
  - `rkf45_step` stages with a non-finite density;
  - `shot_residual` P-stop extrapolations, inside-out and outside-in.

  So the paths behind the 0·NaN adjoint failures of C2 (fixed in layer 4) are not reached at these
  points.

Per-point values (log L; gradient; error of the central difference at h = 10⁻⁵):

| k | M | f_core | log L | ∂/∂M | ∂/∂f_core | CD h=10⁻⁵ |
|---|---|---|---|---|---|---|
| 0 | 0.95 | 0.295 | −17.684496 | 211.146 | −98.4073 | 3.8e-08 |
| 1 | 0.95 | 0.325 | −20.814436 | 222.991 | −110.323 | 9.0e-08 |
| 2 | 0.95 | 0.355 | −24.308094 | 234.742 | −122.661 | 1.4e-07 |
| 3 | 1 | 0.295 | −9.164182 | 130.203 | −78.6143 | 1.7e-07 |
| 4 | 1 | 0.325 | −11.702674 | 142.015 | −90.6858 | 6.5e-08 |
| 5 | 1 | 0.355 | −14.609541 | 153.735 | −103.179 | 4.8e-07 |
| 6 | 1.05 | 0.295 | −4.614393 | 52.2509 | −58.885 | 3.5e-07 |
| 7 | 1.05 | 0.325 | −6.563279 | 64.0227 | −71.1076 | 5.2e-07 |
| 8 | 1.05 | 0.355 | −8.885050 | 75.7055 | −83.7501 | 4.8e-08 |
| 9 | 0.98705 | 0.27 | −9.012634 | 140.94 | −74.0063 | 6.4e-07 |
| 10 | 0.98705 | 0.3 | −11.407472 | 152.839 | −85.7125 | 2.7e-07 |
| 11 | 0.98705 | 0.33 | −14.159313 | 164.644 | −97.812 | 4.6e-07 |
| 12 | 1.039 | 0.27 | −3.825397 | 59.2789 | −53.3571 | 2.1e-07 |
| 13 | 1.039 | 0.3 | −5.603170 | 71.1354 | −65.2235 | 5.8e-07 |
| 14 | 1.039 | 0.33 | −7.742714 | 82.9013 | −77.4807 | 3.5e-07 |
| 15 | 1.09095 | 0.27 | −2.803637 | −19.4966 | −32.788 | 4.9e-07 |
| 16 | 1.09095 | 0.3 | −3.966684 | −7.68785 | −44.8104 | 4.9e-07 |
| 17 | 1.09095 | 0.33 | −5.496140 | 4.0328 | −57.221 | 2.4e-07 |

## Timing (`tierC_grad time k 7`, medians of 7 runs)

| | Earth-like (k = 4) | TRAPPIST-1 f-like (k = 13) |
|---|---|---|
| T_primal (one full solve: Rloop + hybrids) | 0.707 s | 0.745 s |
| T_grad, dual3 + one adjoint (default) | 1.119 s (**1.58×**) | 1.181 s (**1.59×**) |
| T_grad, adj3 (all from adjoints) | 1.514 s (2.14×) | 1.572 s (2.11×) |
| centred-difference gradient (2·N_p = 4 solves, h = 10⁻⁴) | 2.871 s (4.06×) | 2.944 s (3.95×) |
| one shot at x\*: double / dual / `shot_residual_adj` | 0.026 / 0.048 / 0.269 s | 0.026 / 0.049 / 0.271 s |

- **Cost structure.** The gradient adds about 0.4 s to a 0.7 s solve: 3 dual shots plus 1 adjoint call,
  about 0.42 s at x\*. The solve is dominated by `Rloop`, MAGRATHEA's own Brent loop.
- **The adjoint call is expensive.** One `shot_residual_adj` call costs 10.3 primal shots. The agents'
  host-only adjoints recompute at every composite call: each level's forward sweep calls the callee on
  values, and the callee's adjoint then runs its own forward sweep again (DESIGN §4). So a sweep that
  would cost about one primal shot costs ten.
- **Against differences.** The AD gradient is 2.6× faster than centred differences, and resolves the
  derivative to the documented O(ode_tol) level without choosing a step.
- **Setup.** g++ 13.4.0, `-std=c++20 -O2` for the driver, forward and adjoint headers; MAGRATHEA objects
  at its own `-O3`; GSL 2.7.1. AMD Ryzen Threadripper 1920X. The runs were serial, while a C2 derivation
  batch ran elsewhere on the machine (load average 11 → 4 during the runs); the run-to-run spread is
  below 2 %.

## Reproduce

```sh
cd study/tierC && make grad                      # build/tierC_grad, build/tierC_grad_counts
cd ~/Downloads/Magrathea
for k in $(seq 0 17); do <worktree>/study/tierC/build/tierC_grad_counts check $k > p$k.txt; done
python3 <worktree>/study/tierC/grad/summarise.py .
<worktree>/study/tierC/build/tierC_grad time 4 7; <worktree>/study/tierC/build/tierC_grad time 13 7
```
