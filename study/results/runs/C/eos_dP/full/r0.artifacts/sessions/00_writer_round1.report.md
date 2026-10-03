## eos_dP_adj
Files: written `/tmp/aad-study/C-eos_dP-full-r0/src/adjoint/eos_dP_adj.hpp` and `/tmp/aad-study/C-eos_dP-full-r0/tests/adjoint/test_eos_dP.cpp`; changed the `eos_dP` entry in `/tmp/aad-study/C-eos_dP-full-r0/adjoints.toml` (`depends_on = ["debye3"]`, `status = "review"`, hash set with `--update`).
SSA: forward sweep, in order (the reverse sweep is this list mirrored, and the three `debye3` calls become `debye3_adj` at the mirrored positions).
1. Phase table (R7). A switch where every arm, default included, assigns each of eqn, n, debye, electronic, V0, K0, K0p, mmol, Theta0, gamma0, beta, gammainf, e0, g, T0 exactly once.
2. `c`, `a`, `Kinfp`: R7 constants, moved up ahead of the branches.
3. `b0 = (wrt == 0)`
4. `b1 = (eqn == 0)`
5. `b2 = (eqn == 2)`
6. `b3 = !debye`
7. `b4 = electronic`
8. `V = T(mmol)/rho`
9. `x = V/T(V0)`
- **b0 arm (wrt == 0):**
  - 10. `eta`
  - b1 arm: 11. `e23`, 12. `dPc_deta`
  - b2 arm: 13. `u`, 14. `dPc_du`, 15. `dPc_deta`
  - else: 16. `dPc_deta`
  - b3 arm: 17. `out = dPc_deta*eta/rho`
  - else:
    - 18. `xb`
    - 19. `gamma`
    - 20. `Theta`
    - 21. `y`
    - 22. `Dy = debye3(y.v)`
    - 23. `Dpy`
    - 24. `Eth`
    - 25. `y0`
    - 26. `D0 = debye3(y0.v)`
    - 27. `Eth0`
    - 28. `dE`
    - 29. `Dp0`
    - 30. `dgamma_dx`
    - 31. `dTheta_dx`
    - 32. `ddE_dx`
    - 33. `dPth_dx0`
    - b4 arm: 34. `C`, 35. `dPth_dx1 = dPth_dx0 + C*…`
    - else: 36. `dPth_dx1 = +dPth_dx0`
    - 37. `out = dPc_deta*eta/rho - dPth_dx1*x/rho`
- **else-if b3:** 38. `out = T(0)`
- **else:**
  - 39. `xb_t`
  - 40. `gamma_t`
  - 41. `Theta_t`
  - 42. `y_t`
  - 43. `Dy_t = debye3(y_t.v)`
  - 44. `Dpy_t`
  - 45. `result0`
  - b4 arm: 46. `result1 = result0 + …`
  - else: 47. `result1 = +result0`
  - 48. `out = +result1`

TBR: every local is SSA and still live at its reverse position.
- The branch flags b0–b4 are recorded once from the integer/bool inputs wrt, eqn, debye and electronic (R4).
- There is no external state, so nothing needs a snapshot, and there are no loops (R5 does not apply).
- The TBR line lists one item per local and no R7 constants or prose. That avoids the format findings `eos_press` and `debye3` received.

Args: rho: private, Temp: private (phase and wrt are R7 control integers; out is the return output and is not listed).
Depends on: debye3
Tests (24 cases: phases 0–11, each with wrt = 0 and wrt = 1, all pass, 2496 assertions): V1 max rel err 8.5e-10 (worst: 6 PPv d/drho; exactly 0 on the ice d/dT cases) | V2 max abs err 4.3e-14 (5 Brg d/drho; condition factor 1 in every case) | V3 ok in all 24 cases
Status: review
Judgement calls:
- **Conditional in-place updates** (`if (electronic) dPth_dx = dPth_dx + …`, same for `result`). I wrote them as a two-armed if/else whose other arm is the value copy `+x` (R8). This follows the `libor_pathwise` and `sf_substeps` precedent. `return result;` became `out = +result1;`.
- **Same-name locals in the two arms.** The wrt = 1 arm reuses the names xb, gamma, Theta, y, Dy and Dpy. I renamed them with a `_t` suffix so each C++ variable is assigned exactly once, following the `rkf45_hnew` rdec/rinc precedent.
- **Phase table.** I wrote it so every switch arm, default included, assigns every table value exactly once, and I moved the arm-local constants `c`, `a` and `Kinfp` ahead of the branches. This follows `eos_press_adj`. The forward's temperature argument `T` is renamed `Temp` because `T` is the adjoint's template parameter.
- **Test points.** The domains and hand points for phases 0–6 are copied from `test_eos_press.cpp`, because the value-dependent switches are the same (debye3's region boundary at Θ/T = 4 and Θ/T0 = 4). For the ice phases the domain runs from the reference density up to the densities in the golden values, with the reference density as the hand point.
- **Registry check reports stale entries I did not cause.** `check_stale.py` exits 1 because `eos_press` is `STALE` ("forward changed since derivation"). Its forward now includes ice phases 7–11, which `eos_press_adj` does not have. As a result, eos_density, hydro_rhs, rkf45_step, evolve_step, integrate_layer and shot_residual are reported `STALE (transitive)`. `eos_dP` itself is not stale. I only report this; re-deriving `eos_press` is a separate run.