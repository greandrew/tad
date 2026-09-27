## eos_dP_adj
Files: written `/tmp/aad-study/C-eos_dP-full-r0/src/adjoint/eos_dP_adj.hpp` and `/tmp/aad-study/C-eos_dP-full-r0/tests/adjoint/test_eos_dP.cpp`; changed the `eos_dP` entry in `/tmp/aad-study/C-eos_dP-full-r0/adjoints.toml`.
SSA:
 1–5. `R, mFe, mSi, mMg, mO` constexpr (R7)
 6. phase table switch, where every arm (default included) assigns `eqn, n, electronic, V0, K0, K0p, mmol, Theta0, gamma0, beta, gammainf, e0, g, T0` once (R7)
 7. `c = 0.75*(K0p-4)` · 8. `a = 1.5*(K0p-1)` · 9. `Kinfp = 2*(gammainf+1./6.)` (R7, hoisted)
 10. `bw = (wrt==0)` · 11. `b0 = (eqn==0)` · 12. `b1 = (eqn==2)` · 13. `b2 = electronic`
 14. `V = T(mmol)/rho` · 15. `x = V/T(V0)` · 16. `xb = pow(x,T(beta))` · 17. `gamma` · 18. `Theta` · 19. `y = Theta/Temp` · 20. `Dy = debye3(y.v)` ↔ `debye3_adj(y, Dy)` · 21. `Dpy = T(3)/expm1(y) - T(3)*Dy/y`
 bw arm: 22. `eta = T(V0)/V`
  - b0: 23. `e23` · 24. `dPc_deta` (BM3)
  - b1: 25. `u` · 26. `dPc_du` · 27. `dPc_deta = dPc_du*(…u⁴)`
  - else: 28. `dPc_deta` (Keane)
 29. `Eth` · 30. `y0 = Theta/T(T0)` · 31. `D0 = debye3(y0.v)` ↔ `debye3_adj(y0, D0)` · 32. `Eth0` · 33. `dE` · 34. `Dp0` · 35. `dgamma_dx` · 36. `dTheta_dx` · 37. `ddE_dx` · 38. `dPth_dx0`
  - b2: 39. `C` · 40. `dPth_dx1 = dPth_dx0 + C*…`
  - else: 41. `dPth_dx1 = +dPth_dx0`
 42. `out = dPc_deta*eta/rho - dPth_dx1*x/rho`
 else arm: 43. `result0 = T(1E-10)*gamma*…/V`
  - b2: 44. `out = result0 + …`
  - else: 45. `out = +result0`
 The reverse sweep is statements 42…22 and 45…43 mirrored inside the same recorded bools, then 21…14.
TBR: The constants in statements 1–9 are R7 and are listed one item each. `bw, b0, b1, b2` are recorded once, from R7 ints (R4). All `ad<T>` locals (statements 14–43) are single-assignment and live at their reverse position. There are no loops, no external state and no snapshots.
Args: rho: private, Temp: private (the forward's `T`, renamed because `T` is the template scalar). `phase` and `wrt` are R7 ints and receive no accumulation.
Depends on: debye3
Tests: V1 max rel err 8.54e-10 (worst case: PPv drho; drho cases 9.4e-12…8.5e-10, dT cases 3.4e-14…4.9e-12) | V2 max abs err 2.13e-14 (PPv drho; condition factor 1 in all 14 cases) | V3 ok (all 14 cases: 7 phases × wrt 0/1). ctest `adjoint_eos_dP` passed (1596 assertions) and the build has no warnings. `check_stale.py` reports "registry OK" with no STALE (transitive) dependents. The pending dependents `eos_density`, `eos_dTdm` and `shot_residual` are still listed as PENDING.
Status: review
Judgement calls:
1. **Updates under `electronic`.** `dPth_dx = dPth_dx + …` and `result = result + …` sit inside `if (electronic)`. In SSA the arm that does not take the update closes with a value copy: `dPth_dx1 = +dPth_dx0` and `out = +result0`. This follows `piecewise_mix_adj` (`lo2 = +y` in the else arm).
2. **The returned local `result`.** Its last assignment on each path is written directly to `out` instead of adding a trailing `out = +result`. The first assignment in the `wrt == 1` arm is renamed `result0`.
3. **Constants and branch bools.** The arm-local R7 constants `c`, `a` and `Kinfp` are hoisted ahead of the branch chain so both sweeps see them. The phase table repeats the forward's initialisers in every switch arm, and all four bools are recorded up front. All three follow the verified `eos_press_adj`.
4. **TBR line format.** The eos_press review flagged "a prose item and lumped constants on the TBR line". So this TBR line gives each R7 constant its own `;`-separated item and has no prose item.
5. **Test points.** The test reuses eos_press's per-phase domains and V1/V2/V3 points. Θ(ρ) is the same function in both, so the V1 points keep the same >10h margin from debye3's boundary at 4 (where y0 = Θ/T0 = 4). A central difference that straddles debye3's region boundaries or exp-sum count flips changes the value by far less than V1 can resolve, the same argument as in test_eos_press.cpp.