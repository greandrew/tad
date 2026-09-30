## eos_dP_adj
Files:
- written: /tmp/aad-study/C-eos_dP-full-r3/src/adjoint/eos_dP_adj.hpp
- written: /tmp/aad-study/C-eos_dP-full-r3/tests/adjoint/test_eos_dP.cpp
- changed: /tmp/aad-study/C-eos_dP-full-r3/adjoints.toml (the eos_dP entry)

Signature: `eos_dP_adj(ad<T>& rho, ad<T>& Temp, int phase, int wrt, ad<T>& out)`

SSA:
0. The phase table is R7 and in single-assignment form: every arm assigns every table local once, `default` included. Three R7 constants are hoisted here: `c = 0.75*(K0p-4)`, `a = 1.5*(K0p-1)`, `Kinfp = 2*(gammainf+1/6)`.
1. `bw = (wrt == 0)`
2. `b0 = (eqn == 0)`
3. `b1 = (eqn == 2)`
4. `b2 = electronic`
5. `V = T(mmol)/rho`
6. `x = V/T(V0)`
7. `xb = pow(x,T(beta))`
8. `gamma = T(gammainf) + T(gamma0-gammainf)*xb`
9. `Theta = T(Theta0)*pow(x,T(-gammainf))*exp(T((gamma0-gammainf)/beta)*(T(1)-xb))`
10. `y = Theta/Temp`
11. `Dy = debye3(y.v)`, mirrored by `debye3_adj(y, Dy)`
12. `Dpy = T(3)/expm1(y) - T(3)*Dy/y`

On the `bw` arm:
13. `eta = T(V0)/V`
- If `b0`:
  - 14. `e23 = pow(eta,T(2/3))`
  - 15. `dPc_deta` = the BM3 expression
- Else if `b1`:
  - 16. `u = pow(eta,T(-1/3))`
  - 17. `dPc_du` = the Vinet expression
  - 18. `dPc_deta = dPc_du*(T(-1/3)*u*u*u*u)`
- Else:
  - 19. `dPc_deta` = the Keane expression

20. `Eth = T(3nR)*Temp*Dy`
21. `y0 = Theta/T(T0)`
22. `D0 = debye3(y0.v)`, mirrored by `debye3_adj(y0, D0)`
23. `Eth0 = T(3nR·T0)*D0`
24. `dE = Eth - Eth0`
25. `Dp0 = T(3)/expm1(y0) - T(3)*D0/y0`
26. `dgamma_dx = T((gamma0-gammainf)*beta)*xb/x`
27. `dTheta_dx = -gamma*Theta/x`
28. `ddE_dx = T(3nR)*(Dpy-Dp0)*dTheta_dx`
29. `dPth_dx0` = the thermal-pressure expression
- If `b2`:
  - 30. `C` = the electronic-term coefficient
  - 31. `dPth_dx1 = dPth_dx0 + C*T(g-1)*pow(x,T(g-2))`
- Else:
  - 32. `dPth_dx1 = +dPth_dx0`
33. `out = dPc_deta*eta/rho - dPth_dx1*x/rho`

On the `!bw` arm:
34. `res0 = T(1E-10)*gamma*T(3nR)*(Dy - y*Dpy)/V`
- If `b2`:
  - 35. `out = res0 + T(1.5E-16·n·R·e0)*pow(x,T(g))*T(g)/V*(T(2)*Temp)`
- Else:
  - 36. `out = +res0`

The reverse sweep is this list in reverse order with `adj()` on each left-hand side. The branches are mirrored as blocks on the same recorded bools.

TBR:
- `bw`, `b0`, `b1` and `b2` are recorded once from R7 integers and stay live (R4).
- Every `ad<T>` local from statements 5–34 is live at its reverse position (R1/R2). Locals assigned inside an arm are declared ahead of the branches and are live on that arm.
- There is no external state, no snapshot and no loop storage in this function. debye3's bounded loop is inside `debye3_adj`.
- The TBR line has one item per local or bool, with no R7 constants and no prose. I did this because the `eos_press` and `debye3` reviews flagged lumped constants and prose items.

Args: rho: private, Temp: private. phase and wrt are R7 and receive no accumulation; `out` is the return output.

Depends on: debye3

Tests: 14 cases (7 phases × wrt 0/1); results below are the worst case across them. Domains and hand points are the ones used for `eos_press`.
- V1 max rel err 8.5e-10 (worst: PPv drho; every dT case is ≤ 4.9e-12)
- V2 max abs err 2.1e-14 (condition factor 1 everywhere)
- V3 ok (all 14 cases)
- doctest: 1596 of 1596 assertions passed

`check_stale.py` reports "registry OK", with no STALE (transitive) entries. The dependents `eos_density`, `eos_dTdm` and `shot_residual` are still `pending`.

Status: review. The hash was recorded with `--update`. Nothing was committed.

Judgement calls:
1. **Phase table in SSA form.** The forward sets defaults and then overrides them inside the switch. I wrote it so every arm assigns every table local exactly once with the forward's value. This follows the verified `eos_press` adjoint.
2. **Hoisted arm constants.** The arm-local R7 constants `c`, `a` and `Kinfp` are computed once ahead of all branches, so the mirrored arms can see them. They are plain doubles, and on the `wrt != 0` path they are computed but not used.
3. **`result` maps onto `out`.** The forward's `result` becomes `out`, assigned once on each path. The in-place update inside the `electronic` branch becomes a phi: `dPth_dx1 = +dPth_dx0` on the other arm, and `out = +res0` on the non-electronic `wrt != 0` arm. This follows the libor_pathwise and rkf45_hnew precedents.
4. **Test points reused from `eos_press`.** The only value-dependent switches are debye3's region boundaries at `Theta/T = 4` and `Theta/T0 = 4`, and they fall at the same places. They are continuous to double rounding, and the V1 hand points keep a margin much larger than 10h from them.