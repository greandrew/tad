## eos_press_adj
Files: written `/tmp/aad-study/C-eos_press-full-r3/src/adjoint/eos_press_adj.hpp` and `/tmp/aad-study/C-eos_press-full-r3/tests/adjoint/test_eos_press.cpp`; changed the `eos_press` entry in `/tmp/aad-study/C-eos_press-full-r3/adjoints.toml` (`status = "review"`, `depends_on = ["debye3"]`, `forward_sha256` set by `--update`).
SSA:
1–5. `R, mFe, mSi, mMg, mO`: R7 constexpr.
6. Phase table `switch`. Every arm, default included, assigns each of `eqn, n, debye, electronic, V0, K0, K0p, mmol, P0, Theta0, gamma0, beta, gammainf, e0, g, T0` once (R7).
7. `Kinfp = 2*(gammainf + 1/6)`: R7, moved up from the Keane arm.
8. `b0 = (eqn == 0)`
9. `b1 = (eqn == 2)`
10. `b2 = !debye`
11. `b3 = electronic`
12. `V = T(mmol)/rho`
13. `eta = T(V0)/V`
14. `Pcold` = b0 ? BM3 : b1 ? Vinet : Keane
15. If b2 (the forward's early return): `out = +Pcold`. Otherwise statements 16–27 run:
16. `x = V/T(V0)`
17. `xb = pow(x, T(beta))`
18. `gamma`
19. `Theta`
20. `y = Theta/Temp`
21. `Dy = debye3(y.v)`
22. `Eth = T(3*n*R)*Temp*Dy`
23. `y0 = Theta/T(T0)`
24. `D0 = debye3(y0.v)`
25. `Eth0 = T(3*n*R*T0)*D0`
26. `Pth` = b3 ? with the electronic term : without it
27. `out = Pcold + Pth`

The reverse sweep is this list in reverse order. The b2, b3 and b0/b1 blocks are mirrored, and `debye3_adj(y0, D0)` and `debye3_adj(y, Dy)` sit at the mirrored positions.
TBR: all table values, `Kinfp` and the math constants are R7 constants. b0–b3 are recorded once from R7 values (R4). V, eta, Pcold, x, xb, gamma, Theta, y, Dy, Eth, y0, D0, Eth0 and Pth are each assigned once and still hold their values when the reverse sweep reads them. Nothing external is written, so nothing needs a snapshot.
Args: rho: private, Temp: private (phase is an R7 int and gets no accumulation)
Depends on: debye3
Tests (ctest `adjoint_eos_press`, 12 cases for phase ids 0–11, 1348/1348 assertions passed):
- **V1 max rel err:** 1.05e-9 (PPv, the worst case); the other phases range from 2.4e-11 to 5.0e-10.
- **V2 max abs err:** 1.14e-13 (PPv); condition factor 1 in every case.
- **V3:** ok in all 12 cases.
Status: review
Judgement calls:
- The forward's temperature argument `T` is named `Temp` in the adjoint, because `T` is the scalar template parameter there. eos_dP_adj does the same.
- I moved the Keane arm's R7 constant `Kinfp` above the branches so that both sweeps see it. For the ice phases it evaluates to NaN and is never used. eos_dP_adj does the same.
- The early return `return Pcold;` becomes `out = +Pcold;` in a recorded `b2 = !debye` arm (R8).
- The two `debye3` arguments became their own SSA locals `y` and `y0` so that the composite-call form applies.
- The registry had `depends_on = []`, but the forward calls `debye3` twice, so I set it to `["debye3"]`.
- The V1 and V2/V3 points for phases 0–6 are copied from `test_eos_dP.cpp`. Its header says they are eos_press's points, and Θ(ρ) is the same function in both, so the debye3 y = 4 margins still hold.
- The ice-phase densities at zero pressure are given to about 6 digits rather than exactly (e.g. 0.921027). Those phases have no kink, so this does not matter.

`check_stale.py` exits 1, but `eos_press` itself is not stale. I'm reporting these, not fixing them:
- **STALE (own forward changed):** `eos_dP`, `eos_dTdm`. The current `eos_dP` forward has phases 7–11 and the `debye` flag, and `eos_dP_adj` has neither.
- **STALE (transitive):** `eos_density`, `hydro_rhs`, `rkf45_step`, `evolve_step`, `integrate_layer`, `shot_residual`.

Nothing was committed.