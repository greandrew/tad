`eos_press_adj` is written and all three tests pass (V1, V2, V3). It is registered at `status = "review"` and the forward hash is recorded; nothing is committed. `check_stale.py` still exits 1, but not because of `eos_press`: two sibling adjoints are stale from an earlier forward change (details under Judgement calls).

## eos_press_adj
Files: `/tmp/aad-study/C-eos_press-full-r1/src/adjoint/eos_press_adj.hpp` (new), `/tmp/aad-study/C-eos_press-full-r1/tests/adjoint/test_eos_press.cpp` (new), `/tmp/aad-study/C-eos_press-full-r1/adjoints.toml` (entry changed: `depends_on = ["debye3"]`, `status = "review"`, hash set with `--update`)

SSA:
1. `R, mFe, mSi, mMg, mO` (R7 constexpr)
2. phase table (R7; every switch arm, `default` included, assigns every item once): `eqn, n, debye, electronic, V0, K0, K0p, mmol, P0, Theta0, gamma0, beta, gammainf, e0, g, T0`
3. `Kinfp = 2*(gammainf + 1./6.)` (R7, moved ahead of the branches)
4. `b0 = (eqn == 0); b1 = (eqn == 2); b2 = !debye; b3 = electronic` (R4)
5. `V = T(mmol)/rho`
6. `eta = T(V0)/V`
7. `Pcold` = BM3 [b0] | Vinet [b1] | Keane [else]
8. [b2] `out = +Pcold`
9. [!b2] `x = V/T(V0)`
10. `xb = pow(x, T(beta))`
11. `gamma = T(gammainf) + T(gamma0-gammainf)*xb`
12. `Theta = T(Theta0)*pow(x, T(-gammainf))*exp(...)`
13. `y = Theta/Temp`
14. `Dy = debye3(y.v)`, mirrored by `debye3_adj(y, Dy)`
15. `Eth = T(3*n*R)*Temp*Dy`
16. `y0 = Theta/T(T0)`
17. `D0 = debye3(y0.v)`, mirrored by `debye3_adj(y0, D0)`
18. `Eth0 = T(3*n*R*T0)*D0`
19. `Pth` = electronic form [b3] | plain form [else]
20. `out = Pcold + Pth`

TBR: every `ad<T>` local (`V, eta, Pcold, x, xb, gamma, Theta, y, Dy, Eth, y0, D0, Eth0, Pth`) is assigned once and never overwritten, so each is live where the reverse sweep reads it. The phase table and `Kinfp` are R7 constants, and `b0` to `b3` are recorded once (R4). There are no loops in this body (debye3's bounded loop lives inside `debye3_adj`), no external state and no snapshots.

Args: rho: private, Temp: private (`phase` is R7 and gets no accumulation)

Depends on: debye3

Tests: 12 cases (phases 0–11). V1 max rel err 1.05e-09 (PPv; the others range from 2.4e-11 to 5.0e-10) | V2 max abs err 1.14e-13 (PPv; condition factor 1 in every case) | V3 ok (all 12 cases). doctest: 1298/1298 assertions passed.

Status: review

Judgement calls:
- **Renamed parameter:** the forward's `T` is `Temp` in the adjoint, because `T` is the template scalar. This follows `eos_dP_adj`.
- **Phase table:** the forward sets initial values and then overwrites some of them per case. In the adjoint each switch arm, `default` included, assigns every table item exactly once with the forward's effective value (the precedent from `eos_dP_adj`).
- **Early return:** the forward's `if (!debye) return Pcold;` is written as the `b2 = !debye` arm (`out = +Pcold`, R8), with the thermal path as its else arm.
- **Test points:** phases 0–6 reuse the domains and points of the verified `test_eos_dP.cpp`. Its comment says they were built for eos_press's Θ(ρ) and keep y0 more than 10h from debye3's y = 4 boundary. For the ice phases (7–11) I chose the domains myself: ρ from ρ0 = mmol/V0 upward, with ρ0 as a hand point. There are no kinks there, and ∂P/∂T = 0.
- **Stale entries, reported and not fixed:** `check_stale.py` exits 1 with `STALE: eos_dP` and `STALE: eos_dTdm` (their forward files changed since they were derived). It also reports these as `STALE (transitive)`: `eos_density`, `hydro_rhs`, `rkf45_step`, `evolve_step`, `integrate_layer`, `shot_residual`. `eos_press` is not stale. The existing `eos_dP_adj` phase table covers only phases 0–6 plus `default`, which looks like the forward gained the ice phases (7–11) after it was derived. They need to be re-derived leaves-first in separate runs.