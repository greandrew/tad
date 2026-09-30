## eos_press_adj
Files: written `/tmp/aad-study/C-eos_press-full-r0/src/adjoint/eos_press_adj.hpp` and `/tmp/aad-study/C-eos_press-full-r0/tests/adjoint/test_eos_press.cpp`; changed the `eos_press` entry in `/tmp/aad-study/C-eos_press-full-r0/adjoints.toml` (`depends_on = ["debye3"]`, `status = "review"`, hash set with `--update`).
SSA:
1. `R` (constexpr)
2. `mFe`
3. `mSi`
4. `mMg`
5. `mO`
6. Phase table, all R7: `eqn, n, debye, electronic, V0, K0, K0p, mmol, P0, Theta0, gamma0, beta, gammainf, e0, g, T0`. Every switch arm, `default` included, assigns each of these once.
7. `Kinfp = 2*(gammainf + 1/6)` (R7, moved up so both sweeps can see it)
8. `b0 = (eqn == 0)`
9. `b1 = (eqn == 2)`
10. `b2 = !debye` (the forward's early return)
11. `b3 = electronic`
12. `V = T(mmol)/rho`
13. `eta = T(V0)/V`
14. `Pcold`: one arm each for `b0` BM3, `b1` Vinet and Keane
15. `x = V/T(V0)`
16. `xb = pow(x, T(beta))`
17. `gamma`
18. `Theta`
19. `y = Theta/Temp`
20. `Dy = debye3(y.v)`, mirrored by `debye3_adj(y, Dy)`
21. `Eth = T(3nR)*Temp*Dy`
22. `y0 = Theta/T(T0)`
23. `D0 = debye3(y0.v)`, mirrored by `debye3_adj(y0, D0)`
24. `Eth0`
25. `Pth`: arms on `b3`
26. `out`: `+Pcold` when `b2`, otherwise `Pcold + Pth`

Statements 15–25 run only in the `!b2` arm.
TBR: Every local is SSA, so all are live at their reverse position. `b0`–`b3` are recorded once. The table constants and `Kinfp` are R7. No loops, no external state written, no snapshots.
Args: rho: private, Temp: private
Depends on: debye3
Tests (all 12 phases, 0–11):
- V1 max rel err 1.05e-09, worst on PPv (other phases 2.4e-11 to 5.0e-10).
- V2 max abs err 1.14e-13, worst on PPv; condition factor 1 on every phase.
- V3 ok on all 12 phases.
- doctest: 1348/1348 assertions passed; the build had no warnings.
Status: review
Judgement calls:
- The forward's parameter `T` is renamed `Temp`, because `T` is the adjoint's template scalar.
- The phase table stays plain `double`/`int`/`bool`, as in the forward, and is written in SSA form.
- `Kinfp` is moved ahead of the branches.
- The early `return Pcold` became an if/else on `b2 = !debye`, with `out = +Pcold` (R8).
- The inline `debye3(Theta / T)` and `debye3(Theta / S(T0))` arguments became the SSA locals `y` and `y0`, so `debye3_adj` has leaves to act on. These choices follow the verified `eos_dP_adj` and `eos_dTdm_adj`.
- Phases 0–6 use the domains and points from `test_eos_dP.cpp`.
- For the ice phases 7–11 I chose the domains myself, and their reference densities are rounded (0.921, 1.2714, 1.4424, 1.7697). Python was denied, and there is no kink there, so exact values don't matter.
- The unknown-id NaN path is not tested, because V3 can't compare NaN.

For you to decide: `python3 tools/check_stale.py` exits 1. It reports `STALE: eos_dP` and `STALE: eos_dTdm` as directly stale ("forward changed since derivation"), not transitive. I did not touch either forward file; their timestamps are 06:07 and 07:12 today, so this came from an earlier change. It also reports STALE (transitive) for eos_density, hydro_rhs, rkf45_step, evolve_step, integrate_layer and shot_residual. I left all of these alone. The step order says eos_dP comes first, then eos_dTdm and the rest, each in its own run. Nothing was committed.