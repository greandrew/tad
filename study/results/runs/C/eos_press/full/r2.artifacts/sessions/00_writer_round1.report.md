## eos_press_adj
All three checks pass on all 12 phases, and the entry is now at `status = "review"` with the forward hash recorded. `check_stale.py` still exits 1. That comes from other entries, listed at the end, not from this one.

Files:
- written: `/tmp/aad-study/C-eos_press-full-r2/src/adjoint/eos_press_adj.hpp`
- written: `/tmp/aad-study/C-eos_press-full-r2/tests/adjoint/test_eos_press.cpp`
- changed: `/tmp/aad-study/C-eos_press-full-r2/adjoints.toml` (eos_press entry: `depends_on = ["debye3"]`, `status = "review"`, `forward_sha256` set by `--update`)

SSA:
1–5. `R, mFe, mSi, mMg, mO` constexpr (R7)
6. phase table (switch on phase): every arm, default included, assigns each of `eqn, n, debye, electronic, V0, K0, K0p, mmol, P0, Theta0, gamma0, beta, gammainf, e0, g, T0` exactly once (R7)
7. `Kinfp = 2*(gammainf + 1./6.)` (R7, moved ahead of the branches)
8. `b0 = (eqn == 0)`
9. `b1 = (eqn == 2)`
10. `b2 = !debye`
11. `b3 = electronic`
12. `V = T(mmol)/rho`
13. `eta = T(V0)/V`
14 | 15 | 16. `Pcold` = BM3 [b0] | Vinet [b1] | Keane [else]
17. [b2] `out = +Pcold`
18–30. [else]
    - 18 `x = V/T(V0)`
    - 19 `xb`
    - 20 `gamma`
    - 21 `Theta`
    - 22 `y = Theta/Temp`
    - 23 `Dy = debye3(y.v)`
    - 24 `Eth`
    - 25 `y0 = Theta/T(T0)`
    - 26 `D0 = debye3(y0.v)`
    - 27 `Eth0`
    - 28 | 29 `Pth` (electronic [b3] | not)
    - 30 `out = Pcold + Pth`

The reverse sweep is the exact mirror. `debye3_adj(y0, D0)` and `debye3_adj(y, Dy)` sit at the mirrored positions.

TBR: R7 constants (stmts 1–7) and b0–b3 are each recorded once (R4). Every `ad<T>` local (`V, eta, Pcold, x, xb, gamma, Theta, y, Dy, Eth, y0, D0, Eth0, Pth`) is assigned once and still live at its reverse position. No external state, no loops, no snapshots.
Args: rho: private, Temp: private (phase is an R7 int; the return output is not listed)
Depends on: debye3
Tests (from `ctest -R adjoint_eos_press -V`, 1348/1348 assertions passed):
- V1 max rel err 1.05e-09 (worst case PPv; other phases 2.4e-11 to 5.0e-10)
- V2 max abs err 1.14e-13 (PPv; condition factor 1 on every phase)
- V3 ok (all 12 phases)

Status: review

Judgement calls:
1. **Rename:** the forward's parameter `T` is called `Temp` in the adjoint, because `T` is the template scalar. This follows `eos_dP_adj` and `eos_dTdm_adj`.
2. **Early return:** `if (!debye) return Pcold;` is recorded as `b2 = !debye`. The early-return arm (`out = +Pcold`, R8) comes first and the rest of the function is its else arm.
3. **Kinfp:** it lives inside the Keane arm in the forward. It is moved ahead of the branches so both sweeps can see it (same approach as `eos_dP_adj`).
4. **Composite-call arguments:** the arguments of the two `debye3` calls (`Theta / T` and `Theta / S(T0)`) are made into SSA locals `y` and `y0`, so the calls fit the canonical form.
5. **Test domains:** phases 0–6 reuse `test_eos_dP.cpp`'s domains and points. I chose the ice domains (ids 7–11) myself, starting just below each zero-pressure density (0.921, 1.271, 1.271, 1.442, 1.770 g/cm³) and running to a few times compression. Temperature is arbitrary for the ice phases, since their pressure does not depend on it.
6. **Phase ids not tested:** an id outside 0–11 gives NaN, which V3 cannot compare, so it has no test case.

Registry check after `--update`, which you asked me to report but not fix:
- **Direct STALE, "forward changed since derivation":** eos_dP and eos_dTdm. I did not edit their forward files, so this state was there before this run. They need re-deriving: eos_dP first, then eos_dTdm.
- **STALE (transitive):** eos_density, hydro_rhs, rkf45_step, evolve_step, integrate_layer, shot_residual. Re-derive these after eos_dP and eos_dTdm, leaves first.