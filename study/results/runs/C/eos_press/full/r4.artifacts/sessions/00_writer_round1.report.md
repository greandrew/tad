## eos_press_adj
Files: written `/tmp/aad-study/C-eos_press-full-r4/src/adjoint/eos_press_adj.hpp` and `/tmp/aad-study/C-eos_press-full-r4/tests/adjoint/test_eos_press.cpp`; changed `/tmp/aad-study/C-eos_press-full-r4/adjoints.toml` (the eos_press entry: `status = "review"`, `depends_on = ["debye3"]`, hash set by `--update` to 92c7a1e76a0e…)
SSA:
1–5 `R, mFe, mSi, mMg, mO` (constexpr, R7);
6 phase table `eqn, n, debye, electronic, V0, K0, K0p, mmol, P0, Theta0, gamma0, beta, gammainf, e0, g, T0` (R7; each of the 12 switch arms and default assigns each once);
7 `Kinfp = 2*(gammainf + 1/6)` (R7, hoisted);
8 `b0 = (eqn == 0)`; 9 `b1 = (eqn == 2)`; 10 `b2 = (!debye)`; 11 `b3 = electronic`;
12 `V = T(mmol)/rho`; 13 `eta = T(V0)/V`;
14/15/16 `Pcold` = BM3 [b0] / Vinet [b1] / Keane [else];
[b2] 17 `out = +Pcold`;
[!b2] 18 `x = V/T(V0)`; 19 `xb = pow(x, T(beta))`; 20 `gamma`; 21 `Theta`; 22 `y = Theta/Temp`; 23 `Dy = debye3(y.v)`; 24 `Eth = T(3nR)*Temp*Dy`; 25 `y0 = Theta/T(T0)`; 26 `D0 = debye3(y0.v)`; 27 `Eth0 = T(3nR·T0)*D0`; 28/29 `Pth` electronic [b3] / plain [else]; 30 `out = Pcold + Pth`.
The reverse sweep mirrors these; 23 and 26 become `debye3_adj(y, Dy)` and `debye3_adj(y0, D0)` at the mirrored positions.
TBR: The phase table and `Kinfp` are R7 constants. `b0`–`b3` are recorded once (R4). Every `ad<T>` local is single-assignment and still live when the reverse sweep reaches it. Nothing external is written, so there are no snapshots and no loops.
Args: rho: private, Temp: private (phase is R7 and gets no accumulation; the return output is not listed)
Depends on: debye3 (verified)
Tests: V1 max rel err 1.05e-9 (PPv; other phases 2.4e-11 … 5.0e-10) | V2 max abs err 1.14e-13 (PPv; condition factor 1 in all 12 cases) | V3 ok (all 12 phases, 0–11). doctest reports 1298/1298 assertions passed.
Status: review
Judgement calls:
- **Parameter rename:** the forward's parameter `T` is called `Temp` in the adjoint, because `T` is the template scalar. The verified `eos_dP_adj` does the same.
- **Phase table:** the forward sets defaults and then overrides them per case. I rewrote this so each switch arm (default included) assigns every constant exactly once, with the forward's values. This follows the `eos_dP_adj` form.
- **Kinfp hoisted:** in the forward it is local to the Keane arm. I moved it ahead of the branches so both sweeps of that arm can see it.
- **Early return:** the forward's `if (!debye) return Pcold;` is recorded as `b2`. Its arm is `out = +Pcold;` (R8), and the thermal part sits in the `else` block.
- **debye3 arguments:** `Theta / T` and `Theta / T0` are passed to `debye3` directly in the forward. I made them the SSA locals `y` and `y0` so that `debye3_adj` can take them.
- **Registry:** `depends_on` was `[]` even though the forward calls `debye3` twice. I set it to `["debye3"]`.
- **Ice-phase test data:** the domains and the reference-state points (ρ0 = 18.01528/V0) for phases 7–11 are my own choice. I found no existing ice-phase test to copy. The points for phases 0–6 come from `test_eos_dP.cpp`, which says they are eos_press's.

Registry check (reported only, not fixed): `check_stale.py` still exits 1. None of it is caused by eos_press:
- **STALE:** eos_dP and eos_dTdm.
- **STALE (transitive):** eos_density, hydro_rhs, rkf45_step, evolve_step, integrate_layer and shot_residual.

The likely reason for eos_dP: its forward now has the ice phases 7–11, but the switch in `src/adjoint/eos_dP_adj.hpp` has only cases 0–6 plus default. So `eos_dP_adj` gives NaN for phases 7–11 where the forward gives a finite value, and its test covers only phases 0–6. It should be re-derived leaves-first (eos_dP, then eos_dTdm and the others) in separate runs. Nothing was committed.