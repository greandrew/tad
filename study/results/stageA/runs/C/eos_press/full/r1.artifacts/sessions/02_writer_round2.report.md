## eos_press_adj
Files: `/tmp/aad-study/C-eos_press-full-r1/src/adjoint/eos_press_adj.hpp` (rewritten); `/tmp/aad-study/C-eos_press-full-r1/adjoints.toml` (status `failed` → `review`, hash re-recorded with `--update`, unchanged at d5da0bd3…). `/tmp/aad-study/C-eos_press-full-r1/tests/adjoint/test_eos_press.cpp` is unchanged because the reverse sweep, domains and points did not change.
SSA:
1. `V = T(mmol)/rho`
2. `eta = T(V0)/V`
3. `Pcold` = BM3 if b1, else Vinet if b2, else Keane
4. `x = V/T(V0)`
5. `xb = pow(x, T(beta))`
6. `gamma`
7. `Theta`
8. `u1 = Theta/Temp`
9. `D1 = debye3(u1.v)` ↔ `debye3_adj(u1, D1)`
10. `Eth`
11. `u0 = Theta/T(T0)`
12. `D0 = debye3(u0.v)` ↔ `debye3_adj(u0, D0)`
13. `Eth0`
14. `Pth` = electronic arm if b3, else plain arm
15. `out = Pcold + Pth`

Before these, the phase constants are single `const` selections on `phase`, and `b1 = (eqn == 0)`, `b2 = (eqn == 2)`, `b3 = electronic` are recorded (R4).
TBR: b1 recorded (R4); b2 recorded (R4); b3 recorded (R4); V (stmt 1) live; eta (2) live; Pcold (3) live; x (4) live; xb (5) live; gamma (6) live; Theta (7) live; u1 (8) live; D1 (9) live; Eth (10) live; u0 (11) live; D0 (12) live; Eth0 (13) live; Pth (14) live. There is no external state and there are no loops.
Args: rho: private, Temp: private. `phase` is an R7 int with no accumulation; `out` is the seeded return, not listed.
Depends on: debye3
Tests: V1 max rel err 3.46e-10 (Fe liquid; others 2.0e-11 to 2.95e-10) | V2 max abs err 2.27e-13 (PPv; others 1.07e-14 to 5.68e-14, condition factor 1 on all 7 phases) | V3 ok (all 7 phases). 830/830 assertions passed.
Status: review
Judgement calls:
- **Finding 1 (R1):** the switch is gone. Each of eqn, n, electronic, V0, K0, K0p, mmol, P0, Theta0, gamma0, beta, gammainf, e0, g and T0 is now one `const` initialisation, a ternary chain on `phase`. The fallback keeps the forward's default case: eqn 0, n 1, electronic false, P0 0.0, T0 300.0, NaN elsewhere.
  - The NaN fallback is written `double(NAN)`. Otherwise the innermost ternary against the `float` macro `NAN` could take type `float`.
  - `mmol` keeps the forward's expression text (`2 * mMg + mSi + 4 * mO`, `mMg + mSi + 3 * mO`) and V0 for phase 0 keeps `mFe / 8.43`, so the values are bitwise the same.
  - `Kinfp` stays hoisted, as before.
- **Finding 2 (R7):** I kept the constants as `const double`, not `T`, so that each `T(expr)` is bitwise the forward's `S(expr)`, including for `float`. The precedent is libor_pathwise_adj. The header comment says so.
- **Finding 3:** the TBR line now drops the constants item and lists b1, b2 and b3 as separate items.
- **Finding 4:** no action.
- **Unverified:** I wrote a scratch program in `/tmp/eos_scratch` to confirm `out.v` matches the forward bitwise for `double`/`float` on phases -1 to 7. It was blocked by permissions and never ran, so bitwise agreement is unconfirmed, especially for `float` and out-of-range phases. The only related evidence is V3, which checks `y.v` against `f<double>` to 1e-14.
- **Registry:** `reviewer_notes` still holds the previous REJECT text, because the main agent owns that field.

`check_stale.py` reports "registry OK" with no STALE (transitive) entries, only PENDING eos_dP, eos_density, eos_dTdm, hydro_rhs, rkf45_step, evolve_step, integrate_layer and shot_residual. Nothing was committed.