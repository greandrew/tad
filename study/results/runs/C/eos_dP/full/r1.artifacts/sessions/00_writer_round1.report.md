## eos_dP_adj
Files: written `/tmp/aad-study/C-eos_dP-full-r1/src/adjoint/eos_dP_adj.hpp` and `/tmp/aad-study/C-eos_dP-full-r1/tests/adjoint/test_eos_dP.cpp`; changed `/tmp/aad-study/C-eos_dP-full-r1/adjoints.toml` (the `eos_dP` entry: `depends_on = ["debye3"]`, `status = "review"`, hash recorded with `--update`)
SSA: stmt 0 is all the non-differentiated setup (R7/R4): constexpr R, mFe, mSi, mMg, mO; the phase table switch, where every arm assigns eqn, n, electronic, V0, K0, K0p, mmol, Theta0, gamma0, beta, gammainf, e0, g, T0 exactly once; hoisted c, a, Kinfp; recorded bw = (wrt == 0), b0 = (eqn == 0), b1 = (eqn == 2), b2 = electronic.
1 V = T(mmol)/rho · 2 x = V/T(V0) · 3 xb = pow(x,T(beta)) · 4 gamma · 5 Theta · 6 y = Theta/Temp · 7 Dy = debye3(y.v) (reverse: debye3_adj(y, Dy)) · 8 Dpy = T(3)/expm1(y) − T(3)*Dy/y ·
[bw] 9 eta = T(V0)/V · [b0] 10 e23 · [b1] 11 u, 12 dPc_du · 13 dPc_deta [b0 | b1 | Keane] · 14 Eth · 15 y0 = Theta/T(T0) · 16 D0 = debye3(y0.v) (reverse: debye3_adj(y0, D0)) · 17 Eth0 · 18 dE · 19 Dp0 · 20 dgamma_dx · 21 dTheta_dx · 22 ddE_dx · 23 dPth_dx0 · [b2] 24 C, 25 dPth_dx1 = dPth_dx0 + C*… | else 25 dPth_dx1 = +dPth_dx0 · 26 result1 = dPc_deta*eta/rho − dPth_dx1*x/rho ·
[!bw] 27 result0 · 28 [b2] result1 = result0 + … | else result1 = +result0 ·
29 out = +result1.
The reverse sweep is this list mirrored, with the nested branches mirrored as blocks on the same bools.
TBR: nothing needs snapshotting. There is no external state and no in-place update after the SSA renames, and no loops. Every ad<T> local (stmts 1–28) stays live and unchanged at its reverse position. The R7 constants and b-bools are recorded once. The TBR line lists every local as its own item, with no prose and no lumped constants.
Args: rho: private, Temp: private (phase and wrt are R7, so they get no accumulation; out is the return output and is not listed)
Depends on: debye3
Tests (14 specs: phases 0–6 × wrt 0/1, 11–12 points each): V1 max rel err 8.55e-10 (worst: PPv drho; others 3.4e-14 to 1.3e-10) | V2 max abs err 2.13e-14 (worst: PPv drho; condition factor 1 on all specs) | V3 ok on all 14. `ctest -R adjoint_eos_dP`: Passed. `check_stale.py`: registry OK, no STALE (transitive) dependents. `eos_density`, `eos_dTdm` and `shot_residual` still depend on eos_dP and remain `pending`.
Status: review
Judgement calls:
1. **Phi copies for the in-place updates.** The forward's `if (electronic) dPth_dx = dPth_dx + …` and `result = result + …` became SSA renames. In the arm that leaves the value unchanged I wrote a `+x` copy (`dPth_dx1 = +dPth_dx0;`, `result1 = +result0;`), which is how `sf_substeps_adj.hpp` does it.
2. **`return result;` became `out = +result1;`**, with its mirror `adj(out) = +result1;`.
3. **Constants moved to the top.** The forward defines c (BM3), a (Vinet) and Kinfp (Keane) inside their branches. I compute them once before the branches so both sweeps can use them (`eos_press_adj` does the same for Kinfp). They are plain constants, so this changes no values.
4. **Phase table in single-assignment form.** As in `eos_press_adj`, every switch arm, including default, assigns every table constant once. Where a case doesn't set a value, it gets the forward's starting value (NaN, or 300.0 for T0).
5. **Branch-local variables declared up front.** Locals that exist only inside a branch are declared before the branches and assigned once in their arm (the `debye3_adj` pattern).
6. **Parameter rename.** The forward's T is renamed Temp because T is the template parameter (as in `eos_press_adj`).
7. **Test points copied from `eos_press`.** Domains and hand-chosen points come from `test_eos_press.cpp`, because Θ(ρ) and both debye3 arguments are the same. eos_dP uses debye3 only through its values, and those are continuous across debye3's region switch at 4 and its term-count changes, to within rounding.