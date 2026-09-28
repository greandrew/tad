## shot_residual_adj
`shot_residual_adj` passes V1, V2 and V3 on three cases and is registered at `review`. One problem needs your decision: the inside-out extrapolation arm (`bex`) is untested. The only way to reach it is through `integrate_layer`'s P_stop exit, and there the already-verified `integrate_layer_adj` returns NaN adjoints while the `f<dual>` tangent stays finite. I confirmed this with a temporary test case that called `integrate_layer_adj` directly: core segments from 1, 5 and 20 GPa down to P ≤ 1e5 µbar gave NaN in every input adjoint, with tangent dP/dP0 ≈ 0.92–0.999. The cause is the known callee limitation (a retry after a non-finite right-hand side leaves NaN in the reverse sweep), which `test_integrate_layer.cpp` lists as not covered. So at any shot where the pressure hits P0 before the fitting mass, the gradient of this function is NaN. Fixing it means re-deriving `integrate_layer` (or `evolve_step`), which is outside this task. I removed the temporary test case.

Files: written `/tmp/aad-study/C-shot_residual-full-r3/src/adjoint/shot_residual_adj.hpp` and `/tmp/aad-study/C-shot_residual-full-r3/tests/adjoint/test_shot_residual.cpp`; changed `/tmp/aad-study/C-shot_residual-full-r3/adjoints.toml` (entry `shot_residual`: `status = "review"`, `depends_on`, hash set by `--update`).

SSA: (plain-T and control lines are forward-only, no mirror)
1 `Mc = fc*M`
2 `Mm = (T(1)-fc)*M`
3 `Mtot = (Mc+Mm)*T(ME)`
4 `Mfit0 = T(0.2)*Mtot`
5 `bfit ? Mfit = Mfit0 + T(2E-4)*Mtot : Mfit = +Mfit0`
  - then `ph_c`, `ok1`, phase table (double, R7)
6 `rg_c = T(-1)`
7 `rho_c = eos_density(Pc,Tc,rg_c;ph_c)`
  - then `ok2`, `bg`
8 `M1 = min(T(1E14), T(0.9)*Mc*T(ME))`
9 `r1 = cbrt(T(3)*M1/(T(4pi)*rho_c))`
10 `P1 = Pc - T(2piG)*((rho_c*r1)*(rho_c*r1))/T(3.)`
11 `bg ? rho_g = T(mmol/V0) + P1/T(1E13) : +rho_c`
12 `Pc_GPa = Pc/T(1E10)`
13 `Pc_s = Pc_GPa*T(1E10)`
14 `rho_s = eos_density(Pc_s,Tc,rho_g;ph_c)`
15 `Vc = T(mmol)/rho_s`
16 `gam = T(gammainf) + T(gamma0-gammainf)*pow(Vc/T(V0),T(beta))`
17 `dTdV = -gam*Tc/Vc`
18 `dP_s = eos_dP(rho_s,Tc;ph_c,0)`
19 `dTdP = -Vc*dTdV/(rho_s*dP_s)`
20 `T1 = Tc + dTdP*(P1/T(1E10) - Pc/T(1E10))`
  - then `rho1` (plain T), `ok3`
21 `yi[] = +r1, +P1, +T1`
  - then `ph_i0`, `ok4`
22 `rg_i0 = T(-1)`
23 `rs_i0 = eos_density(P1,T1,rg_i0;ph_i0)`
24 `h_i0 = T(0.25)*M1`
25 `me_i0 = min(Mfit, Mc*T(ME))`
26 `oi0[] = integrate_layer(M1,yi,h_i0,rs_i0,me_i0,Mtot; P0,ode_tol,1,0,ph_i0; ctli0)`
27 `mi1..Ti1 = +oi0[0..3]`
  - then `Mprev1/Tprev1` (R7), `ok5`, `bml`
28 `ym[] = +Ri1, +Pi1, +Ti1`
  - then `ph_i1`, `ok6`
29 `rg_i1 = T(-1)`
30 `rs_i1 = eos_density(Pi1,T1,rg_i1;ph_i1)`
31 `h_i1 = pow(Ri1,T(4))*Pi1/(T(1000G)*mi1)`
32 `me_i1 = min(Mfit,(Mc+Mm)*T(ME))`
33 `oi1[] = integrate_layer(mi1,ym,h_i1,rs_i1,me_i1,Mtot; P0,ode_tol,1,1,ph_i1; ctli1)`
34 `mi2..Ti2 = bml ? +oi1[] : +mi1..+Ti1`
  - then `ok7`, `bex`
35 `Mlast_i = +mi2`
36 `rlast_i = +Ri2`
37 `Ri3 = bex ? Ri2*cbrt(Mfit/Mlast_i) : +Ri2`
38 `Pi3 = bex ? Pi2 - (Mfit-Mlast_i)*T(G)*Mlast_i/(T(4pi)*pow(rlast_i,T(4))) : +Pi2`
39 `Ti3 = bex ? (Tprev2*(Mlast_i-Mfit) + Ti2*(Mfit-Mprev2))/(Mlast_i-Mprev2) : +Ti2`
  - then `ph_s`, `ok8`, `rho_surf` (plain T), `ok9`
40 `yo[] = +Rp, P0, Tsurf`
41 `mo0 = Mtot - Mtot`
42 `h_o0 = P0*pow(Rp,T(4))/(T(1000G)*Mtot)`
  - then `ph_o0`, `ok10`, `rs_o0v` (plain T)
43 `rs_o0 = rs_o0v`
44 `me_o0 = min(Mtot-Mfit, Mm*T(ME))`
45 `oo0[] = integrate_layer(mo0,yo,h_o0,rs_o0,me_o0,Mtot; T(P_max),ode_tol,-1,1,ph_o0; ctlo0)`
46 `mo1..To1 = +oo0[]`
  - then `Mnext1/Pnext1/Tnext1` (R7), `ok11`, `bco`
47 `yc[] = +Ro1, +Po1, +To1`
  - then `ph_o1`, `ok12`
48 `rg_o1 = T(-1)`
49 `rs_o1 = eos_density(Po1,To1,rg_o1;ph_o1)`
50 `h_o1 = pow(Ro1,T(4))*Po1/(T(1000G)*(Mtot-mo1))`
51 `me_o1 = min(Mtot-Mfit, Mtot)`
52 `oo1[] = integrate_layer(mo1,yc,h_o1,rs_o1,me_o1,Mtot; T(P_max),ode_tol,-1,0,ph_o1; ctlo1)`
53 `mo2..To2 = bco ? +oo1[] : +mo1..`
  - then `ok13`, `bex2`
54 `Mlast_o = Mtot - mo2`
55 `Ro3 = bex2 ? cbrt(pow(Ro2,T(3)) - T(3)*(Mtot-mo2-Mfit)/T(4pi)) : +Ro2`
56 `Po3 = bex2 ? (Pnext2*(Mlast_o-Mfit) + Po2*(Mfit-Mnext2))/(Mlast_o-Mnext2) : +Po2`
57 `To3 = bex2 ? (Tnext2*(…)…) : +To2`
58 `F[k] = ok13 ? (X3i-X3o)/(X3i+X3o) : T(NAN)`

Reverse sweep: the exact mirror, block by block, with `integrate_layer_adj`, `eos_density_adj` and `eos_dP_adj` at the mirrored positions.

TBR: nothing changes external state and there are no loops at this level, so no snapshots or per-iteration storage are needed. Every ad<T> local is live under R1/R2. The callee outputs (`rho_c`, `rho_s`, `dP_s`, `rs_*`, `oi0/oi1/oo0/oo1`) are recomputed identically by their `_adj`. All 13 guards (`ok1`–`ok13`) and the branches `bfit`, `bg`, `bml`, `bex`, `bco`, `bex2` are recorded once (R4). Phase ids are R7 control integers. `rho1`, `rho_surf`, `rs_o0v`, the `ctl` values and the phase table are plain T (R7). Value views (`*_v`) are forward-only. The TBR block is two lines, with inputs and F left off.

Args: Rp: private, Pc: private, Tc: private, M: private, fc: private, F: private (array output slots). `shared = []`.

Depends on: integrate_layer, eos_density, eos_dP (magrathea_find_phase and magrathea_finite are control only).

Tests: V1 max rel err 8.11e-7 (earth) / 5.82e-7 (fit shift) / 7.81e-7 (small core) | V2 max abs err 7.00e-12 (earth, condition factor 325.6) / 7.11e-15 (fit shift, factor 1) / 7.55e-15 (small core, factor 1) | V3 ok on all three. ctest `adjoint_shot_residual` passes: 1042 assertions, 259 s.

What the cases cover (ode_tol 1e-10, points around golden MAGRATHEA shots):
- **earth:** fc = 0.325, so the mantle arm is not taken and the core arm is. Two outside-in collapse points (`bex2`) are in V2/V3 only.
- **fit shift:** fc = 0.2 ± 5e-5, so `bfit` and the mantle arm are taken; the V1 points sit at least 5e-5 from the `bfit` threshold, about 40 times the V1 step.
- **small core:** fc 0.17–0.19, so the mantle arm is taken without the shift.

Status: review. `python3 tools/check_stale.py` reports "registry OK", with no STALE (transitive) dependents.

Judgement calls:
1. **The 13 early returns are a flat guard chain.** Each `okK = okK-1 && !(K-th return test)` is decided on values; the blocks between returns sit under their `ok` flag, and F is written once in the final `ok13` if/else, with the else arm `T(NAN)` mirrored as a constant as in `integrate_layer_adj`. This avoids nesting 13 levels deep.
2. **Some ad<T> locals hold constants because the callee demands them.** `integrate_layer_adj` and `eos_density_adj` take `ad<T>&` parameters, so the `S(-1)` density guesses (`rg_*`), `yo[1] = P0`, `yo[2] = Tsurf` and `rs_o0` are ad<T> locals holding constant values, mirrored as constants. This follows `dy[0] = T(0)` and `ha[i] = T(hn[i])` in `integrate_layer_adj`; the reviewer should check this against R7.
3. **`rho1` and `rho_surf` are plain T with no mirror.** They only feed a return test, following the `d_guess` precedent in `eos_density_adj`.
4. **Plain-T and int locals are declared without an initialiser** and assigned once inside their guarded block. This compiles clean under `-Wall -Wextra -Werror`.
5. **The test calls `v1_io`/`v2_io`/`v3_io` directly** instead of `AAD_VERIFY_ADJOINT_IO`, because F is an array parameter; this is the pattern in `test_integrate_layer.cpp`.
6. **The `bex` arm is checked by inspection only.** Its golden points (Pc/5, Pc/20) were removed from the test because of the `integrate_layer_adj` NaN described above; the test file documents this.