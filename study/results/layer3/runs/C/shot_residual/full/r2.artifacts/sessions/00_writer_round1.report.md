## shot_residual_adj
Files: written `/tmp/aad-study/C-shot_residual-full-r2/src/adjoint/shot_residual_adj.hpp` and `/tmp/aad-study/C-shot_residual-full-r2/tests/adjoint/test_shot_residual.cpp`; changed `/tmp/aad-study/C-shot_residual-full-r2/adjoints.toml` (shot_residual entry only).
SSA:
1. `Mc = fc*M`
2. `Mm = (T(1)-fc)*M`
3. `Mtot = (Mc+Mm)*T(ME)`
4. `Mfit0 = T(0.2)*Mtot`
5. `Mfit1 = bf ? Mfit0 + T(2E-4)*Mtot : +Mfit0`
6. `cm1a = T(-1)`
7. `rho_c = eos_density(Pc,Tc,cm1a,ph_c)`
8. `M1 = min(T(1E14), T(0.9)*Mc*T(ME))`
9. `r1 = cbrt(…)`
10. `P1 = Pc - …`
11. `rho_g0 = +rho_c`
12. `rho_g1 = bg ? T(mmol/V0)+P1/T(1E13) : +rho_g0`
13. `Pc_GPa = Pc/T(1E10)`
14. `Pc_P = Pc_GPa*T(1E10)`
15. `rho_s = eos_density(Pc_P,Tc,rho_g1,ph_c)`
16. `Vc`
17. `gam`
18. `dTdV`
19. `dPs = eos_dP(rho_s,Tc,ph_c,0)`
20. `dTdP`
21. `T1`
22. `rho1 = eos_density(P1,T1,rho_s,ph_c)`
23. `yi[] = +r1,+P1,+T1`
24. `cm1b = T(-1)`
25. `rs_i0 = eos_density(P1,T1,cm1b,ph_i0)`
26. `h_i0 = T(0.25)*M1`
27. `me_i0 = min(Mfit1, Mc*T(ME))`
28. `oi0 = integrate_layer(M1,yi,h_i0,rs_i0,me_i0,Mtot,P0,ode_tol,1,0,ph_i0; ci0)`
29. `mi1,Ri1,Pi1,Ti1 = +oi0[k]` (Mprev1/Tprev1 are plain `T` from `ci0`)
30. `ym[] = +Ri1,+Pi1,+Ti1` [bm]
31. `cm1c = T(-1)` [b6]
32. `rs_i1 = eos_density(Pi1,T1,cm1c,ph_i1)` [b6]
33. `h_i1` [b6]
34. `me_i1` [b6]
35. `oi1 = integrate_layer(mi1,ym,…)` [b6]
36. `mi2..Ti2 = +oi1[k]` [b6]
37. `mi2..Ti2 = +mi1..+Ti1` [bk]
38. `Mlast_i = +mi2` [b7, bx]
39. `rlast_i = +Ri2` [b7, bx]
40. `Ri3` [b7, bx]
41. `Pi3` [b7, bx]
42. `Ti3` [b7, bx]
43–45. `Ri3,Pi3,Ti3 = +Ri2,+Pi2,+Ti2` [b7, else]
46. `yo[] = +Rp, P0, Tsurf` [b9]
47. `mo0 = Mtot - Mtot` [b9]
48. `h_o0` [b9]
49. `rs_o0 = rs_o0_v` (plain `T` value) [b10]
50. `me_o0 = min(Mtot-Mfit1, Mm*T(ME))` [b10]
51. `oo0 = integrate_layer(mo0,yo,…,T(P_max),…,-1,1,…; co0)` [b10]
52. `mo1..To1 = +oo0[k]` [b10]
53. `yc[]` [bc]
54. `cm1d` [b12]
55. `rs_o1` [b12]
56. `h_o1` [b12]
57. `me_o1` [b12]
58. `oo1 = integrate_layer(mo1,yc,…)` [b12]
59. `mo2..To2 = +oo1[k]` [b12]
60. `mo2..To2 = +mo1..` [bl]
61. `Mlast_o` [b13, by]
62. `Ro3` [b13, by]
63. `Po3` [b13, by]
64. `To3` [b13, by]
65–67. `Ro3,Po3,To3 = +Ro2..` [b13, else]
68. `F[k] = (X3i - X3o)/(X3i + X3o)` [b13], else `F[k] = T(NAN)`

The reverse sweep is these blocks in reverse order, under the same recorded bools. Each `g(…)` becomes `g_adj(…)`.
TBR: every local is SSA and stays live at its reverse position. The callee outputs (`rho_c`, `rho_s`, `dPs`, `rho1`, `rs_*`, `oi*/oo*`) are recomputed identically by their `_adj`. Plain `T` (R7) values: `ci*/co*`, Mprev/Tprev/Mnext/Pnext/Tnext, `rho_surf`, `rs_o0_v`, and the core phase table. Control values recorded once: `ph_*`, and the bools `bf`, `bg`, `b1`–`b13`, `bm`/`bk`, `bc`/`bl`, `bx`, `by`. No external state is updated in place and nothing is snapshotted. There are no loops in the body.
Args: Rp: private, Pc: private, Tc: private, M: private, fc: private, F: private (array output slots). Tsurf, P0 and ode_tol are R7 plain `T` and are not accumulated.
Depends on: integrate_layer, eos_density, eos_dP (`profile = "host"`, `shared = []`).
Tests: V1 max rel err 7.74e-7 (Earth fc 0.325) / 3.76e-7 (fc 0.2) / 7.20e-7 (liquid centre) | V2 max abs err 3.28e-12 (condition factor 611) / 2.49e-14 / 3.55e-15 | V3 ok (all three cases); 1182/1182 assertions, 319 s
Status: review
Judgement calls:
1. **Callee defect, not fixed (I cannot edit it).** `integrate_layer_adj` returns NaN adjoints for m0, y0, h0 and rho0 when its integration ends at the P_stop exit, even though the forward and its tangent are finite. Reproducer: m0=1e14, y0=(13041.334867033249, 868746152513.48254, 610.03110339135446), h0=2.5e13, rho0=10.763295177385398, m_end=1.1944400000000001e27, Mtot=5.9722e27, P_stop=1e5, tol=1e-10, dir=1, layer=0, phase=0, all out seeds 1. As a result, shot_residual's inside-out extrapolation arm (`bx`, e.g. the golden point with Pc=8.687e11) gives NaN input adjoints, so it is left out of the test. The integrate_layer entry (currently verified) needs a fix at that exit and then a re-derivation; `bx` stays unverified until then. This is the main open item before approval.
2. **`by` points are in V2/V3 only.** At the outside-in extrapolation points, V1 disagrees with the forward's own tangent (fd 4e-4, tangent 20). That extrapolation interpolates with the previous grid point, which the callee returns as a non-differentiated output (`ctl`). DESIGN §4 says nothing is differentiated through such an output, so V1 does not apply there. V2 and V3 pass at those points.
3. **fc 0.2 case runs at ode_tol 1e-11.** At 1e-10, one random point had a step-count change between fc ± h (an R5 count kink). The long-double FD matched the tangent to 1e-10 at h/16 through h/2, 2h and 8h, but was off by 2.2e-6 at exactly h. The integrate_layer test uses 1e-11 for its crossing cases for the same reason.
4. **Constant arguments to callees are dead-adjoint `ad<T>` locals.** The callees take `ad<T>&`, so the constant density guess `S(-1)` (`cm1a`–`cm1d`) and the outside-in start `yo[1]=P0`, `yo[2]=Tsurf`, `rs_o0` are `ad<T>` locals assigned from plain `T` and mirrored as `adj(x) = <same T>`, following integrate_layer_adj's `ha[i] = T(hn[i])`. Argument expressions passed to callees (`Pc_P`, `h_*`, `me_*`) are named SSA locals.
5. **Early returns are flattened.** They became cumulative recorded bools that guard sequential blocks, and the forward's initial `F = NaN` fill is the failure arm of the final block, so each F slot is assigned once (R1).
6. **Not covered by any test point:** the density-guess reset `bg` (a finite central density is never below 0.01) and the failure exits (F is NaN).

`check_stale.py`: registry OK, no stale transitive dependents. The scratch probe I used in `build/sr_probe` has been deleted. Nothing was committed.