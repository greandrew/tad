## shot_residual_adj
Files: written `/tmp/aad-study/C-shot_residual-full-r4/src/adjoint/shot_residual_adj.hpp` and `/tmp/aad-study/C-shot_residual-full-r4/tests/adjoint/test_shot_residual.cpp`; changed the `shot_residual` entry in `/tmp/aad-study/C-shot_residual-full-r4/adjoints.toml` (status `review`, `depends_on`, and the hash via `--update`). A temporary diagnostic test was deleted. Nothing committed.

SSA:
1. Mc = fc·M
2. Mm = (1−fc)·M
3. Mtot = (Mc+Mm)·ME
4. Mfit0 = 0.2·Mtot
5. Mfit = bfit ? Mfit0 + 2e-4·Mtot : +Mfit0
6. ng_c = −1
7. rho_c = eos_density(Pc, Tc, ng_c, ph_c)
8. M1 = min(1e14, 0.9·Mc·ME)
9. r1
10. P1
11. rho_g = brg ? mmol/V0 + P1/1e13 : +rho_c
12. Pc_GPa
13. Pcs = Pc_GPa·1e10
14. rho_s = eos_density(Pcs, Tc, rho_g)
15. Vc
16. gam
17. dTdV
18. dPr = eos_dP(rho_s, Tc)
19. dTdP
20. T1
21. yi[0..2] = +r1, +P1, +T1
22. ng_i0
23. rs_i0 = eos_density(P1, T1, ng_i0)
24. h_i0 = 0.25·M1
25. me_i0 = min(Mfit, Mc·ME)
26. oi1 = integrate_layer(M1, yi, h_i0, rs_i0, me_i0, Mtot)
27. mi1, Ri1, Pi1, Ti1 = +oi1[k]
28. ym = +Ri1, +Pi1, +Ti1
29. ng_i1
30. rs_i1
31. h_i1
32. me_i1
33. oi2 = integrate_layer(…)
34. mi2 … Ti2 = +oi2[k], or in the else arm +mi1 …
35. MlI
36. rlI
37–39. Ri3, Pi3, Ti3 (extrapolation, or +x copies in the else arm)
40. yo = +Rp, P0, Tsurf
41. mo0 = Mtot − Mtot
42. h_o0
43. rs_o0 (R7 value)
44. me_o0
45. oo1 = integrate_layer(…)
46. mo1 … To1
47. yc
48. ng_o1
49. rs_o1
50. h_o1
51. me_o1
52. oo2 = integrate_layer(…)
53. mo2 … To2 (or +x copies)
54. MlO
55–57. Ro3, Po3, To3 (or +x copies)
58. F[0..2] = residuals if ok13, else T(NAN)

TBR: every local is single-assignment and live; callee outputs are recomputed identically by the callees' `_adj`. The 13 early returns are recorded once as `const bool ok1…ok13` (R4); bfit, brg, bman, bexi, bcor and bexo are recorded bools. Phase ids, the phase table, rho1, rho_surf, value views and `ctl_*` are plain R7 values with no reverse statement. F slots are written once per path and never read, and no external state is updated in place, so nothing is snapshotted.

Args: Rp: private, Pc: private, Tc: private, M: private, fc: private, F: private (Tsurf, P0 and ode_tol are R7 constants).

Depends on: eos_density, eos_dP, integrate_layer

Tests: V1 max rel err 1.35e-7 (core) / 1.52e-7 (mantle) / 5.15e-7 (extrapolation) | V2 max abs err 1.34e-11 (core, condition factor 34.4) / 1.11e-14 (mantle, factor 1) / 5.82e-11 (extrapolation, factor 1) | V3 ok on all three cases (3/3 test cases, 1134/1134 assertions; the test takes about 370 s). `check_stale.py`: registry OK, no STALE (transitive) dependents.

Status: review

Judgement calls:
1. **Early returns flattened.** A nested if/else chain (the `eos_density_adj` precedent) failed to build: `-Werror=maybe-uninitialized` fired on every control variable declared ahead of its arm. So each stretch between two returns is a flat block `if (okK) {…}` mirrored as a block, and every control value is a `const` assigned once. F is assigned once at the end: the residual, or `T(NAN)`, which is the forward's NaN initialisation that every return leaves in place.
2. **Phase table position.** The core phase table (`switch (ph_c)`, default arm NaN) is evaluated at top level right after `ok1` rather than inside the arm, for the same compiler reason.
3. **`ctl` in SSA form.** The forward's single `ctl` array is `ctl_i1/ctl_i2` and `ctl_o1/ctl_o2`; in the else arm `ctl_i2`/`ctl_o2` is a plain-T copy of `ctl_i1`/`ctl_o1`. Mprev, Tprev, Mnext, Pnext and Tnext are read directly from these as constants.
4. **Control-only densities are plain T.** rho1 and rho_surf only decide `ok3`/`ok9`, so they are computed on values in the forward sweep with no mirror (the `d_guess` precedent).
5. **Dead-adjoint slots.** The `S(-1)` guesses (`ng_*`), `yo[1]=P0`, `yo[2]=Tsurf` and `rs_o0` are ad<T> slots with dead adjoints, because the callee signatures take `ad<T>&` there (the `integrate_layer_adj` precedent).
6. **ode_tol = 1e-11 in the test.** At 1e-12, V1 on dF/dRp was 1.0–1.5e-6 relative (just over the bound) while V2 held at 1e-14, so the adjoint matched the tangent and the gap was the forward's mantle-crossing rounding. 1e-11 is `test_integrate_layer.cpp`'s setting for mantle crossings.
7. **Callee finding (not fixed).** At the golden inside-extrapolation points (P0 = 1e5, Pc = 8.7e11 or 2.2e11), the verified `integrate_layer_adj`, called alone with any single seed, returns NaN input adjoints. This happens at its P_stop exit when the last step overshoots to P ≈ 3e4 µbar; its registry notes say that exit was checked by inspection only. The inside extrapolation is therefore tested with P0 = 1e10, where the callee's adjoint is finite, and the P0 = 1e5 path is listed as not covered in the test header.
8. **V2/V3-only points.** Extrapolation points are not used for V1, because the extrapolations use `integrate_layer`'s non-differentiated previous grid point.
9. **Untested exits.** The failure exits (F = NaN) have no test points; they were checked by inspection only.