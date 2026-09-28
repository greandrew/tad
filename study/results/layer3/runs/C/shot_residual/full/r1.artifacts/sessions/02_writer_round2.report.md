## shot_residual_adj
Files: I changed `/tmp/aad-study/C-shot_residual-full-r1/tests/adjoint/test_shot_residual.cpp` (new points and the coverage comment) and `/tmp/aad-study/C-shot_residual-full-r1/adjoints.toml` (`status` from "failed" to "review", then `--update shot_residual`). `/tmp/aad-study/C-shot_residual-full-r1/src/adjoint/shot_residual_adj.hpp` is unchanged: the forward is not stale (hash still `bc60c1f6…`), I re-checked that the adjoint still mirrors it, and the reviewer's only blocking finding was about test coverage.
SSA: The same 53-statement list as in the adjoint:
0. rg = −1 (constant slot)
1–3. Mc, Mm, Mtot
4. Mfit0
5. Mfit, branch bfit (Mfit0 + 2e-4·Mtot or +Mfit0)
- ph_c is found, then the R7 phase table, with case 1 = Fe liquid (V0 7.957, γ0 2.033, β 1.168, γ∞ 0).
6. rho_c = eos_density (a1)
7. M1
8. r1
9. P1
10. rho_g, branch bg
11. Pc_GPa
12. Pcs
13. rho_s = eos_density (a2)
14. Vc
15. gam
16. dTdV
17. dPs = eos_dP
18. dTdP
19. T1
- rho1 is plain T (R7).
20. yi[0..2] (a3)
21. rs_i0 (a4)
22. h_i0
23. me_i0
24. oi0 = integrate_layer
25. mi0, Ri0, Pi0, Ti0
26. ym[0..2] (bml)
27. rs_i1 (a6)
28. h_i1
29. me_i1
30. oi1 = integrate_layer
31. mi1…Ti1, merged over the a6 and bnm blocks
32–36. Mlast_i, rlast, Ri2, Pi2, Ti2 (bxi, or +x copies)
37. yo[0..2] (a9; yo[1] and yo[2] are constant slots)
38. mo0
39. h_o0
40. rs_o0 (a10, constant slot)
41. me_o0
42. oo0 = integrate_layer
43. mo1…To1
44. yc[0..2] (bco)
45. rs_o1 (a12)
46. h_o1
47. me_o1
48. oo1 = integrate_layer
49. mo2…To2, merged over the a12 and bnc blocks
50–53. Mlast_o, Ro3, Po3, To3 (bxo, or +x copies)
- Then F[0..2] (a13, or NaN).

The 13 early exits are recorded as bools a1…a13.
TBR: Every ad<T> local is live, because it is assigned once (R1/R2). The callee outputs (rho_c, rho_s, dPs, rs_*, oi*/oo*) are recomputed identically by their _adj. The branches bfit, bg, bml, bnm, bxi, bco, bnc, bxo and a1…a13 are recorded once (R4). The phase ids are control ints. rho1, rho_surf, rso_v, the ctl_* values and Mprev/Tprev/Mnext/Pnext/Tnext are plain T (R7). No external state is updated in place, so there is no snapshot.
Args: Rp: private, Pc: private, Tc: private, M: private, fc: private, F: private (output slots)
Depends on: eos_density, eos_dP, integrate_layer (all verified; their tests include Fe liquid)
Tests: V1 max rel err 1.97201e-07 (core fit, 9 pts) / 1.75666e-07 (mantle fit, 10 pts) / 2.56536e-07 (1 GPa surface, 8 pts) | V2 max abs err 4.26472e-11 (cond. factor 239.14) / 8.62315e-11 (4.95077) / 1.76215e-12 (1) | V3 ok / ok / ok. Assertions: 1175 of 1175 passed.
Status: review
Judgement calls:
- **Finding 1/2 fix: new points reach the liquid-iron centre arm (ph_c = 1).**
  - Core fit: `P5(6.4e8, 3.6e12, 8000, 1, 0.325)` is in both the V1 and V2/V3 lists. Pc = 3.6e12, Tc = 7260 is added to V2/V3 only; it sits on the melting line at 360 GPa.
  - Mantle fit: `P5(6.6e8, 3.3e12, 7600, 1, 0.15)` is in both V1 and V2/V3. It covers a liquid centre followed by the bml mantle arm.
- **Distance from the phase boundaries, in the test comment.** At the V1 points the melting line is 740 K and 751 K away in Tc, and 54 GPa and 55 GPa away in Pc. The step sizes are h_Tc ≈ 0.05 K and h_Pc ≈ 0.0024 GPa, so ph_c and ph_i0 are the same at x ± h. The P1/T1 offset from Pc/Tc is about 3.5e3 µbar, which is negligible. The V1 points passed, so no grid-count kink showed up.
- **Evidence that these points use the new arm.** The harness prints only the maximum error per case, so the V1 maxima did not change. The points are covered for three reasons:
  - The assertion count rose by exactly the 99 checks the new points add.
  - V1 fails on a NaN difference quotient, and all 1175 checks pass, so the residuals are finite.
  - By the arithmetic of `magrathea_find_phase`, both points give ph_c = 1.
- **Notes 3–5 (a–c): not changed.** The reviewer said these were not rule violations, so the adjoint body is as before.
- **Old reject text in `reviewer_notes`.** It is still there because only the main agent writes that field.
- **Registry check.** `check_stale.py` reports "registry OK" and there are no STALE (transitive) dependents. Nothing was committed.