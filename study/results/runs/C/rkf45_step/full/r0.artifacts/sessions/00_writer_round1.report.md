## rkf45_step_adj
Files: written `/tmp/aad-study/C-rkf45_step-full-r0/src/adjoint/rkf45_step_adj.hpp` and `/tmp/aad-study/C-rkf45_step-full-r0/tests/adjoint/test_rkf45_step.cpp`; changed `/tmp/aad-study/C-rkf45_step-full-r0/adjoints.toml` (the rkf45_step entry only)

SSA: (i = 0..2 in every per-component loop; loops have a fixed trip count of 3 over independent elements; tableau is R7 `constexpr double`)
1. `g1 = +rho_guess`
2. `yt2[i] = y[i] + T(ah0)*h*k1[i]`
3. `t2 = t + T(ah0)*h`
4. `rho2, k2[i] = hydro_rhs(t2.v, yt2_v, Mtot.v, g1.v, dir, phase, k2_v)` (composite call) ↔ `hydro_rhs_adj(t2, yt2, Mtot, g1, dir, phase, k2, rho2)`
5. `f2 = magrathea_finite(rho2.v)`; `g2 = f2 ? +rho2 : +g1`
6. `yt3[i] = y[i] + h*(T(b3_0)*k1[i] + T(b3_1)*k2[i])`
7. `t3 = t + T(ah1)*h`
8. `rho3, k3[i] = hydro_rhs(t3, yt3, Mtot, g2)`
9. `f3`; `g3`
10. `yt4[i]`
11. `t4 = t + T(ah2)*h`
12. `rho4, k4[i]` from `hydro_rhs(…, g3)`
13. `f4`; `g4`
14. `yt5[i]`
15. `t5 = t + T(ah3)*h`
16. `rho5, k5[i]` from `hydro_rhs(…, g4)`
17. `f5`; `g5`
18. `yt6[i]`
19. `t6 = t + T(ah4)*h`
20. `rho6, k6[i]` from `hydro_rhs(…, g5)`
21. `f6`; `g6`
22. `y1[i] = y[i] + h*(T(c1)*k1[i] + T(c3)*k3[i] + T(c4)*k4[i] + T(c5)*k5[i] + T(c6)*k6[i])`
23. `t7 = t + h`
24. `rho7, dydt_out[i] = hydro_rhs(t7, y1, Mtot, g6)`
25. `f7`; `g7`
26. `err[i] = h.v*(…k.v…)` (R7 output, no reverse statement)
27. `out = +g7`

The reverse sweep is statements 27…1 mirrored: the same recorded f7…f2, and `hydro_rhs_adj` at each call's position.

TBR: Every SSA local stays live because it is assigned once and never overwritten. f2…f7 are each recorded once from `rhoN.v` (R4). The value views yt*_v, k*_v, y1_v and d_v are R7 and are read only in the forward sweep. y1[i] are output slots, written once and read by statement 24. dydt_out[i] are output slots, written once and never read. err is an R7 output. No external state is written, so no snapshot is needed.

Args: t: private, h: private, y: private, k1: private, Mtot: private, rho_guess: private, y1: private, dydt_out: private. err is not listed (it receives no accumulation) and neither is out (the scalar return, which is seeded).

Depends on: hydro_rhs

Tests: V1 max rel err 3.83e-10 (toy scale), ≤ 1.5e-11 (planet scale), ≤ 1.8e-10 (end-point failure case) | V2 max abs err: passes at every point. The condition factor is 1 everywhere except the planet-scale Fe hcp inside-out all-outputs run, where it is 2.08. The absolute numbers look large (up to 4.7e12) only because ⟨ȳ,ẏ⟩ at planet scale is about 1e24 or more, since ∂y1/∂k1 is of order h ≈ 1e25. At toy scale the worst is 2.4e-4 on a P-dominated scale. | V3 ok (all 116 summary lines, io and per-output)

Test coverage:
- **Phases and scales:** phases 0 (inside-out and outside-in, the latter with a supplied guess), 5 and 10 (Ice VII hot, outside-in). Each runs at toy scale and at planet scale, through the io driver plus a per-output projection driver.
- **Failure arm:** an "end-point failure" case where y1's P < 0, so f7 is false, dydt_out is NaN and `out` = rho6. I confirmed with a temporary probe (since removed) that all 9 of its points take that arm, with y1_P/P between -0.14 and -0.22.
- **V2/V3-only points:** Ice VII at T = 300 with k1_T = 0, and Fe hcp with rho_guess = 0.5.

Status: review. `check_stale.py --update rkf45_step` recorded hash f161a4d2ca63…, and `check_stale.py` reports "registry OK" with no STALE (transitive) entries. evolve_step, integrate_layer and shot_residual remain PENDING. Nothing committed.

Judgement calls:
1. **Array outputs of a composite call.** There is no canonical form yet for a call whose outputs are an array. I wrote the forward half as: the call on plain-T value views, then `k<j>[i] = k<j>_v[i]` (and `dydt_out[i] = d_v[i]`) to set the values. The mirror is only `hydro_rhs_adj`, with no reverse statement for these value assignments. The value-view idea follows the precedent in gmm_loglik_adj; the output copy has no precedent. This is documented in the adjoint's header comment.
2. **Extra SSA locals.** The stage arguments `t + a_j h` became SSA locals t2…t7, because `hydro_rhs_adj` takes its mass coordinate as `ad<T>&`. The forward's `S g = rho_guess` and `return g` became the value copies `g1 = +rho_guess` and `out = +g7`.
3. **Untestable failure arms.** The false arms of f2…f6 can't be exercised by V1–V3: when any of them is taken, y1 is NaN. Only the f7-false arm has finite outputs, and it is tested.
4. **Test scales.** I used toy units (r ~ 2 cm, h ~ 0.1 g, following the hydro_rhs test) so that the derivatives are big enough for V1 and V2 to resolve. Planet-scale cases are separate specs with their own domains, because V1's step is sized from the domain.