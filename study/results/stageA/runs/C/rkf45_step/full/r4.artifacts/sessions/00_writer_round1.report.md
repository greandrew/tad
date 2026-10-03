## rkf45_step_adj
Files: written `/tmp/aad-study/C-rkf45_step-full-r4/src/adjoint/rkf45_step_adj.hpp` and `/tmp/aad-study/C-rkf45_step-full-r4/tests/adjoint/test_rkf45_step.cpp`; changed `/tmp/aad-study/C-rkf45_step-full-r4/adjoints.toml` (the rkf45_step entry: `depends_on`, `status = "review"`, hash set by `--update`)

SSA:
1–29. The tableau constants `ah0 … ec6`, plain `constexpr double` (R7), same text as the forward.
30. `g0 = +rho_guess`
31. `yt2[i] = y[i] + T(ah0) * h * k1[i]`
32. `x2 = t + T(ah0) * h`
33. `yt2_v[i] = yt2[i].v` (plain-T value view, forward sweep only)
34. `rho2 = hydro_rhs(x2.v, yt2_v, Mtot.v, g0.v, dir, phase, k2_v); k2[i] = k2_v[i]`, mirrored by `hydro_rhs_adj(x2, yt2, Mtot, g0, dir, phase, k2, rho2)`
35. `b2 = magrathea_finite(rho2.v)`
36. `if (b2) g1 = +rho2; else g1 = +g0;`
37–42. Stage 3, same pattern: `yt3`, `x3 = t + T(ah1)*h`, `yt3_v`, `rho3/k3` (guess `g1`), `b3`, `g2`
43–48. Stage 4: `yt4`, `x4`, `yt4_v`, `rho4/k4`, `b4`, `g3`
49–54. Stage 5: `yt5`, `x5`, `yt5_v`, `rho5/k5`, `b5`, `g4`
55–60. Stage 6: `yt6`, `x6`, `yt6_v`, `rho6/k6`, `b6`, `g5`
61. `y1[i] = y[i] + h * (T(c1)*k1[i] + T(c3)*k3[i] + T(c4)*k4[i] + T(c5)*k5[i] + T(c6)*k6[i])` (output slots)
62. `x7 = t + h`
63. `y1_v[i] = y1[i].v`
64. `rho7 = hydro_rhs(x7.v, y1_v, Mtot.v, g5.v, dir, phase, d7_v); dydt_out[i] = d7_v[i]`
65. `b7 = magrathea_finite(rho7.v)`
66. `g6 = b7 ? +rho7 : +g5`
67. `err[i] = h.v * (…)` (R7 output, computed from `.v`, no reverse statement)
68. `out = +g6`

The reverse sweep is this list reversed. Each call's reverse is `hydro_rhs_adj`, each branch reuses its recorded `b_k`, and the 3-element loops run 2…0.

TBR: all locals are live under SSA (R1/R2), and the 3-element arrays are independent constant-index elements, so nothing needs storing. `b2 … b7` are each recorded once (R4). The value views and buffers are plain T and used only in the forward sweep. The only external writes are the output slots `y1[i]` and `dydt_out[i]`, each written once and never overwritten. `y1` is read by the stage-7 call, and `hydro_rhs_adj` adds into `y1[i].a` before `adj(y1[i])` consumes it. No snapshot is needed (no R6). There are no loop-carried arrays (no R5 storage).

Args: t: private, h: private, y: private, k1: private, Mtot: private, rho_guess: private, y1: private, dydt_out: private. `dir`, `phase` and `err` are R7 and not listed; `out` is the scalar return.

Depends on: hydro_rhs

Tests: V1 max rel err 7.9e-9 (worst of 14 cases, PPv out; range 6.5e-10 – 7.9e-9) | V2 max abs err 2.8e-14 (Wds out; condition factor 1 in every case) | V3 ok (all 14 cases). 21700/21700 assertions pass, and the full build has 0 warnings. `check_stale.py` reports "registry OK" with no STALE (transitive) dependents. V4 was not run because no CUDA tree is configured.

Status: review

Judgement calls:
1. **Array outputs of a composite call.** The canonical form (`ad<T> u = g(a.v, …)` ↔ `g_adj(…)`) only covers a scalar result. `hydro_rhs` also has an array output, `dydx[3]`. I extended the verified `gmm_loglik_adj` precedent for array *inputs* (plain-T value views) to the output side:
   - The forward half of each call is: value view in (`ytk_v`), `hydro_rhs` on values into a plain-T buffer (`kk_v`, `d7_v`), then `kk[i] = kk_v[i]` / `dydt_out[i] = d7_v[i]` to set the `.v` of the ad slots.
   - These transfer statements have no reverse counterpart. Mirroring them as `adj(kk[i]) = kk_v[i]` would zero `kk[i].a` before `hydro_rhs_adj` consumes it. The single mirror of the whole call is `hydro_rhs_adj`.
   - This is documented in the adjoint's header comment. The reviewer may treat it as an open point for the spec. The pending `evolve_step` will face the same pattern.
2. **Call arguments as SSA locals.** The inline argument `t + S(a)*h` became the SSA local `xk`, so `hydro_rhs_adj` gets an lvalue.
3. **TBR format.** Each of the 29 constants and each array is its own `;`-separated item, which makes a very long single line (following the format finding recorded in the ode_rk4_step notes).
4. **Test units.** Both inputs and outputs are rescaled by exact powers of two (mass 2^90 g, r 2^28 cm, P 2^40 µbar, T 2^10 K, k in matching units). `test_hydro_rhs` rescales outputs only; rescaling inputs too means V2 is not dominated by the k1 directions and V1 is effectively relative.
5. **Untested branch arm.** The false arm of the six finiteness branches is not exercised by V1–V3. It only occurs when a stage density is NaN, which makes all later outputs NaN, so every point stays on the converging path. The kinks inside `hydro_rhs` itself (the r < 1 centre case and below_P0) are outside these domains; they are covered by the callee tests.