## rkf45_step_adj
Files: written `/tmp/aad-study/C-rkf45_step-full-r3/src/adjoint/rkf45_step_adj.hpp` and `/tmp/aad-study/C-rkf45_step-full-r3/tests/adjoint/test_rkf45_step.cpp`; changed `/tmp/aad-study/C-rkf45_step-full-r3/adjoints.toml` (the `rkf45_step` entry: `depends_on`, `status`, and the hash from `--update`)
SSA:
1–29. `ah0 … ec6`: constexpr tableau constants, written `T(·)` at every use (R7)
30. `g0 = +rho_guess`
31. `yt2[i] = y[i] + T(ah0)*h*k1[i]`
32. `t2 = t + T(ah0)*h`
33. `yt2_v[i] = yt2[i].v` (R7 value view)
34. `rho2 = hydro_rhs(t2.v, yt2_v, Mtot.v, g0.v, dir, phase, k2_v); k2[i] = k2_v[i]` (composite call ↔ `hydro_rhs_adj(t2, yt2, Mtot, g0, dir, phase, k2, rho2)`)
35. `bf2 = magrathea_finite(rho2.v)`
36. `if (bf2) g1 = +rho2; else g1 = +g0;`
37–42. Stage 3, same shape: `yt3`, `t3`, `yt3_v`, `rho3`/`k3` from `g1`, `bf3`, `g2`
43–48. Stage 4: `rho4`/`k4` from `g2` → `g3`
49–54. Stage 5: `rho5`/`k5` from `g3` → `g4`
55–60. Stage 6: `rho6`/`k6` from `g4` → `g5`
61. `y1[i] = y[i] + h*(T(c1)*k1[i] + … + T(c6)*k6[i])`
62. `t7 = t + h`
63. `y1_v[i]`
64. `rho7 = hydro_rhs(t7.v, y1_v, Mtot.v, g5.v, dir, phase, dydt_v); dydt_out[i] = dydt_v[i]`
65. `bf7`
66. `g6`
67. `err[i] = h.v*(…k.v…)` (R7 output, no reverse statement)
68. `out = +g6`
The reverse sweep is statements 68 down to 30 with `adj()` on the left, the same recorded `bf` flags, and the `i` loops run 2 … 0.
TBR: every local is SSA and never overwritten, so all are live at their reverse position. `bf2`…`bf7` are recorded once from `.v` (R4). The value views and `err` are only used in the forward sweep. `y1` and `dydt_out` are output slots, each written once. `y1` is also read by the last stage call, and that call's adjoint adds to the seed before `adj(y1[i])` consumes it. No external state is updated in place, so there are no snapshots (R6). The `i` loops handle independent elements, so nothing is stored per iteration.
Args: t: private, h: private, y: private, k1: private, Mtot: private, rho_guess: private, y1: private, dydt_out: private (`err` is not differentiated and `out` is the return output, so neither is listed)
Depends on: hydro_rhs
Tests: V1 max rel err 1.47e-8 (worst of 16 cases; the interior cases are 7.9e-10 to 1.0e-8) | V2 max abs err 1.99e36, condition factor ≤ 1.18 (this is an absolute error on outputs scaled by exact powers of two up to 2^186, so the pass bound is max(1e-12, 10·d)·scale; every point passed) | V3 ok on all 16 cases (26124 of 26124 assertions passed)
Status: review
Judgement calls:
- **Array outputs of a composite call.** The canonical form only covers a scalar result (`ad<T> u = g(a.v, …)`). `hydro_rhs` writes an array (`k2`…`k6`, `dydt_out`), so I call it with plain-`T` value arrays (as `gmm_loglik_adj` does for its array inputs) and then copy the values in with `k2[i] = k2_v[i]`. I treat those copies as the value half of the call, so they get no mirror of their own; their mirror is the single `hydro_rhs_adj(…, k2, rho2)`. A literal mirror `adj(k2[i]) = k2_v[i]` would zero the seed before `hydro_rhs_adj` could use it. The file header explains this, but the reviewer may want it settled as a canonical form.
- **The "keep the old guess" arm.** Each `if (finite) g = rho;` has no else in the forward. I wrote the else arm as `g_k = +g_{k-1}`, so the guess is assigned once on every path (R1).
- **Non-finite arms are untestable.** The false arm of `bf2`…`bf7` only happens when a stage density is NaN, which makes every later output NaN, so no driver can compare it. All test points keep the true arms. The reverse sweep still mirrors both arms.
- **Test setup follows `test_hydro_rhs`.** Outputs are rescaled by exact powers of two so the checks are relative rather than hitting the floor of 1. Cases are 7 phases × both `dir` values, plus a phase-1 below-P0 surface case in both directions. The `rho_guess` 0.5 switch is treated as a count flip, with points exactly on it in V2/V3 for Fe hcp and PPv. `eos_dTdm`'s r < 1 switch is at the planet centre, outside every domain here, so it is left to `test_hydro_rhs`.
- **Domains came from estimates.** Running a scratch binary needed approval, so I set the k1 and h domains from hand estimates of dr/dm, dP/dm and dT/dm rather than measured values. V2 passing shows every point stayed finite. I deleted the scratch file I had put in `build/`.
- **Long TBR line.** It lists all 29 constants and each value view as separate items, following `hydro_rhs_adj` (which had no format findings). It is one line, but very long.

`check_stale.py` reports `registry OK` with no STALE (transitive) dependents; `evolve_step`, `integrate_layer` and `shot_residual` are still pending. Nothing was committed.