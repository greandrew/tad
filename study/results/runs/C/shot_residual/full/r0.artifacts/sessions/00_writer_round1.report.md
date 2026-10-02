## shot_residual_adj
Files: written `/tmp/aad-study/C-shot_residual-full-r0/src/adjoint/shot_residual_adj.hpp` and `/tmp/aad-study/C-shot_residual-full-r0/tests/adjoint/test_shot_residual.cpp`; changed `/tmp/aad-study/C-shot_residual-full-r0/adjoints.toml` (the shot_residual entry: status `review`, depends_on, hash via `--update`).
SSA: [guards are recorded `bool`s, each one of the forward's 18 early returns; statements in a guarded block run only under that guard]
1 Mc=fc·M; 2 Mm=fm·M; 3 Mw=(1−fc−fm)·M; 4 Mtot=(Mc+Mm+Mw)·ME → ok1
5 Mfit0=0.2·Mtot [ok1]
6 Mfit1: +2e-4·Mtot (b_cm1, or b_mw with b_w5) | +(skipped·ME+2e-4·Mtot) (b_cm, b_w5) | +Mfit0 [ok1]; ph_c → ok2
7 rg_c=−1; 8 rho_c=eos_density [ok2] → ok3
9 M1; 10 r1; 11 P1; 12 rho_g (b_rg arms); 13 Pc_GPa; 14 P_s; 15 rho_s=eos_density; 16 Vc; 17 gam; 18 dTdV; 19 dPs=eos_dP; 20 dTdP; 21 T1; 22 rho1=eos_density [ok3] → ok4
23 yi[j] [ok4] → ok5
24 rg_i0; 25 rs_i0; 26 h_i0; 27 me_i0; 28 oc=integrate_layer [ok5] → ok6
29 ym [bm]; 30–34 rg_i1, rs_i1, h_i1, me_i1, om [gm]; 35 s1 = +om | +oc [ok8]
36 yw [bw]; 37–41 rg_i2, rs_i2, h_i2, me_i2, ow [gw]; 42 s2 = +ow | +s1 [ok10]
43 xMl; 44 xrl; 45–47 Ri_f, Pi_f, Ti_f (bxi extrapolation | +s2) [ok10]; ph_s, rho_surf (R7) → ok12
48 mo0; 49 Ro0; 50 Po0=P0; 51 To0=Tsurf; 52 ho0 [ok12]
53 yow [bwo]; 54–57 rg_o2, rs_o2, me_o2, oow [gwo]; 58 so1; 59 ho1 (hu1 | +ho0) [ok14]
60 yom [bmo]; 61–64 rg_o1, rs_o1, me_o1, oom [gmo]; 65 so2; 66 ho2 [ok16]
67 yoc [bco]; 68–71 rg_o0, rs_o0, me_o0, ooc [gco]; 72 so3 [ok18]
73 xMo; 74–76 Ro_f, Po_f, To_f (bxo extrapolation | +so3); 77 F[0..2] [ok18] | NaN
TBR: All locals are SSA and live, and nothing is snapshotted (no external state is written). Every guard and branch flag (ok1–18, bm/gm, bw/gw, bxi, bwo/gwo, dn1, hu1, bmo/gmo, dn2, hu2, bco/gco, bxo, b_cm, b_cm1, b_w5, b_mw, b_rg, mantle_massless, water_massless) is recorded once from `.v`. The phase ids, `skipped`, the core phase table, integrate_layer's ctl arrays and the values taken from them (Mpr*, Tpr*, Mn*, Pn*, Tn*), the value views and `rho_surf` are R7. The TBR line has one item per local, with no inputs and no prose.
Args: Rp: private, Pc: private, Tc: private, M: private, fc: private, fm: private, F: private (array output slots); Tsurf, P0 and ode_tol are R7; shared = [].
Depends on: integrate_layer, eos_density, eos_dP
Tests: V1 max rel err 1.43e-7 (three-layer, 11 points) and 2.53e-7 (water world, 8 points) | V2 max abs err 7.33e-11 (three-layer, condition factor 31.7) and 4.44e-15 (water world, factor 1) | V3 ok (both). Test cases 5/5, assertions 1119/1119 passed; the ctest takes 428 s. `check_stale.py` prints "registry OK" and reports no STALE (transitive) dependents.
Status: review
Judgement calls:
1. **Early returns.** The forward's 18 returns (after which F stays NaN) became a flat chain of recorded guards `okK`, not 18 nested else-arms. Each block runs under its guard, and the reverse sweep runs the same blocks in reverse order under the same guards. The failure arm is `F[k] = T(NAN)` mirrored by `adj(F[k]) = T(NAN)`, as in eos_density_adj.
2. **Constants held in `ad<T>`.** Because the callee adjoints take `ad<T>&`, some constants are `ad<T>` locals: the `S(-1)` density guesses (`rg_*`), `Po0 = P0`, `To0 = Tsurf`, and the expression arguments `h_*`, `me_*`, `P_s`. This follows the integrate_layer_adj precedent (`dy[0] = T(0)`, `hs[i+1]`), but it is in tension with R7.
3. **Eager predicates.** Some pure value predicates (`mantle_massless`, `water_massless`, `b_cm1`, `b_w5`, part of `b_mw`) are evaluated unconditionally, where the forward evaluates them inside conditions or after a return. They have no side effects. `skipped` is computed only under its own arm's condition.
4. **R7 parameters.** Tsurf, P0 and ode_tol are plain `T` parameters (the forward doc calls them R7; integrate_layer precedent). `rho_surf` is a plain `T`, since it only feeds an exit test.
5. **Test constants (Tsurf = 100 K, ode_tol = 1e-12).** At 218 K and 1e-10, V1 failed (up to 2.4e-3, almost all in ∂F/∂M) while V2 passed. Probes traced this to forward noise that a central difference at the harness step resolves directly in the normalised residual F. One source is Ice VI/VII's 300 K density kink, which the step control does not locate: deep hydrospheres reached 471 K at 218 K. The other is the undifferentiated step control (about 4e-6 at 1e-10, ≤ 5.5e-8 at 1e-12). At 100 K every hydrosphere stays below 300 K. The derivation is recorded in the test header comment. The tolerances were not touched.
6. **Fewer random specs.** To keep the runtime near 7 minutes there are two random specs (three-layer; water world covering b_mw, inside-out water and dn1). The mantle, b_cm1 and b_cm2 (`skipped`) centres are V1 hand points. I confirmed every point's branch path with a temporary guard print, since removed.
7. **V2/V3-only points.** The simplex faces (two-layer with `fm = 1.0 - fc`, no mantle `fm = 0`) are kinks per the forward doc. The far points Pc/5 (bxi) and Rp/1.9 (bxo), on three-layer and two-layer planets, are also V2/V3 only. A separate "failure" test covers the exits at ok1, ok2 and ok11.
8. **Unreachable arms, so no test point:** the `rho_g` reset (rho_c < 0.01 for iron), and the "Mfit unchanged" arms under b_cm and b_mw (they would need both outer layers below 5e-4 M).