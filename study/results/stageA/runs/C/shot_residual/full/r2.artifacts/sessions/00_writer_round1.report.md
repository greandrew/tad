## shot_residual_adj
The adjoint is written and passes V1, V2 and V3 at every test point. The registry entry is at `review`; nothing is committed.

Files:
- written: `/tmp/aad-study/C-shot_residual-full-r2/src/adjoint/shot_residual_adj.hpp`
- written: `/tmp/aad-study/C-shot_residual-full-r2/tests/adjoint/test_shot_residual.cpp`
- changed: `/tmp/aad-study/C-shot_residual-full-r2/adjoints.toml` (`depends_on`, `status = "review"`, hash set by `--update`)
- A temporary path-diagnostic test, its binary and a scratch file were used and then deleted; the tree was reconfigured afterwards.

SSA: `[okK]` means the statement runs only while no early exit has fired. Each `okK` is recorded once: `ok{K+1} = okK && !(exit test K)`, one for each of the forward's 13 `return`s.
1 Mc = fc*M · 2 Mm = (T(1)-fc)*M · 3 Mtot = (Mc+Mm)*T(ME) · 4 Mfit0 = T(0.2)*Mtot · 5 b_fit recorded; Mfit = Mfit0 + T(2E-4)*Mtot | +Mfit0 · 6 ph_c, ok1, phase table (R7) · 7 [ok1] g_c = T(-1) · 8 rho_c = eos_density(Pc,Tc,g_c,ph_c); ok2 · 9 [ok2] M1 = min(T(1E14), T(0.9)*Mc*T(ME)) · 10 r1 = cbrt(…) · 11 P1 = … · 12 b_g; rho_g = T(mmol/V0)+P1/T(1E13) | +rho_c · 13 Pc_GPa = Pc/T(1E10) · 14 Pcb = Pc_GPa*T(1E10) · 15 rho_s = eos_density(Pcb,Tc,rho_g,ph_c) · 16 Vc · 17 gam · 18 dTdV · 19 dPr = eos_dP(rho_s,Tc,ph_c,0) · 20 dTdP · 21 T1 · 22 rho1 (plain T); ok3 · 23 [ok3] yi[] = +r1,+P1,+T1; ph_i0; ok4 · 24 [ok4] g_i0 = T(-1) · 25 rs_i0 = eos_density(P1,T1,g_i0,ph_i0) · 26 hi0 = T(0.25)*M1 · 27 me_i0 = min(Mfit, Mc*T(ME)) · 28 oi0[4], ci0 = integrate_layer(M1,yi,hi0,rs_i0,me_i0,Mtot,…,1,0,…); ok5 · 29 [ok5] b_m; ym[k] = +oi0[k+1]; ph_i1; ok6 · 30 [ok6, b_m] g_i1 = T(-1) · 31 rs_i1 = eos_density(oi0[2],T1,g_i1,ph_i1) · 32 h_i1 · 33 me_i1 · 34 oi1, ci1 = integrate_layer(oi0[0],ym,…,1,1,…); ok7 · 35 [ok7] mi,Ri,Pi,Ti = +oi1[k] | +oi0[k] (Mprev, Tprev plain) · 36 b_x; Mlast_i = +mi · 37 rlast_i = +Ri · 38 Ri2 · 39 Pi2 · 40 Ti2 (else copies); ph_s · 41 ok8; rho_surf (plain T); ok9 · 42 [ok9] yo[] = +Rp, T(P0), T(Tsurf) · 43 mo0 = Mtot-Mtot · 44 h_o0; ph_o0; ok10 · 45 [ok10] rs_o0v (plain T); rs_o0 = T(rs_o0v) · 46 me_o0 · 47 oo0, co0 = integrate_layer(mo0,yo,…,-1,1,…); ok11 · 48 [ok11] b_c; yc[k] = +oo0[k+1]; ph_o1; ok12 · 49 [ok12, b_c] g_o1 = T(-1) · 50 rs_o1 · 51 h_o1 · 52 me_o1 · 53 oo1, co1 = integrate_layer(oo0[0],yc,…,-1,0,…); ok13 · 54 [ok13] mo,Ro,Po,To = +oo1[k] | +oo0[k] (Mnext, Pnext, Tnext plain) · 55 b_y; Mlast_o = Mtot-mo · 56 Ro2 · 57 Po2 · 58 To2 (else copies) · 59 F[0..2] = (a−b)/(a+b); else F[k] = T(NAN).
The reverse sweep mirrors this block by block, using the same recorded bools. Each composite call is replaced by its `_adj` at the mirrored position.

TBR:
- All `ad<T>` locals are SSA and stay live.
- No external state is written in place, so no snapshots (R6) are needed.
- Recorded once: b_fit, b_g, b_m, b_x, b_c, b_y and ok1…ok13 (R4); the phase ids are R7 control integers.
- Plain T (R7): the non-differentiated outputs ci0/ci1/co0/co1, plus Mprev/Tprev/Mnext/Pnext/Tnext.
- Plain T with no mirror: rho1 and rho_surf (only used by exit tests) and rs_o0v (depends only on R7 constants).
- The function has no loops of its own; the loops are inside `integrate_layer_adj`.

Args: Rp: private, Pc: private, Tc: private, M: private, fc: private, F: private (array output slots). Tsurf, P0 and ode_tol are R7 plain T. `shared = []`, `profile = "host"`.

Depends on: eos_density, eos_dP, integrate_layer

Tests: V1 max rel err 7.52e-07 / 7.61e-07 / 7.37e-07 | V2 max abs err 2.00e-11 (condition factor 1.53) / 6.44e-15 / 5.33e-15 | V3 ok (all three cases)
- Cases are core fitting point / mantle fitting point / moved fitting point; 1086 assertions pass, and the test takes 256 s.
- `cmake --build build -j` is clean, and `check_stale.py` reports `registry OK` with no STALE (transitive) dependents.
- A temporary diagnostic confirmed the paths the hand points take: Pc = 1e11 takes `b_x`, Rp = 2e8 takes `b_y`, the core case takes `b_c`, and fc = 0.15 takes `b_m` (the mantle starts in PPv).
  - fc = 0.2, 0.20005 and 0.2001 take `b_fit`, and fc = 0.1999 does not.
- All random points reach the fitting mass by the final-step clip, with the core Fe hcp throughout.

Status: review

Judgement calls:
1. **Early returns as a flat chain.** The 13 early returns are the recorded `ok1…ok13` chain with a final `if (ok13) {…} else {F = NaN}`, not nested `if`/`else`. Two exits sit inside the `b_m`/`b_c` blocks, so nesting would have duplicated the rest of the function. Stage locals are declared at function scope, assigned once in their stage, and read only behind the chain's short-circuit.
2. **Constant-valued `ad<T>` slots.** Constants in the forward that fill `ad<T>&` parameters of `eos_density_adj`/`integrate_layer_adj` became constant-valued `ad<T>` locals, mirrored as `adj(x) = T(...)`. These are g_c/g_i0/g_i1/g_o1 = T(-1), yo[1] = T(P0), yo[2] = T(Tsurf) and rs_o0 = T(rs_o0v). The precedent is `integrate_layer_adj`'s `DY[0][k] = T(0)`, but it is a literal tension with R7 ("never an ad<T> with a dead adjoint").
3. **Plain T with no mirror.** rho1, rho_surf and rs_o0v are plain T with no reverse statement (precedent: `eos_density_adj`'s d_guess).
4. **Call arguments as SSA locals.** Expression arguments of composite calls are SSA locals (Pcb, dPr, hi0, me_*, h_*). The forward's `mi = out[0]` copies before the second layer are read from `oi0`/`oo0` directly, with phi copies only after the optional layer.
5. **Phase table hoisted.** The table switch runs unconditionally before stage 1 so both sweeps can see it; for ph_c < 0 it takes the default NaN arm and nothing reads it.
6. **Test point limits.**
   - V1 sits at about 7.5e-7, close to the 1e-6 bound. It is the integrator's step-sequence noise, the same as the verified `integrate_layer` (9.0e-7).
   - `b_x`/`b_y` end where the step control put the grid, so they are V2/V3 points only.
   - The failure exits (F = NaN) are not exercised.