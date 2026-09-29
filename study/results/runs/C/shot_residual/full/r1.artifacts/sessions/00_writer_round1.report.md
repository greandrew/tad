## shot_residual_adj
Files: written `/tmp/aad-study/C-shot_residual-full-r1/src/adjoint/shot_residual_adj.hpp` and `/tmp/aad-study/C-shot_residual-full-r1/tests/adjoint/test_shot_residual.cpp`; changed the `shot_residual` entry in `/tmp/aad-study/C-shot_residual-full-r1/adjoints.toml` (`depends_on`, `status = "review"`, hash set via `--update`). No library, DESIGN, `.claude` or `verify.hpp` edits.

SSA:
- **Masses:** 1 Mc = fc·M · 2 Mm = (1−fc)·M · 3 Mtot = (Mc+Mm)·ME · 4 Mfit0 = 0.2·Mtot · 5 bfit (recorded from .v) · 6 Mfit = bfit ? Mfit0 + 2e-4·Mtot : +Mfit0
- **Centre:** 7 ph_c, ok1 · 8 phase table (plain double) · 9 rg_c = T(−1) · 10 rho_c = eos_density · 11 ok2, bg · 12 M1 = min(1e14, 0.9·Mc·ME) · 13 r1 · 14 P1 · 15 rho_g (bg) · 16 Pc_GPa · 17 Ps = Pc_GPa·1e10 · 18 rho_s = eos_density · 19 Vc · 20 gam · 21 dTdV · 22 dPr = eos_dP · 23 dTdP · 24 T1 · 25 rho1 (plain), ok3
- **Inside-out core:** 26 yi[k] · 27 ph_i0, ok4 · 28 rg_i0 · 29 rs_i0 · 30 h_i0 · 31 me_i0 · 32 oi0 = integrate_layer (ctl_i0 plain)
- **Inside-out mantle:** 33 ok5, bm · 34 ym[k] · 35 ph_i1, ok6 · 36 rg_i1 · 37 rs_i1 · 38 h_i1 · 39 me_i1 · 40 oi1 = integrate_layer · 41 ok7
- **Inside-out result:** 42 merge mi/Ri/Pi/Ti (+copies; Mprev and Tprev plain) · 43 bx · 44 Mlast_i, rlast_i, Rif/Pif/Tif (P0 extrapolation) or +copies
- **Outside-in mantle:** 45 ph_s, ok8, rho_surf (plain), ok9 · 46 yo = {+Rp, P0, Tsurf} · 47 mo0 = Mtot−Mtot · 48 h_o0 · 49 ph_o0, ok10 · 50 rs_o0 · 51 me_o0 · 52 oo0 = integrate_layer
- **Outside-in core:** 53 ok11, bo · 54 yc[k] · 55 ph_o1, ok12 · 56 rg_o1 · 57 rs_o1 · 58 h_o1 · 59 me_o1 · 60 oo1 = integrate_layer · 61 ok13
- **Outside-in result and output:** 62 merge mo/Ro/Po/To (Mnext/Pnext/Tnext plain) · 63 by · 64 Mlast_o, Rof/Pof/Tof (radius-0 extrapolation) or +copies · 65 F[k] (formula if ok13, else T(NAN))

TBR: Every ad<T> local is single-assignment and still live when the reverse sweep reaches it. No external state is updated, so there are no snapshots, and there is no loop storage (the uncapped loops are inside integrate_layer_adj). Each early return is recorded once as the chain ok1…ok13, and the branches bfit, bg, bm, bx, bo and by are also recorded once, all from .v. These values are plain T with no reverse statement (R7): rho1, rho_surf, the ctl arrays, Mprev/Tprev/Mnext/Pnext/Tnext, and the value views.

Args: Rp: private, Pc: private, Tc: private, M: private, fc: private, F: private. Tsurf, P0 and ode_tol are plain T (R7) and are not on the ARGS line. shared = [].

Depends on: eos_density, eos_dP, integrate_layer

Tests: V1 max rel err 8.20e-7 (core fit) / 8.08e-7 (mantle fit) / 8.64e-7 (core fit hot) | V2 max abs err 6.29e-9 (core fit, condition factor 7.68) / 3.38e-14 / 1.24e-14 (factor 1) | V3 ok on all three. ctest passes; the run takes 269 s. `check_stale.py` gives "registry OK", with no STALE (transitive) dependents.

Status: review

Judgement calls:
1. **Early returns written as a flat chain.** Each return became a recorded `okK = ok(K−1) && check`, and each stretch of code between two checks became a block `if (okK) {…}`, mirrored in reverse. This is equivalent to 13 levels of nested `else`, but it is not the nested form eos_density_adj uses.
2. **ad<T> locals that hold constants, forced by callee signatures.** The −1 density guesses (rg_*), yo[1] = P0, yo[2] = Tsurf, and rs_o0 (eos_density called on constants only) are ad<T> locals whose adjoints go nowhere, because eos_density_adj and integrate_layer_adj take `ad<T>&`. The precedent is `DY[0][k] = T(0)` in integrate_layer_adj. rs_o0's mirror, `adj(rs_o0) = eos_density(P0, Tsurf, T(-1), ph_o0)`, runs eos_density again in the reverse sweep.
3. **rho1 and rho_surf are plain T.** They only feed finiteness checks.
4. **Copies merged in the phi statements.** The forward's `mi = out[0]` copies are folded into the merges at statements 42 and 62, which read the integrate_layer output arrays directly.
5. **Cases V1 does not cover.** The bx and by extrapolations are tested in V2/V3 only, because they depend on where the step control put the last grid points. bg and the M1 = 0.9·Mc·ME arm of the min cannot be reached with realistic inputs, and failure exits give NaN, so V1–V3 do not check them.
6. **V1 margin and V2 absolute error.** V1 errors of about 8e-7 are close to the 1e-6 bound. This matches integrate_layer's own V1 (≤ 9.0e-7), where the derivative is taken at the executed step sequence. V2's 6.3e-9 absolute error is on the core-fit spec, which includes the hand-picked bx/by points; its condition factor is 7.7 and it is within the harness bound.

I chose the test domains from a temporary instrumented probe. It is gone: its code no longer appears in the test file, and I deleted its binary under `build/scratch`.