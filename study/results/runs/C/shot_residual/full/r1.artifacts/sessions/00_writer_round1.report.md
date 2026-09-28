## shot_residual_adj
Files:
- written: `/tmp/aad-study/C-shot_residual-full-r1/src/adjoint/shot_residual_adj.hpp`
- written: `/tmp/aad-study/C-shot_residual-full-r1/tests/adjoint/test_shot_residual.cpp`
- changed: `/tmp/aad-study/C-shot_residual-full-r1/adjoints.toml` (entry `shot_residual`)

SSA: bracketed flags are recorded bools, and a statement only runs when its flag is true. Plain T/int (R7) quantities have no reverse statement.
0 `rg = T(-1)` · 1 `Mc = fc*M` · 2 `Mm = (1-fc)*M` · 3 `Mtot = (Mc+Mm)*ME` · 4 `Mfit0 = 0.2*Mtot` · 5 `Mfit = bfit ? Mfit0 + 2e-4*Mtot : +Mfit0`
6 [a1] `rho_c = eos_density(Pc,Tc,rg,ph_c)`
7–19 [a2]:
- 7 `M1 = min(1e14, 0.9*Mc*ME)` · 8 `r1` · 9 `P1`
- 10 `rho_g = bg ? … : +rho_c`
- 11 `Pc_GPa` · 12 `Pcs = Pc_GPa*1e10`
- 13 `rho_s = eos_density(Pcs,Tc,rho_g,ph_c)`
- 14 `Vc` · 15 `gam` · 16 `dTdV`
- 17 `dPs = eos_dP(rho_s,Tc,ph_c,0)`
- 18 `dTdP` · 19 `T1`

20 [a3] `yi[] = +r1,+P1,+T1`
21–25 [a4]:
- 21 `rs_i0 = eos_density(P1,T1,rg,ph_i0)` · 22 `h_i0` · 23 `me_i0 = min(Mfit, Mc*ME)`
- 24 `oi0 = integrate_layer(M1,yi,h_i0,rs_i0,me_i0,Mtot,P0,ode_tol,1,0,ph_i0; ctl_i0)`
- 25 `mi0,Ri0,Pi0,Ti0 = +oi0[]`

26 [bml] `ym[] = +Ri0,+Pi0,+Ti0`
27–30 [a6]:
- 27 `rs_i1 = eos_density(Pi0,T1,rg,ph_i1)` · 28 `h_i1` · 29 `me_i1`
- 30 `oi1 = integrate_layer(mi0,ym,…)`

31 `mi1…Ti1`: `= +oi1[]` [a6], or `= +mi0…` [bnm]
32–36 [a7, bxi]: `Mlast_i = +mi1`, `rlast = +Ri1`, `Ri2`, `Pi2`, `Ti2`; else arm `Ri2,Pi2,Ti2 = +Ri1…`
37–39 [a9]: `yo[] = +Rp, P0, Tsurf`, `mo0 = Mtot - Mtot`, `h_o0`
40–43 [a10]:
- 40 `rs_o0 = rso_v` · 41 `me_o0`
- 42 `oo0 = integrate_layer(mo0,yo,…,-1,1,…)`
- 43 `mo1…To1 = +oo0[]`

44 [bco] `yc[]`
45–48 [a12]: `rs_o1`, `h_o1`, `me_o1`, `oo1 = integrate_layer(mo1,yc,…,-1,0,…)`
49 `mo2…To2`: `= +oo1[]` [a12], or `= +mo1…` [bnc]
50–53 [a13, bxo]: `Mlast_o`, `Ro3`, `Po3`, `To3`; else arm `+Ro2…`
54 [a13] `F[j] = (Xi - Xo)/(Xi + Xo)`; else arm `F[j] = T(NAN)`

The reverse sweep is the exact mirror, with `integrate_layer_adj`, `eos_density_adj` and `eos_dP_adj` at the mirrored positions.

TBR: all locals are SSA and live. The composite outputs are recomputed identically by the callee adjoints, and the ctl arrays are plain T (R7) that the callee adjoint rewrites with identical values. The 13 alive bools, bfit, bg, bml, bnm, bxi, bco, bnc and bxo are each recorded once (R4). There are no loops and no external state updated in place, so no snapshots.

Args: Rp: private, Pc: private, Tc: private, M: private, fc: private, F: private (Tsurf, P0 and ode_tol are R7 constants and receive no accumulation).

Depends on: eos_density, eos_dP, integrate_layer

Tests: V1 max rel err 1.97e-7 / 1.76e-7 / 2.57e-7 | V2 max abs err 4.26e-11 (condition factor 239) / 8.62e-11 (4.95) / 1.76e-12 (1) | V3 ok / ok / ok. The three values are the cases "core fit" / "mantle fit" / "core fit 1 GPa surface". ctest `adjoint_shot_residual` passes (339 s), 1076/1076 assertions. `check_stale.py`: registry OK, no transitive STALE.

Status: review

Judgement calls:
1. **Early returns.** The 13 `return`s are normalised into flat recorded alive bools `a1…a13`, each followed by an `if (aK) { … }` block, rather than 13 levels of nesting. `F` is written once, in a final `a13` branch whose other arm writes NaN.
2. **Merges after conditional layer calls.** Where a layer call can be skipped, the merged values are assigned in paired blocks (`a6`/`bnm`, `a12`/`bnc`), once per path.
3. **Dead-adjoint `ad<T>` slots.** Four `ad<T>` locals hold constants only because the callee adjoints take `ad<T>&`: `rg = -1`, `yo[1] = P0`, `yo[2] = Tsurf`, and `rs_o0` (which depends only on constants). This follows the `integrate_layer_adj` `ha[i]` precedent.
4. **Control-only densities.** `rho1` and `rho_surf` only feed finiteness tests, so they are plain T (R7) with no `eos_density_adj` mirror.
5. **Argument expressions hoisted.** Expressions passed to composite calls became SSA locals: `Pcs`, `h_*`, `me_*`, and the `yi`/`ym`/`yo`/`yc` arrays as `+x` copies. `Mlast_i` and `rlast` are kept as `+x` copies, as the forward text has them.
6. **Test `ode_tol` is 1e-11, not 1e-10.** At 1e-10 one V1 component reached 1.37e-6. That is the step-control response `integrate_layer`'s derivative omits by contract, and it grows with `ode_tol`. The fix follows `test_integrate_layer`'s crossing-case precedent; no tolerance was touched.
7. **Extrapolation arms are tested in V2/V3 only.** These arms are only taken when a branch stops at its pressure limit, and that stop point is chosen by the step control. The executed-step derivative does not follow it: at one such point the tangent gave dr/dRp ≈ -302 while the forward itself moved by about -0.008. The formulas also use the non-differentiated `ctl` grid point. The initial mantle-fit `Rp` range [6.2e8, 6.5e8] put random point 7 in this regime, so the range was raised to [6.5e8, 6.8e8].
8. **Dependency limitation, reported and not fixed.** At P0 = 1 bar, `integrate_layer_adj` returns NaN input adjoints wherever the inside-out branch stops at P ≤ P0; the dual tangent there is finite. I reproduced this on `integrate_layer_adj` alone. It is the retried non-finite step that `test_integrate_layer.cpp` lists as "Not covered". So `bxi` is tested in a separate case with P0 = 1 GPa, where the branch stops before any retry. The same limitation also means `shot_residual_adj` returns NaN adjoints for low-`Pc` shots at a 1-bar surface.
9. **Not covered by tests.** The NaN failure exits (a constant output), and the `bg` reset, which cannot be reached with a finite iron `rho_c`.

The exploration code used during diagnosis has been removed. Nothing was committed.