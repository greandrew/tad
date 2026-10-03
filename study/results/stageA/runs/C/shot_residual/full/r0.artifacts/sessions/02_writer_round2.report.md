## shot_residual_adj
Files: `/tmp/aad-study/C-shot_residual-full-r0/src/adjoint/shot_residual_adj.hpp` (changed), `/tmp/aad-study/C-shot_residual-full-r0/adjoints.toml` (entry changed from `failed` to `review`, hash refreshed with `--update`; unchanged at `bc60c1f6…`). The test `/tmp/aad-study/C-shot_residual-full-r0/tests/adjoint/test_shot_residual.cpp` was not changed.

SSA: 1 Mc = fc*M · 2 Mm = (1−fc)*M · 3 Mtot = (Mc+Mm)*ME · 4 Mfit0 = 0.2*Mtot · 5 Mfit = bf ? Mfit0+2e-4*Mtot : +Mfit0 · [sA] 6 gc = −1 · 7 rho_c = eos_density(Pc,Tc,gc) · [sB] 8 M1 = min(1e14, 0.9*Mc*ME) · 9 r1 = cbrt(3M1/(4π rho_c)) · 10 P1 = Pc − 2πG(rho_c r1)²/3 · 11 rho_g = bg ? mmol/V0+P1/1e13 : +rho_c · 12 Pc_GPa = Pc/1e10 · 13 Pcx = Pc_GPa*1e10 · 14 rho_s = eos_density(Pcx,Tc,rho_g) · 15 Vc = mmol/rho_s · 16 gam = γ∞+(γ0−γ∞)(Vc/V0)^β · 17 dTdV = −gam*Tc/Vc · 18 dPs = eos_dP(rho_s,Tc) · 19 dTdP = −Vc*dTdV/(rho_s*dPs) · 20 T1 = Tc + dTdP*(P1/1e10 − Pc/1e10) · (21, formerly rho1, is removed: rho1 is now a plain `T` computed from `.v` values after the sB block, with no reverse statement) · [sC] 22 yi[k] = +(r1,P1,T1) · [sD] 23 gi0 = −1 · 24 rs_i0 = eos_density(P1,T1,gi0) · 25 hi0 = 0.25*M1 · 26 ei0 = min(Mfit, Mc*ME) · 27 oi0 = integrate_layer(M1,yi,hi0,rs_i0,ei0,Mtot,…) · 28 mi0,Ri0,Pi0,Ti0 = +oi0[k] · [bm] 29 ym[k] = +(Ri0,Pi0,Ti0) · [sF] 30 gi1 = −1 · 31 rs_i1 = eos_density(Pi0,T1,gi1) · 32 hi1 = Ri0⁴*Pi0/(1000G*mi0) · 33 ei1 = min(Mfit,(Mc+Mm)*ME) · 34 oi1 = integrate_layer(mi0,ym,hi1,rs_i1,ei1,Mtot,…) · [sG] 35 mi1..Ti1 = bm ? +oi1[k] : +(mi0..Ti0) · 36 Mlast_i = +mi1, rlast_i = +Ri1 (bxi) · 37 Ri2,Pi2,Ti2 = bxi ? extrapolation : +(Ri1,Pi1,Ti1) · [sI] 38 yo[k] = (+Rp, P0, Tsurf) · 39 mo0 = Mtot−Mtot · 40 ho0 = P0*Rp⁴/(1000G*Mtot) · [sJ] 41 rs_o0 = eos_density(P0,Tsurf,−1) (constant) · 42 eo0 = min(Mtot−Mfit, Mm*ME) · 43 oo0 = integrate_layer(mo0,yo,ho0,rs_o0,eo0,Mtot,…) · 44 mo1..To1 = +oo0[k] · [bc] 45 yc[k] = +(Ro1,Po1,To1) · [sL] 46 go1 = −1 · 47 rs_o1 = eos_density(Po1,To1,go1) · 48 ho1 = Ro1⁴*Po1/(1000G*(Mtot−mo1)) · 49 eo1 = min(Mtot−Mfit, Mtot) · 50 oo1 = integrate_layer(mo1,yc,ho1,rs_o1,eo1,Mtot,…) · [sM] 51 mo2..To2 = bc ? +oo1[k] : +(mo1..To1) · 52 Mlast_o = Mtot−mo2 (bxo) · 53 Ro3,Po3,To3 = bxo ? extrapolation : +(Ro2,Po2,To2) · F[0..2] = (X_i−X_o)/(X_i+X_o) under sM, otherwise NaN.

TBR: the TBR line is the same as before except that `rho1 (stmt 21) live` now reads `rho1 plain T (R7)`. Every `ad<T>` local is live under R1/R2. The guards sA..sM and the branches bf, bg, bm, bxi, bc and bxo are each recorded once (R4). The ph_* phases, the phase table, ci*/co* and Mprev/Tprev/Mnext/Pnext/Tnext are plain R7 values. There is no external state and no loop storage in this function; loops only happen inside `integrate_layer_adj`.

Args: Rp: private, Pc: private, Tc: private, M: private, fc: private, F: private (array output slots)

Depends on: eos_density, eos_dP, integrate_layer

Tests: V1 max rel err 4.60533e-07 (earth-like, 8 points) / 8.01643e-07 (fitting-mass shift, 10 points) | V2 max abs err 9.31323e-10 (condition factor 18.96) / 1.15463e-14 (condition factor 1) | V3 ok (both specs). doctest passed 3/3 test cases and 823/823 assertions; ctest `adjoint_shot_residual` Passed (188 s). These are the same numbers as before the fix, as the reviewer expected.

Status: review. `check_stale.py` reports "registry OK" (exit 0) and no `STALE (transitive)` dependents.

Changes made for the finding:
- Deleted the `aad::ad<T> rho1;` declaration and the `rho1 = eos_density(...)` assignment inside the sB block.
- Added `const T rho1 = sB ? eos_density(P1.v, T1.v, rho_s.v, ph_c) : T(NAN);` after the sB block.
- Removed `eos_density_adj(P1, T1, rho_s, ph_c, rho1);` from the reverse sweep.
- Updated the TBR line and the file-header comment.

Judgement calls:
1. The sC predicate had to change from `magrathea_finite(rho1.v)` to `magrathea_finite(rho1)`, because `rho1` is now plain `T`. This follows directly from the fix, but the reviewer's list didn't mention it.
2. I did not renumber the statements after the old stmt 21 (yi[k] is still stmt 22 … To3 stmt 53), to keep the diff to exactly what the reviewer asked for. There is now a gap at 21.
3. I set only `status = "review"`. The old REJECT text in `reviewer_notes` is still there, because that field belongs to the main agent.