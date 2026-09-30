## shot_residual_adj
The adjoint and its test are written and pass V1, V2 and V3. The registry entry is at `status = "review"`, and `check_stale.py` reports `registry OK` with no STALE (transitive) dependents. Nothing is committed.

Files:
- written: `/tmp/aad-study/C-shot_residual-full-r4/src/adjoint/shot_residual_adj.hpp`
- written: `/tmp/aad-study/C-shot_residual-full-r4/tests/adjoint/test_shot_residual.cpp`
- changed: `/tmp/aad-study/C-shot_residual-full-r4/adjoints.toml` (status `review`, `depends_on`, hash set with `--update`)

SSA: 1 Mc; 2 Mm; 3 Mtot; 4 Mfit0; 5 b_fit (recorded); 6 Mfit (b_fit ? Mfit0+2e-4·Mtot : +Mfit0); 7 ph_c, ok1; 8 core phase table (R7 switch); 9 gc = T(-1); 10 rho_c = eos_density, ok2; 11 M1; 12 r1; 13 P1; 14 b_rg; 15 rho_g; 16 Pc_GPa; 17 Pcr = Pc_GPa·1e10; 18 rho_s = eos_density; 19 Vc; 20 gam; 21 dTdV; 22 dPc = eos_dP; 23 dTdP; 24 T1; 25 rho1 = eos_density, ok3; 26 yi[0..2] = +r1/+P1/+T1; 27 ph_i0, ok4; 28 gi0; 29 rs_i0; 30 h_i0; 31 me_i0; 32 Oi1/Ci1 = integrate_layer; 33 mi1, Ri1, Pi1, Ti1 (+Oi1[k]), Mprev1/Tprev1 (plain T), ok5; 34 bm; 35 ym; 36 ph_i1, ok6; 37 gi1; 38 rs_i1; 39 h_i1; 40 me_i1; 41 Oi2/Ci2 = integrate_layer; 42 mi2..Ti2 (bm ? +Oi2[k] : +…1), ok7; 43 be_i; 44 Mlast_i; 45 rlast_i; 46 Ri3; 47 Pi3; 48 Ti3 (copies if !be_i); 49 ph_s, ok8; 50 rho_surf (plain T), ok9; 51 yo = {+Rp, P0, Tsurf}; 52 mo0 = Mtot − Mtot; 53 h_o0; 54 ph_o0, ok10; 55 rs_o0 (constant); 56 me_o0; 57 Oo1/Co1 = integrate_layer; 58 mo1..To1, Mnext1/Pnext1/Tnext1, ok11; 59 bc; 60 yc; 61 ph_o1, ok12; 62 go1; 63 rs_o1; 64 h_o1; 65 me_o1; 66 Oo2/Co2 = integrate_layer; 67 mo2..To2 phi, Mnext2.., ok13; 68 be_o; 69 Mlast_o; 70 Ro3; 71 Po3; 72 To3; 73 F[k] = ok13 ? formula : NaN (one assignment per path).

TBR: no external state is updated and no loops are in the body, so every `ad<T>` local stays live under R1/R2 and nothing needs a snapshot. The 13 early returns become the recorded flags ok1..ok13. The six branches b_fit, b_rg, bm, be_i, bc, be_o are recorded once each (R4). The phase ids are recorded control integers, and the ctl outputs are plain T (R7).

Args: Rp: private, Pc: private, Tc: private, M: private, fc: private, F: private (array output slots). Tsurf, P0 and ode_tol are R7 plain T and get no accumulation. shared = [].

Depends on: eos_density, eos_dP, integrate_layer.

Tests: V1 max rel err 7.89e-07 (core fit) / 7.64e-07 (mantle fit) | V2 max abs err 1.55e-11 (core fit, condition factor 142.4) / 1.29e-14 (mantle fit, factor 1) | V3 ok (both cases). 789 assertions, 188 s.

Status: review

Judgement calls:
1. **Constant `ad<T>` locals.** The callees' adjoints take `ad<T>&` in some positions where the forward passes a constant: the guess `S(-1)` and `yo = {Rp, P0, Tsurf}`. I made these constant `ad<T>` locals (`gc/gi0/gi1/go1 = T(-1)`, `yo[1] = P0`, `yo[2] = Tsurf`), each mirrored by `adj(x) = <same constant>`. This follows `DY[0][k] = T(0)` in `integrate_layer_adj`, but it technically meets R7's "no ad<T> with a dead adjoint".
2. **`rs_o0`.** Its inputs are all R7, so it is a constant `ad<T>` with no `eos_density_adj`. Its mirror `adj(rs_o0) = eos_density(P0, Tsurf, T(-1), ph_o0);` repeats the text exactly, so it recomputes the value to consume the seed. `rho_surf` only feeds a finiteness test, so it is a plain T.
3. **Early returns.** They are expressed as flat stage blocks under short-circuited recorded flags ok1..ok13 rather than 13 levels of nesting. The reverse sweep mirrors the blocks in reverse order under the same flags.
4. **Forward inline arguments.** These (`Pc_GPa*1e10`, `S(0.25)*M1`, the `min(...)` end masses, the inline `eos_dP`) became SSA locals. The forward's `mi = out[0]`-style copies became `+Oi1[k]` statements.
5. **Test design.**
   - The test uses the `_io` driver with power-of-two input units, as in `test_integrate_layer.cpp`.
   - The extrapolation points (Pc/5, Rp×0.55) and the other far points are V2/V3 only, because they end on a grid-dependent step.
   - fc = 0.2 (the b_fit arm) is a V1 point, 1e-4 ≫ 10h from both of its edges.
   - That the far points really take the be_i/be_o branches is inferred from their golden F values (F1 = −1.53, F0 = −1.81). I did not instrument it, because writing a scratch probe was not permitted.