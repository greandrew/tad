## integrate_layer_adj
Files: written `/tmp/aad-study/C-integrate_layer-full-r0/src/adjoint/integrate_layer_adj.hpp` and `/tmp/aad-study/C-integrate_layer-full-r0/tests/adjoint/test_integrate_layer.cpp`; changed `/tmp/aad-study/C-integrate_layer-full-r0/adjoints.toml` (entry `integrate_layer`).
SSA:
1. `hmax = T(ME)*ode_tol` (plain T); `bd = (dir > 0)` recorded once.
2. Initial state: `M[0]=+m0`, `Y[0][k]=+y0[k]`, `H[0]=+h0`, `RHOT[0]=+rho0`, `GX[0]=+rho0`, `PH[0]=phase0`, `GM[0]` = `bd ? +m0 : Mtot-m0`, `GY[0][k]=+y0[k]`, `GRHO[0]=+rho0`, `PM/PP/PT[0]` from `.v`, `CNT[0]=0`, `DY[0][k]=T(0)`.
3. Main loop i (host-only form, `std::deque`, `n` recorded; exit test on `M[i].v` and `Y[i][1].v`):
   - `EG[i]=evolve_step(...)` on values, also filling `EY`, `ED`, `ET`, `EHN`, `EST`.
   - Recorded flags: `okA`, `bc`, `NPB`, `fB`.
   - `RB[i]=eos_density(...)`; recorded `chg`; plain `dmv`; recorded `bdo`.
4. Halving loop (host-only, global slots `p` from `QB[i]`, `NJ[i]` recorded):
   - Entry copies into slot `QB[i]`, then `Dh[p+1]` (plain).
   - `Drs` picks restore (`Rgx`, `Ry`, `Rm` from the grid point) or advance (`DgM/Dgy/Dgr[p+1]` from the state).
   - `Dfa` exit, then `Fr/Fk1=hydro_rhs`, `Ffin`, `Fgx1`.
   - `Fb1` arm is copies. Otherwise `Fhf=T(h)`, `Dgx[p+1]=rkf45_step(... Fy1, Fe, Ddy[p+1])`, `Fb2/Frej/Facc`, `Dm[p+1] = Rm+Fhf | +Rm`, `Dy[p+1]`.
   - On `Facc`: `Dnp[p+1]`, `Dfb` exit, `Drh[p+1]=eos_density`; otherwise copies.
5. `fC`; C-state copies (`MC`, `YC`, `RHOTC`, `DYC`, `GMC`, `GYC`, `GRHOC`; plain `NPC`, `STC`, `CNTC`, `HC`).
6. Crossing (`okD`):
   - Plain `cP/cT/cTT/c0`, then `Xmb`, `Xhc`, `Xg0`, `Xgb0`, `Xrb/Xkb=hydro_rhs`, `Xgb1`, `Xgb2/Xye/Xde=rkf45_step`, `Xg1`, recorded `br`.
   - If `br`: `Ns[0]`, `Nsh[0]`, `Ngb/Nyb/Ndb[0]`, `Ngs[0]`, then the bounded Newton loop (cap 8, `NN` recorded): `Nsl[nb]`, `Ns[nb+1]=min(max(...))`, `Nsh`, `Ngb/Nyb/Ndb`, `Ngs[nb+1]`.
7. Phi into `M/Y/DY/RHOT[i+1]`: boundary point plus `eos_density` if `br`, else C-state copies.
8. Grid update `GM/GY/GRHO/GX[i+1]`, `H[i+1]=T(HC)`; the `bc` arm copies state into i+1 with `GX=+EG`, `H=T(h/2)`.
9. `failed` from the recorded flags; `out[k]=+M[n], +Y[n][k]` or `T(NAN)`; `ctl` from `.v`.

The reverse sweep is the mirror, with `*_adj` calls at the mirrored positions.
TBR: all state is SSA in per-iteration / per-slot / per-Newton-iterate deques (R5). Branch outcomes, loop counts and the failure flag are recorded (R4/R5). Plain values (step lengths, phase ids, boundary coefficients, error estimates) are R7. No external state is updated in place, so there are no R6 snapshots.
Args: m0: private, y0: private, h0: private, rho0: private, m_end: private, Mtot: private, out: private (P_stop, ode_tol, dir, layer, phase0 are R7; ctl is a non-differentiated output)
Depends on: evolve_step, hydro_rhs, rkf45_step, rkf45_hnew, eos_density
Tests: V1 max rel err 8.98e-7 (per case: 3.58e-7, 5.08e-7, 8.98e-7, 2.98e-8, 5.44e-11, 1.99e-10, 5.48e-11) | V2 max abs err 1.12e-14 (condition factor 1 in all 7 cases) | V3 ok (all 7 cases); 4430/4430 assertions, 37 s
Status: review (hash recorded with `--update`; `check_stale.py`: registry OK, no STALE (transitive); shot_residual still PENDING)
Judgement calls:
1. **SSA structure.** State merges at control-flow joins are `+x` copies in both arms, and every step length after h0 is a constant `T(...)` (evolve_step_adj precedent). The halving loop's `pM/pP/pT` stores are dead (always overwritten by the grid update) and are omitted. The fixed step's `t0 = m` is the SSA local `Rm[p]` itself. The halving-loop slots are indexed globally across layer iterations (`QB[i] = Dm.size()`).
2. **Forward finding (for the forward's author; the adjoint is not implicated, since V2 agrees with the tangent to 1e-14).** In the core, the forward's own derivative misses FD by 1e-6 to 1e-5 at every tolerance tried: 5e-5 at 1e-12, 2e-6 at 1e-11, 3e-6 at 1e-10, 9e-6 at 3e-10, 1e-5 at 1e-9.
   - Over a crossing step hc ≤ ME·ode_tol, the boundary curve g (in K, terms ~1e4) changes by only ~1e-6 K. The Newton test `|g| > 1e-13·size` already holds at the chord, so Newton never runs.
   - The switch position's derivative therefore comes from the chord g0/(g0−g1), which carries the relative rounding of g0−g1, growing as 1/ode_tol.
   - The undifferentiated step response grows as ode_tol.
   - The forward's comment ("agrees with finite differences to about 300·ode_tol relative") does not hold here.
3. **Test coverage choices.**
   - The outside-in core crossing is a V2/V3 point only; that case's V1 domain stays single-phase liquid.
   - Layers that stop at P_stop are V2/V3 points only. Their end mass is placed by the step control, which the documented derivative does not follow, so V1 disagrees at O(1).
   - A case at ode_tol 1e-4 was added so the Newton loop iterates. Its V1 points are single clipped steps.
   - No harness tolerance was changed; ode_tol is an R7 input the test chooses.
4. **Not reached by any test.** A fixed step in the halving loop rejected by the control, or non-finite (`Frej`, `Fb1`, `Fb2` arms); and the failure exits (their outputs are NaN, so V1–V3 cannot check them). Paths confirmed by a temporary coverage probe (since removed): halving loop restore/advance, cut crossings on dir ±1 in both layers, crossing without the halving loop, no bracket, Newton iterations, badfunc retry, P_stop exit.