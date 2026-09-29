## integrate_layer_adj
Files: written `/tmp/aad-study/C-integrate_layer-full-r1/src/adjoint/integrate_layer_adj.hpp` and `/tmp/aad-study/C-integrate_layer-full-r1/tests/adjoint/test_integrate_layer.cpp`; changed the `integrate_layer` entry in `/tmp/aad-study/C-integrate_layer-full-r1/adjoints.toml`.
SSA: (i = outer pass, j = do-loop pass, k = Newton iteration; the same key is in the adjoint's header comment)
1. `hmax` (R7); `fw = (dir > 0)` recorded.
2. State 0: `m[0] = +m0`; `y[0][c] = +y0[c]`; `h[0] = +h0`; `rhot[0] = gx[0] = grho[0] = +rho0`; `gM[0] = fw ? +m0 : Mtot - m0`; `gy[0][c] = +y0[c]`; `dydt[0][c] = T(0)`; `phase/count/status/pM/pP/pT[0]` (R7).
3. Exit test on `.v` records `n = i`.
4. `egx[i] = evolve_step(...)` with outputs `ey/ed/etn/ehn/est`; its mirror is `evolve_step_adj`.
5. `eok`, `retry`. The retry arm writes `h[i+1] = T(h[i].v / T(2))`, `gx[i+1] = +egx[i]`, and copies everything else; otherwise `fl[i]` is set.
6. `wm[i][0] = +etn[i]`; `ha[i] = T(ehn[i])`; `wy/wdy[i][0][c] = +ey/+ed`.
7. `wnp[i][0] = magrathea_find_phase` (R7); `npb0` sets `fl`.
8. `wrt[i][0] = eos_density(wy[i][0][1], wy[i][0][2], rhot[i], wnp[i][0])`.
9. `pc`, `dmv` (R7), `bg`; `wh[i][0] = bg ? T(dmv) : +ha`.
10. Do-loop entry copies: `wgx/wgM/wgy/wgr[i][0]`.
11. Do-loop pass j:
    - a: `bh`; `wh[j+1]` is `wh / T(2)` or `+wh`.
    - b: `br` chooses between the restore arm and the grid arm (`bm`, `by`, `bgx`, `wgM/wgy/wgr[j+1]`).
    - c: `fh` (failure exit).
    - d: `ft0 = +bm`; `fr = hydro_rhs(...)` with `fk1`; `cgx`; `g1ok`; `wgx[j+1] = rkf45_step(...)` with `fy1/fe/fd1`, or a copy; `wdy[j+1]`; `g2ok`; `acc` (`rkf45_hnew` on values); `wm[j+1] = ft0 + wh[j+1]` or `+bm`; `wy[j+1]`.
    - e: `wnp[j+1]`, `npb`, `wrt[j+1] = eos_density(...)` or `+wrt[j]`.
    - Exit test records `nd[i]`.
12. `fl[i]` for the do-loop failure.
13. `cs`: R7 coefficient table; `xmb`, `xhc`, `xg0`, `xgb0`; `xrb = hydro_rhs(...)` with `xkb`; `xgb1`; `xgb2 = rkf45_step(...)` with `xye/xee/xde`; `xg1`; `xb`.
14. Newton: `ns[0]` (chord), `nsh[0]`, `ngb[0] = rkf45_step(...)`, `ngs[0]`. The bounded loop (cap `nb_max`, count `nbn[i]`) computes `nsl[k]`, `ns[k+1] = min(max(...))`, `nsh[k+1]`, `ngb[k+1]`, `ngs[k+1]`.
15. Join: `m[i+1] = xmb + ns[nbn]*xhc`, `y/dydt[i+1]`, `rhot[i+1] = eos_density(...)`, or copies of the do-loop state at `nd[i]`.
16. `h[i+1] = +wh[i][nd]`.
17. Grid point: `gM[i+1]`, `gy[i+1]`, `grho[i+1] = gx[i+1] = +rhot[i+1]`.
18. Exit test on `fl[i]` records `n = i+1`.
19. `failed`; `out[k] = T(NAN)`, otherwise `out = +m[n], +y[n][c]`; `ctl` from `.v`.
TBR: All loop-carried and intermediate `ad<T>` values are stored per pass in `std::deque`, and per do-loop pass in nested deques (R5). Composite outputs are recomputed identically by `evolve_step_adj`, `hydro_rhs_adj` and `rkf45_step_adj`. Plain-T outputs (`ehn`, `est`, `fe`, `xee`, `neb`) are rewritten identically by the callee adjoints. Every branch is recorded per pass (R4), and `n`, `nd[i]`, `nbn[i]` are recorded counts. No external state is updated in place, so there are no R6 snapshots.
Args: m0: private, y0: private, h0: private, rho0: private, m_end: private, Mtot: private, out: private
Depends on: evolve_step, hydro_rhs, rkf45_step, rkf45_hnew, eos_density
Tests: V1 max rel err 6.39e-8 (worst of 9 cases; 5.2e-11 to 6.4e-8) | V2 max abs err 2.0e-15 (condition factor 1 in all cases) | V3 ok (all 9 cases); ctest `adjoint_integrate_layer` passes, 5406 assertions.
Status: review
Judgement calls:
1. **Nested uncapped loop.** The canonical host-only form covers a single loop. I stored the do-loop per pass in `std::deque<std::deque<…>>` indexed `[i][j]`. Its element 0 is the accepted-step state and `nd[i] = 0` when the loop doesn't run, so the crossing and join read `[i][nd[i]]` in every case.
2. **Early exits.** The forward's `continue`/`break` exits are recorded per pass (`eok`, `retry`, `npb0`, `fl`; `fh`, `npb`) with the exit test at the end of the pass. The nested `if (bracket)` is flattened into the recorded pair `cs`/`xb`.
3. **Unchanged variables.** In arms that leave a variable unchanged I wrote `+x` copies (R8), including loop-state entry copies.
4. **`s * hc`.** These argument expressions of `rkf45_step` became SSA locals `nsh`, so the composite call takes leaves.
5. **Plain-T quantities.** `dm`, `size`, `pM/pP/pT` and the boundary coefficients are R7 plain T. The coefficient table assigns all four once per arm, following the `eos_dP` precedent.
6. **Step length.** `h` after the first step is an `ad<T>` holding `T(...)` constants (`evolve_step_adj` precedent). The carried `status` is kept even though it is overwritten before any read.
7. **Header comment.** The SSA key sits above `#pragma once`, as in `evolve_step_adj`.
8. **Test tolerances.** `ode_tol` is set per case: 1e-10, 1e-11 for the mantle crossings, and 1e-4 / 5e-2 for the loose-tolerance "Newton" and "direct" cases, whose random points are a single clipped step.
9. **Core melting-line crossings are in V2/V3 points only.** At all three tolerances tried, the forward's executed-sequence derivative differs from the long-double difference quotient beyond V1's 1e-6 (1.3e-6 at 1e-10, 4.5e-6 at 1e-11, 1e-4 at 1e-12), while V2 holds at 5e-15. So the adjoint equals the tangent, and the gap is in the forward's derivative:
   - The adiabat nearly parallels the melting line, so the switch position amplifies the control response.
   - The chord's `(g0 − g1)` over a crossing step `hc ≤ ME·ode_tol` loses digits as `ode_tol` shrinks, and the error grows like `1/ode_tol`.
   
   The forward's comment ("about 300·ode_tol") does not hold at this boundary; this needs your or the forward owner's attention, especially for `shot_residual`.
10. **Arms no test point reaches:** a do-loop fixed step that is rejected or non-finite, a crossing step whose ends don't bracket the boundary, a clamped Newton fraction, and the failure exits (their NaN outputs can't be compared by V1–V3). Temporary path instrumentation confirmed the other hand points; it has been removed.

`check_stale.py` reports `registry OK`, with no `STALE (transitive)` dependents. `shot_residual` is still PENDING. Nothing committed.