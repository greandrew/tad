## integrate_layer_adj
Files:
- written: `/tmp/aad-study/C-integrate_layer-full-r3/src/adjoint/integrate_layer_adj.hpp`
- written: `/tmp/aad-study/C-integrate_layer-full-r3/tests/adjoint/test_integrate_layer.cpp`
- changed: `/tmp/aad-study/C-integrate_layer-full-r3/adjoints.toml` (`status = "review"`, `depends_on`, `profile = "host"`; hash set by `--update`)
- leftover: `build/il_explore/explore.cpp`, a scratch file in the generated build tree, not built by CMake. Deleting it was denied; please remove it.

SSA (per-element indices [k] layer loop, [j] halving loop, [nb] Newton loop; bd = dir > 0 recorded once):
1 m[0] = +m0 · 2 y[0][i] = +y0[i] · 3 h[0] = +h0 · 4 rhot[0] = +rho0 · 5 gx[0] = +rho0 · 6 gM[0] = bd ? +m0 : Mtot − m0 · 7 gy[0][i] = +y0[i] · 8 grho[0] = +rho0 · 9 dydt[0][i] = T(0)
Layer loop k (host-only, n recorded):
10 gxe, y1, d1, tn = evolve_step(m[k], y[k], h[k], m_end, dydt[k], rs[k], gx[k], Mtot)
11 if bok: md[k][0] = +tn; he = T(hn); yd[k][0] = +y1; dyd[k][0] = +d1
12 if brt (retry): h[k+1] = h[k].v / T(2); other state[k+1] = +state[k]; gx[k+1] = +gxe
13 rd[k][0] = eos_density(yd[k][0][1], yd[k][0][2], rhot[k], npd[k][0])
14 gxd/gMd/gyd/grd[k][0] = copies of gxe/gM/gy/grho
15 hd[k][0] = bdo ? dmv : +he
Halving loop j (host-only, nd[k] recorded):
16 hd[j+1] = bh ? hd[j] / T(2) : +hd[j]
17 reset arm (gxs, ys, ms from the grid) or advance arm (grid j+1 from md/yd/rd)
18 ft0 = +ms · 19 rr, k1d = hydro_rhs · 20 gx1 = bfr ? +rr : +gxs
21 !bgd: gxd[j+1] = +gx1; dyd[j+1] = +dyd[j] — bgd: gxd[j+1], yf, dff = rkf45_step; dyd[j+1] = +dff
22 bso: md[j+1] = ft0 + hd[j+1]; yd[j+1] = +yf; rd[j+1] = eos_density — else copies
Crossing step (bx):
23 mb0 · 24 hc = md[N] − mb0 · 25 g0 · 26 gb0 = +grd[N] · 27 rb, kb = hydro_rhs · 28 gb1 · 29 gb2, ye, de = rkf45_step · 30 g1
If bbr: 31 sN[0] = g0 / (g0 − g1) · 32 sh[0] = sN[0]·hc · 33 gbN[0], yb[0], db[0] = rkf45_step · 34 gs[0]
Newton loop nb (bounded at 8, nN recorded): 35 slope · 36 sN[nb+1] = min(max(sN − gs/slope, 0), 1) · 37 sh · 38 rkf45_step · 39 gs
40 mc = mb0 + sN[nN]·hc; yc = +yb[nN]; dc = +db[nN] · 41 rc = eos_density(yc[1], yc[2], rd[N], npd[N])
Merge (bcut = bx && bbr):
42 m/y/dydt/rhot[k+1] from the cut values or from the halving-loop element N · 43 h[k+1] = +hd[N] · 44 new grid point (gM, gy, grho, gx[k+1])
45 out = bfail ? T(NAN) : (+m[n], +y[n][0], +y[n][1], +y[n][2])

TBR: every loop-carried and per-iteration ad<T> value is kept in `std::deque` (nested `deque<deque>` for the halving loop, fixed arrays for the Newton loop). n, nd[k] and nN[k] are recorded, and every branch is recorded as a bool per iteration. pM/pP/pT, dmv, hn, the err outputs, the boundary coefficients cP/cT/cTT/c0, `size`, `q` and `line1` are plain T (R7). No external state is updated, so there are no snapshots. `out` slots are written once; `ctl` has no reverse statement.

Args: m0: private, y0: private, h0: private, rho0: private, m_end: private, Mtot: private, out: private

Depends on: eos_density, evolve_step, hydro_rhs, rkf45_hnew, rkf45_step

Tests: V1 max rel err 8.26e-07 (all six cases ≤ this: 7.1e-8, 3.0e-7, 1.9e-7, 8.3e-7, 2.8e-10, 7.9e-11) | V2 max abs err 1.82e-12 (condition factor 1; the others 3.9e-16 to 1.5e-15) | V3 ok (all six cases). 3727/3727 assertions pass, ctest 55 s. `check_stale.py`: registry OK; no STALE (transitive) dependents; shot_residual is still PENDING.

Status: review

Judgement calls:
1. **Nested uncapped loop.** The halving `do` loop sits inside the host-only layer loop. Its storage is a nested deque indexed [k][j], with count nd[k] = 0 when the loop is skipped. Element 0 is the state after the evolve step, so `m = tn`, `y = y1`, `dydt = d1` and `rhot = eos(...)` are written straight into [k][0].
2. **Merged status block.** After the fixed step, the forward's `if (status == ok)` is exactly its accepted arm. So `count++; m = t0 + h; y = y1` and the phase/density update form one block on the recorded bso.
3. **One merge after the nested branches.** The new values of (m, y, dydt, rhot, count) after the phase-change / crossing / bracket branches are merged once, in statement 42, on the recorded conjunction bcut.
4. **Mid-body exits.** The retry `continue` and the three failure `break`s are mirrored by guarding the reverse tail with the recorded bools (bok, bnp, bfd, bf, bnf). bfail and nd/nN are control values set at their exit, like n.
5. **V2/V3-only points.** Some points sit where V1's premise fails for reasons in the forward, not the adjoint. They are declared as V2/V3 hand points; no tolerance was touched:
   - **`P_stop` exits.** The end mass then moves with the step control, which is not differentiated, so d/dh0 differs from FD by O(1) as designed.
   - **No-halving crossing.** This point starts 100 µbar above the boundary, which is a kink for V1.
   - **Golden whole-layer runs.** Step-sequence changes are dense over a whole layer.
   - **Core liquid→hcp crossing at 90 GPa.** This is the only path through the `line1 = true` coefficients.
6. **Finding for the forward's owner.** At flat crossings the forward's own tangent differs from converged finite differences by more than V1 resolves. At the core hcp/liquid boundary, g changes by only about 3e-7 K across hmax, against terms of about 7e3 K. The chord's tangent `(g0·dg1 − g1·dg0)/(g0 − g1)²` inherits that cancellation, and Newton does not iterate because |g| is already below 1e-13·size.
   - Measured on f<dual> against FD on double and long double: about 3e-6 relative at ode_tol 1e-10 and 5e-4 at 1e-12. The FD values stay the same across step sizes and precisions.
   - This goes beyond the documented "≈ 300·ode_tol" agreement.
   - V2 shows the adjoint reproduces this tangent exactly.
   - A steeper test geometry made V1 worse, because FD then straddled step-sequence changes. I reverted it.