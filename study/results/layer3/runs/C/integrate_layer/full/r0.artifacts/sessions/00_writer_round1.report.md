## integrate_layer_adj

The adjoint is written, V1, V2 and V3 all pass, and the entry is registered at `status = "review"`. You should also know about two problems in the forward function. The chord at the phase crossing is ill-conditioned in double precision, and on the core melting line the untracked step-control effect is far larger than documented. Because of this, the core melting-line crossing is checked by V2/V3 only, not by V1.

Files: written `src/adjoint/integrate_layer_adj.hpp` and `tests/adjoint/test_integrate_layer.cpp`; changed the `adjoints.toml` entry (`depends_on`, `status = "review"`, hash set via `--update`). Nothing committed.

SSA: `i` is the outer (layer) iteration, `w` the halving-loop slot, `k` the Newton iteration, `j` the vector component.
1 m[0]=+m0 · 2 y[0][j]=+y0[j] · 3 h[0]=+h0 · 4 rt[0]=+rho0 · 5 gx[0]=+rho0 · 6 gM[0]=bd?+m0:Mtot−m0 · 7 gy[0][j]=+y0[j] · 8 gr[0]=+rho0 · 9 dy[0][j]=T(0)
Outer iteration i (host-only loop, uncapped; `n` recorded; exit test at the head on .v):
10 ge,ye,de,te[i] = evolve_step(values…) [bok] · 11 ma=+te · 12 ha=T(hn) · 13 ya=+ye · 14 da=+de [bnp] · 15 ra=eos_density(ya.v,…,rt[i].v,np) [bpc]
Phase changed, initial slot w0 (bdm from dmv): 16 wh=bdm?T(dmv):+ha · 17 wm=+ma · 18 wy=+ya · 19 wx=+ge · 20 wgM=+gM[i] · 21 wgy=+gy[i] · 22 wgr=+gr[i] · 23 wr=+ra · 24 wd=+da
Halving iteration w (host-only, nw[i] recorded):
- 25 wh[w+1]=bh?wh[w]/T(2):+wh[w]
- restore arm (brs): 26 fx=+wgr · 27 fy=+wgy · 28 fm=bd?+wgM:Mtot−wgM · 29 wgM'=+wgM · 30 wgy'=+wgy · 31 wgr'=+wgr
- keep arm: 32 wgM'=bd?+wm:Mtot−wm · 33 wgy'=+wy · 34 wgr'=+wr · 35 fx=+wx · 36 fy=+wy · 37 fm=+wm
- [bhl] 38 ft=+fm · 39 fr,fk=hydro_rhs · 40 fxb=bfr?+fr:+fx
- bfk arm: 41 wx',fy1,fd1=rkf45_step · 42 wd'=+fd1 · 43 wm'=accepted?ft+wh':+fm · 44 wy'=accepted?+fy1:+fy
- !bfk arm: 45 wx'=+fxb · 46 wd'=+wd · 47 wm'=+fm · 48 wy'=+fy
- 49 wr'=bso?eos_density(…) (if !bnf) : +wr

Post-halving, wf = w0 + nw [bgo, bcr]:
- 50 mb=bd?+wgM:Mtot−wgM · 51 hc=wm−mb · 52 g0 · 53 gb0=+wgr · 54 rb,kb=hydro_rhs · 55 gb1=bfb?+rb:+gb0 · 56 gb2,yc,dc=rkf45_step · 57 g1 [bbr]
- 58 s0=g0/(g0−g1) · 59 sh0=s0·hc · 60 gn0,yb0,db0=rkf45_step · 61 gs0
- Newton k < nb[i] (bounded, cap 8): 62 sl[k] · 63 s[k+1]=min(max(s−gs/sl,0),1) · 64 sh[k+1] · 65 gn,yb,db[k+1]=rkf45_step · 66 gs[k+1]
- 67 m[i+1]=mb+s[nb]·hc · 68 y'=+yb[nb] · 69 dy'=+db[nb] · 70 rt'=eos_density
- no bracket / no crossing: 71 m'=+wm · 72 y'=+wy · 73 dy'=+wd · 74 rt'=+wr
- 75 h'=+wh[wf]

No phase change: 76 m'=+ma · 77 y'=+ya · 78 dy'=+da · 79 h'=+ha · 80 rt'=+ra
New grid point [bgo]: 81 gM'=bd?+m':Mtot−m' · 82 gy'=+y' · 83 gr'=+rt' · 84 gx'=+rt'
Retry [!bok, brt]: 85 h'=T(h.v/2) · 86–93 value copies of m, y, rt, gx(=+ge), dy, gM, gy, gr
End [bfail]: 94 out[j]=T(NAN) | 95 out=(+m[n], +y[n][·]); ctl from .v, no reverse.

TBR: every loop-carried quantity is stored per iteration in `std::deque` (outer by i, halving loop flattened into slots w, Newton iterates as `ad<T>[9]` per i). All branch decisions are recorded once per iteration. Outputs of the called functions are recomputed identically by their `_adj`. No external state is updated in place, so there are no R6 snapshots. `pM/pP/pT`, `dmv`, `cP…c0`, `hn`, the error arrays and all phase/count/status integers are plain R7 values. `// TBR: none` does not apply here.

Args: m0: private, y0: private, h0: private, rho0: private, m_end: private, Mtot: private, out: private (shared = []).

Depends on: evolve_step, hydro_rhs, rkf45_step, rkf45_hnew (values only, as in the evolve_step entry), eos_density.

Tests (80 s): V1 max rel err 8.1e-11 (PPv), 1.8e-10 (core hcp), 2.4e-8 / 2.9e-8 / 2.8e-8 / 5.5e-9 / 1.6e-8 (mantle crossings) | V2 max abs err 5.3e-15 (all 7 cases, condition factor 1) | V3 ok (all 7).

Status: review. `check_stale.py`: registry OK, no STALE (transitive) entries; shot_residual is still pending and depends on this function.

**Forward-function problems (not fixed; my adjoint matches `f<dual>` to 1e-15):**
1. **Crossing chord is ill-conditioned in double.** The crossing step is at most `ME·ode_tol` long. At `ode_tol` ≤ 1e-12 the chord `g0/(g0−g1)` divides by a difference of only 10²–10⁴ ulps of g's terms, and the tangent of `f<double>` inherits that rounding. On the core melting line, `dual<double>` minus `dual<long double>` is 9.1e-6 at 1e-12 and 1.9e-4 at 1e-14 (scaled units); about 6e-7 at 1e-12 on the mantle Brg↔Rwd boundary. `f<long double>`'s tangent agrees with the finite difference to 1e-8–1e-12. The primal golden cases include `ode_tol` 1e-12.
2. **Step-control effect far above the documented ~300·ode_tol.** On the core melting line, finite difference minus `dual<long double>` is about 3e4–1.5e5·`ode_tol` relative. Combined with problem 1, the total never drops below about 1.4e-6 anywhere from 3e-12 to 1e-10.
Both contradict the forward's doc comment ("agrees with finite differences … to about 300·ode_tol").

Judgement calls:
- Mid-body `break`/`continue` rewritten as recorded bools (bok, brt, bnp, bgo outer; bhl, bso, bnf, bwk per halving iteration) with the rest of the body in the arm. The head exit records `n = i`; failure is `bfail = n>0 && !bgo[n-1]`.
- The nested uncapped do-while is flattened into global slot deques indexed by recorded w0[i] and nw[i]. The canonical forms only show a single host-only loop.
- Phi copies `+x` on arms where the forward leaves a variable alone, including dead ones (wpM/wpP/wpT) kept for mirror fidelity. pM/pP/pT are plain T because they only feed ctl.
- New SSA locals where the forward passes an expression or alias: `sh = s·hc`, `ft = +fm` (for `t0 = m`), and one recorded `bd` for every `dir > 0` select.
- Deques are grown unconditionally each iteration; elements on paths not taken are never assigned or read.
- The stored `hn[i]`/`st[i]` are passed back to `evolve_step_adj`, which rewrites them with identical values (same as evolve_step_adj precedent).
- Test design: `ode_tol` = 1e-11 for crossing cases to keep both problems below V1's resolution. The core case's random points stay in Fe hcp; its three melting-line crossings (both binding lines) are V2/V3 points only, following the test_evolve_step.cpp precedent for retries. All of this is documented in the test header.
- Not covered: the NaN failure exits, the EBADFUNC retry and the P_stop exit.

Files are in /tmp/aad-study/C-integrate_layer-full-r0:
- src/adjoint/integrate_layer_adj.hpp
- tests/adjoint/test_integrate_layer.cpp
- adjoints.toml