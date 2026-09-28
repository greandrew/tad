## integrate_layer_adj

The adjoint is written and is exact against the forward's own tangent (V2 passes everywhere). But V1 fails in one test case, so I did not register it at `review`. It is not ready for the reviewer until someone decides how to handle the V1 failure; the fix is outside what I'm allowed to change.

**What fails and why.** In the hot-core case (Fe hcp → Fe liquid), ∂T_out/∂T0 misses the V1 bound at 2 of 8 points (1.37e-6 against a bound of 1.24e-6). The adjoint is not the cause, because V2 matches `f<dual>` to 6e-15 on that case. The problem is in the forward's own derivative of where the phase switch lands:
- The switch fraction comes from the chord `s = g0/(g0 − g1)` over a crossing step hc ≤ M_E·ode_tol. At ode_tol 1e-10, g1 − g0 is about 6e-8 K, while rounding in g (terms around 8000 K) is about 1e-12 K. So the derivative coefficient carries roughly 2e-5 relative error.
- The Newton exit test `|g| ≤ 1e-13·size` (about 8e-10 K) is usually already met by the chord. No Newton step with the analytic slope replaces the chord's tangent.
- Diagnostics I ran and then removed:
  - The gap stays at −1.1e-6 while the FD step varies 256-fold.
  - The gap grows as ode_tol shrinks: 4–7e-6 at 1e-11, up to 1.7e-4 at 1e-12. The step-control omission the forward documents ("about 300·ode_tol") shrinks instead (core in: 5.8e-7 → 2.7e-9).
  - PPv→Brg shows the same growth, weaker (3.9e-8 → 3.8e-7).
- So the forward's documented FD agreement does not hold at near-tangent crossings, here an adiabat of about 11 K/GPa against a 13.7 K/GPa melting line.

**Decision needed.** Either option is a change I'm not permitted to make:
- **Change the forward** so the switch derivative uses the analytic slope, e.g. always take at least one Newton step. Both adjoints would then need re-deriving.
- **Accept it as a documented limitation** and move the hot-core case to V2/V3 only, or run it at a looser ode_tol. I didn't do this myself because it would hide a real derivative error.

```
## integrate_layer_adj
Files: written /tmp/aad-study/C-integrate_layer-full-r1/src/adjoint/integrate_layer_adj.hpp,
       /tmp/aad-study/C-integrate_layer-full-r1/tests/adjoint/test_integrate_layer.cpp; adjoints.toml unchanged
SSA: (i outer iteration, j halving iteration, k Newton iteration, c component)
 0  hmax = T(ME)*ode_tol; bd = (dir>0); m[0]=+m0; y[0][c]=+y0[c]; h[0]=+h0; rh[0]=+rho0; gx[0]=+rho0;
    gM[0] = bd ? +m0 : Mtot-m0; gy[0][c]=+y0[c]; grho[0]=+rho0; dy[0][c]=T(0)   (ph, cnt, pM/pP/pT plain)
 loop i (host-only, exit test on m[i].v, y[i][1].v vs P_stop; n recorded):
 1  gxI[i][0], tn[i], y1[i][c], d1[i][c] = evolve_step(m[i], y[i], h[i], m_end, dy[i], cnt[i]>0, gx[i], Mtot; hn[i], st[i])
 2  sok[i]: mI[i][0]=+tn[i]; hA[i]=T(hn[i]); yI[i][0][c]=+y1[i][c]; dyI[i][0][c]=+d1[i][c]
 3  !sok & bh[i]: h[i+1]=T(h[i].v/T(2)); m,y,dy,gy,rh,gM,grho[i+1] = +[i]; gx[i+1]=+gxI[i][0]; continue
    !sok & !bh: failed, n=i+1, break
 4  npI[i][0] = find_phase (f0[i]: failed, break); rhI[i][0] = eos_density(yI[i][0][1], yI[i][0][2], rh[i], npI[i][0])
 5  gMI[i][0]=+gM[i]; gyI[i][0][c]=+gy[i][c]; grhoI[i][0]=+grho[i]
 6  pc[i]: dm (plain), bk[i]=dm>hmax; bk: hI[i][0]=T(dm[i]) + halving loop j (7–12); else hI[i][0]=+hA[i], nd[i]=0
 7   hh: hI[j+1] = hI[j]/T(2) | +hI[j]
 8   rs: mR = bd ? +gMI[j] : Mtot-gMI[j]; yR=+gyI[j]; gxR=+grhoI[j]; gMI/gyI/grhoI[j+1] = +[j]
     else: gMI[j+1] = bd ? +mI[j] : Mtot-mI[j]; gyI[j+1]=+yI[j]; grhoI[j+1]=+rhI[j]; mR=+mI[j]; yR=+yI[j]; gxR=+gxI[j]
 9   fh: fI[i]=true, nd=j+1, break
 10  tF=+mR; rF, k1F = hydro_rhs(tF, yR, Mtot, gxR); gx1 = fr ? +rF : +gxR
 11  b1F: gxI[j+1]=+gx1; dyI[j+1]=+dyI[j]; mI[j+1]=+mR; yI[j+1]=+yR
     else: gxI[j+1], y1F, d1F = rkf45_step(tF, hI[j+1], yR, k1F, Mtot, gx1); dyI[j+1]=+d1F;
           !fnF or rjF: mI[j+1]=+mR, yI[j+1]=+yR; accept: mI[j+1]=tF+hI[j+1], yI[j+1]=+y1F
 12  aok: npI[j+1] (fp: fI, break); rhI[j+1] = eos_density(yI[j+1][1], yI[j+1][2], rhI[j], npI[j+1]); else rhI[j+1]=+rhI[j];
     exit on !(hI[j+1].v>hmax): fI=false, nd=j+1; after the loop fI[i]: failed, n=i+1, break
 13  cr[i]: cP..c0 (R7); mb0 = bd ? +gMI[nd] : Mtot-gMI[nd]; hc = mI[nd]-mb0; g0 = g(gyI[nd]); gb0=+grhoI[nd];
     rb, kb = hydro_rhs(mb0, gyI[nd], Mtot, gb0); gb1 = fb ? +rb : +gb0; gbs[0], ye, de = rkf45_step(mb0, hc, gyI[nd], kb, Mtot, gb1); g1 = g(ye)
 14  brk[i]: sN[0] = g0/(g0-g1); sh[0]=sN[0]*hc; gbs[1], yb[0], db[0] = rkf45_step(.., sh[0], .., gbs[0]); gs[0]=g(yb[0]);
     Newton k<nb (bounded, cap 8, nb recorded): slope[k] = hc*(..db[k]..yb[k]..); sN[k+1] = min(max(sN[k]-gs[k]/slope[k], T(0)), T(1));
     sh[k+1] = sN[k+1]*hc; gbs[k+2], yb[k+1], db[k+1] = rkf45_step(..); gs[k+1] = g(yb[k+1])
     m[i+1] = mb0+sN[nb]*hc; y[i+1]=+yb[nb]; dy[i+1]=+db[nb]; rh[i+1] = eos_density(y[i+1][1], y[i+1][2], rhI[nd], npI[nd])
 15  otherwise (X): m[i+1]=+mI[nd]; y[i+1]=+yI[nd]; dy[i+1]=+dyI[nd]; rh[i+1]=+rhI[nd]
 16  h[i+1]=+hI[nd]; gM[i+1] = bd ? +m[i+1] : Mtot-m[i+1]; gy[i+1]=+y[i+1]; grho[i+1]=+rh[i+1]; gx[i+1]=+rh[i+1]
 17  failed: out[c]=T(NAN) | out = (+m[n], +y[n][0..2]); ctl from .v, no reverse statement
 Reverse sweep: exact mirror; failure breaks mirrored by gating on the recorded sok/f0/fI/fh/fp; calls → *_adj.
TBR: all loop-carried and per-iteration locals stored in std::deque (outer i, nested [i][j]); Newton locals in
     per-iteration arrays [nb_max+1]; branches recorded per iteration (sok, bh, f0, pc, bk, fI, cr, fb, brk; hh, rs, fh,
     fr, b1F, fnF, rjF, aok, fp); n, failed, nd[i], nb[i] recorded; hn/st/eF/ee/eb plain storage rewritten identically
     by the callee adjoints; no external state updated in place, no snapshot (two-line normative block in the file)
Args: m0: private, y0: private, h0: private, rho0: private, m_end: private, Mtot: private, out: private
Depends on: evolve_step, hydro_rhs, rkf45_step, eos_density (+ rkf45_hnew on values only, listed by the evolve_step precedent)
Tests: V1 max rel err 5.6e-10 (core out) | 7.4e-10 (core in) | 1.7e-7 (mantle out Ol-Wds-Rwd) | 2.7e-8 (mantle in PPv-Brg)
       | 1.1e-6 FAIL (core in hcp-liquid: 2 checks, 1.37e-6 > 1.24e-6 and 1.33e-6 > 1.24e-6, both dT_out/dT0)
       | V2 max abs err 1.3e-15 / 1.8e-12 / 1.4e-14 / 6.7e-16 / 5.8e-15 / 7.4e-16 (P_stop), all condition factor 1
       | V3 ok on all 6 cases
Status: pending (not registered at review, no --update: V1 fails; decision needed, see above)
Judgement calls:
 1. The h versions assigned constants (T(hn), T(h.v/2), T(dm), hI/2) are kept as ad<T> in one deque with the
    differentiated h[0]=+h0, following the evolve_step_adj precedent (hs[i+1] = T(hn[i])).
 2. n, failed, nd[i], nb[i], fI[i] use the canonical "initial value, then set at the exit" recorded-count pattern.
 3. The control ints (ph, cnt, st, npI, cntI) and the ctl bookkeeping (pM/pP/pT) are plain per-iteration deques (SSA), no mirror.
 4. The call argument s*hc becomes the SSA local sh[i][k], because rkf45_step_adj takes ad<T>&.
 5. The inner-loop [0] slots double as the post-step state (nd = 0 when there is no halving), so the crossing and join
    statements read [i][nd[i]] on every path.
 6. The P_stop case runs V2/V3 only: its end point is set by the non-differentiated step control, so V1 cannot agree by construction.
 7. Not targeted by any test point: failure exits (NaN), the badfunc retry, a non-bracketing crossing step, a fixed step
    rejected inside the halving loop.
```

For the reviewer: if an entry is added later, it would need `profile = "host"` and `shared = []`. The registry check reports "registry OK", and no dependents are stale (`shot_residual` is still pending). I removed the scratch files and the temporary diagnostic test cases. Nothing was committed.