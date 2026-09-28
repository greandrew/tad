// src/adjoint/integrate_layer_adj.hpp — adjoint of src/forward/tierC/integrate_layer.hpp::integrate_layer (derived via
// derive-adjoint).
// Host only (AAD_HOST, registry profile = "host"): the layer loop and the phase-boundary halving loop have no cap (R5
// host-only form, std::deque storage, executed counts recorded in n and nd[i]); the boundary Newton loop is bounded by
// the forward's nb_max = 8 (R5 bounded form, per-iteration arrays [nb_max + 1], count recorded in nb[i]).
// m0, y0[0..2], h0, rho0, m_end and Mtot are differentiated inputs (y0 a pure-input array, never assigned); P_stop and
// ode_tol are R7 and plain T; dir, layer, phase0 are R7 control integers; out[0..3] are pure output slots written once
// on each exit path; ctl[0..3] is the non-differentiated output (§4, R7): plain T&, set from .v, no reverse statement.
// SSA. Outer iteration i (0 … n-1) carries m, h, rh (MAGRATHEA's rhot), gx, gM, grho, y[c], gy[c], dy[c] (dydt) as
// deques indexed [i] (entry) and [i + 1] (exit), plain ph, cnt, pM, pP, pT likewise (R7). Each iteration:
//   A  evolve_step on values → tn[i], y1[i][c], d1[i][c], hn[i], st[i]; its returned guess is gxI[i][0] (gx's new
//      version). sok[i] = (st == ok): the accepted copies m = tn → mI[i][0], h = S(hn) → hA[i], y = y1 → yI[i][0][c],
//      dydt = d1 → dyI[i][0][c]. Not ok: bh[i] records the halving retry (C path: every carried value copied to [i + 1],
//      h[i + 1] = T(h.v / 2) a constant, continue); otherwise failure (failed, n = i + 1, break).
//   B  phase npI[i][0] (f0[i]: failure), rhI[i][0] = eos_density; the inner-loop state [0] is completed by the loop
//      initialisation copies gMI/gyI/grhoI[i][0] (R5, R8) and, at the join of bk, hI[i][0] (T(dm) or +hA).
//   C  pc[i] (phase changed): dm (plain), bk[i] = dm > hmax. If bk, the do-while over j (0 … nd[i]-1) carries mI, hI,
//      gxI, gMI, grhoI, rhI, yI[c], gyI[c], dyI[c] (+ plain stI, npI, cntI, pMI, pPI, pTI) as [i][j] → [i][j + 1]:
//      hh (halve), rs (restore: m, y, gx from the grid point, else new grid point) with mR, yR, gxR the joined state,
//      fh (failure), the fixed step (tF = +mR, hydro_rhs → rF, k1F; fr/gx1; b1F not finite; rkf45_step → gxI[j + 1],
//      y1F, d1F, eF; dy = d1F; fnF finite; rjF control rejects; else accept), aok (phase → npI, fp failure, eos_density
//      → rhI). fI[i] records whether the do-while ended in a failure. Without bk (or without pc) nd[i] = 0, so in every
//      case the state after the halving is [i][nd[i]].
//   D  cr[i] (status ok and phase still changed): crossing step from the last grid point, cP..c0 plain R7 constants,
//      mb0, hc, g0, gb0 (value copy of grho), hydro_rhs → rb, kb; fb/gb1; rkf45_step → gbs[i][0], ye, de, ee; g1;
//      brk[i] (bracketed): chord sN[i][0], step argument sh[i][k] = s·hc (an SSA local: rkf45_step_adj takes ad<T>&),
//      rkf45_step → gbs[i][k + 1], yb[i][k], db[i][k], eb[i][k]; gs[i][k]; Newton iteration k (at least one): slope[i][k],
//      sN[i][k + 1] (clamped with aad::min/max: library selects, no recorded bool), sh, rkf45_step, gs[i][k + 1], then the
//      stop test on gs[i][k + 1].v (nb[i] = k + 1, 1 … nb_max). Its end state writes the exit versions m[i + 1] = mb0 + s·hc,
//      y[i + 1] = +yb, dy[i + 1] = +db, rh[i + 1] = eos_density; every other path joins m, y, dy, cnt, rh as copies of
//      the [i][nd[i]] state (X copies).
//   E  h[i + 1] = +hI[i][nd[i]]; the new grid point gM, gy, grho, gx [i + 1] from the exit state.
// Composite calls (§4): evolve_step, hydro_rhs, rkf45_step, eos_density on values in the forward sweep with plain-T
// value views of their array arguments (R7, forward sweep only, no mirror; evolve_step_adj precedent), the ad<T> output
// slots assigned from the views; evolve_step_adj, hydro_rhs_adj, rkf45_step_adj, eos_density_adj on the ad<T> objects
// at the mirrored positions, passed the stored non-differentiated outputs (hn, st, eF, ee, eb), which they rewrite with
// identical values. rkf45_hnew is step-size control on values (R7), never differentiated, no mirror.
// Every per-iteration deque element is appended (value-initialised) at the start of its iteration whether or not the
// iteration assigns it, so indices stay aligned; `emplace_back()` is storage management, not a statement.
#pragma once
#include <cmath>
#include <deque>
#include <aad/aad.hpp>
#include "src/forward/tierC/eos_density.hpp"
#include "src/forward/tierC/evolve_step.hpp"
#include "src/forward/tierC/hydro_rhs.hpp"
#include "src/forward/tierC/magrathea_params.hpp"
#include "src/forward/tierC/rkf45_hnew.hpp"
#include "src/forward/tierC/rkf45_step.hpp"
#include "src/adjoint/eos_density_adj.hpp"
#include "src/adjoint/evolve_step_adj.hpp"
#include "src/adjoint/hydro_rhs_adj.hpp"
#include "src/adjoint/rkf45_step_adj.hpp"

template <class T>
AAD_HOST void integrate_layer_adj(aad::ad<T>& m0, aad::ad<T> (&y0)[3], aad::ad<T>& h0, aad::ad<T>& rho0,
                                  aad::ad<T>& m_end, aad::ad<T>& Mtot, T P_stop, T ode_tol, int dir, int layer,
                                  int phase0, aad::ad<T> (&out)[4], T (&ctl)[4]) {
    // TBR: ME, ok, failure, badfunc, nb_max, g_rel, hmax R7 constants; bd recorded (R4); m[i], h[i], rh[i], gx[i], gM[i], grho[i], y[i][c], gy[i][c], dy[i][c] stored per outer iteration (R5); ph[i], cnt[i], pM[i], pP[i], pT[i] plain per outer iteration (R7); tn[i], y1[i][c], d1[i][c], hA[i] stored per outer iteration (R5); hn[i], st[i], dm[i] plain per outer iteration (R7); sok[i], bh[i], f0[i], pc[i], bk[i], fI[i], cr[i], fb[i], brk[i] recorded per outer iteration (R4); nd[i], nb[i] recorded per outer iteration (R5); mI[i][j], hI[i][j], gxI[i][j], gMI[i][j], grhoI[i][j], rhI[i][j], yI[i][j][c], gyI[i][j][c], dyI[i][j][c] stored per halving iteration (R5); stI[i][j], npI[i][j], cntI[i][j], cntR[i][j], pMI[i][j], pPI[i][j], pTI[i][j] plain per halving iteration (R7); hh[i][j], rs[i][j], fh[i][j], fr[i][j], b1F[i][j], fnF[i][j], rjF[i][j], aok[i][j], fp[i][j] recorded per halving iteration (R4); mR[i][j], gxR[i][j], tF[i][j], rF[i][j], gx1[i][j], yR[i][j][c], k1F[i][j][c], y1F[i][j][c], d1F[i][j][c] stored per halving iteration (R5); eF[i][j][c] plain per halving iteration (R7); cP[i], cT[i], cTT[i], c0[i] R7 constants per outer iteration; mb0[i], hc[i], g0[i], gb0[i], rb[i], kb[i][c], gb1[i], ye[i][c], de[i][c], g1[i] stored per outer iteration (R5); ee[i][c] plain per outer iteration (R7); sN[i][k], sh[i][k], gs[i][k], slope[i][k], yb[i][k][c], db[i][k][c], gbs[i][k] stored per Newton iteration (R5); eb[i][k][c] plain per Newton iteration (R7); n, failed recorded (R5); y_v, dy_v, y1_v, d1_v, tn_v, yR_v, k1_v, yF_v, dF_v, yv, gyK_v, kb_v, ye_v, de_v, yb_v, db_v, q, line1, size plain, forward sweep only (R7)
    // ARGS: m0 private; y0 private; h0 private; rho0 private; m_end private; Mtot private; out private
    // ---- forward sweep ----
    constexpr double ME = 5.9722E27;   // Earth mass, g
    constexpr int ok = 0;              // GSL_SUCCESS
    constexpr int failure = 1;         // GSL_FAILURE
    constexpr int badfunc = 2;         // GSL_EBADFUNC
    constexpr int nb_max = 8;          // cap on the Newton iterations of the boundary solve
    constexpr double g_rel = 1e-13;    // boundary solve: |g| below this fraction of its terms' size
    const T hmax = T(ME) * ode_tol;
    const bool bd = (dir > 0);
    // outer iteration: carried state [i] → [i + 1]
    std::deque<aad::ad<T>> m(1);
    std::deque<aad::ad<T>> h(1);
    std::deque<aad::ad<T>> rh(1);
    std::deque<aad::ad<T>> gx(1);
    std::deque<aad::ad<T>> gM(1);
    std::deque<aad::ad<T>> grho(1);
    std::deque<aad::ad<T>[3]> y(1);
    std::deque<aad::ad<T>[3]> gy(1);
    std::deque<aad::ad<T>[3]> dy(1);
    std::deque<int> ph(1);
    std::deque<int> cnt(1);
    std::deque<T> pM(1);
    std::deque<T> pP(1);
    std::deque<T> pT(1);
    // outer iteration: per-iteration locals [i]
    std::deque<aad::ad<T>> tn;
    std::deque<aad::ad<T>[3]> y1;
    std::deque<aad::ad<T>[3]> d1;
    std::deque<T> hn;
    std::deque<int> st;
    std::deque<bool> sok;
    std::deque<bool> bh;
    std::deque<bool> f0;
    std::deque<aad::ad<T>> hA;
    std::deque<bool> pc;
    std::deque<T> dm;
    std::deque<bool> bk;
    std::deque<bool> fI;
    std::deque<int> nd;
    std::deque<bool> cr;
    std::deque<double> cP;
    std::deque<double> cT;
    std::deque<double> cTT;
    std::deque<double> c0;
    std::deque<aad::ad<T>> mb0;
    std::deque<aad::ad<T>> hc;
    std::deque<aad::ad<T>> g0;
    std::deque<aad::ad<T>> gb0;
    std::deque<aad::ad<T>> rb;
    std::deque<aad::ad<T>[3]> kb;
    std::deque<bool> fb;
    std::deque<aad::ad<T>> gb1;
    std::deque<aad::ad<T>[3]> ye;
    std::deque<T[3]> ee;
    std::deque<aad::ad<T>[3]> de;
    std::deque<aad::ad<T>> g1;
    std::deque<bool> brk;
    std::deque<aad::ad<T>[nb_max + 2]> gbs;
    std::deque<aad::ad<T>[nb_max + 1]> sN;
    std::deque<aad::ad<T>[nb_max + 1]> sh;
    std::deque<aad::ad<T>[nb_max + 1][3]> yb;
    std::deque<T[nb_max + 1][3]> eb;
    std::deque<aad::ad<T>[nb_max + 1][3]> db;
    std::deque<aad::ad<T>[nb_max + 1]> gs;
    std::deque<aad::ad<T>[nb_max]> slope;
    std::deque<int> nb;
    // phase-boundary halving loop of outer iteration i: carried state [i][j] → [i][j + 1]
    std::deque<std::deque<aad::ad<T>>> mI;
    std::deque<std::deque<aad::ad<T>>> hI;
    std::deque<std::deque<aad::ad<T>>> gxI;
    std::deque<std::deque<aad::ad<T>>> gMI;
    std::deque<std::deque<aad::ad<T>>> grhoI;
    std::deque<std::deque<aad::ad<T>>> rhI;
    std::deque<std::deque<aad::ad<T>[3]>> yI;
    std::deque<std::deque<aad::ad<T>[3]>> gyI;
    std::deque<std::deque<aad::ad<T>[3]>> dyI;
    std::deque<std::deque<int>> stI;
    std::deque<std::deque<int>> npI;
    std::deque<std::deque<int>> cntI;
    std::deque<std::deque<T>> pMI;
    std::deque<std::deque<T>> pPI;
    std::deque<std::deque<T>> pTI;
    // phase-boundary halving loop: per-iteration locals [i][j]
    std::deque<std::deque<bool>> hh;
    std::deque<std::deque<bool>> rs;
    std::deque<std::deque<int>> cntR;
    std::deque<std::deque<aad::ad<T>>> gxR;
    std::deque<std::deque<aad::ad<T>[3]>> yR;
    std::deque<std::deque<aad::ad<T>>> mR;
    std::deque<std::deque<bool>> fh;
    std::deque<std::deque<aad::ad<T>>> tF;
    std::deque<std::deque<aad::ad<T>>> rF;
    std::deque<std::deque<aad::ad<T>[3]>> k1F;
    std::deque<std::deque<bool>> fr;
    std::deque<std::deque<aad::ad<T>>> gx1;
    std::deque<std::deque<bool>> b1F;
    std::deque<std::deque<aad::ad<T>[3]>> y1F;
    std::deque<std::deque<T[3]>> eF;
    std::deque<std::deque<aad::ad<T>[3]>> d1F;
    std::deque<std::deque<bool>> fnF;
    std::deque<std::deque<bool>> rjF;
    std::deque<std::deque<bool>> aok;
    std::deque<std::deque<bool>> fp;
    int n = 0;
    bool failed = false;
    m[0] = +m0;
    for (int c = 0; c < 3; ++c) { y[0][c] = +y0[c]; }
    h[0] = +h0;
    rh[0] = +rho0;
    gx[0] = +rho0;
    ph[0] = phase0;
    if (bd) { gM[0] = +m0; } else { gM[0] = Mtot - m0; }
    for (int c = 0; c < 3; ++c) { gy[0][c] = +y0[c]; }
    grho[0] = +rho0;
    pM[0] = gM[0].v;
    pP[0] = y0[1].v;
    pT[0] = y0[2].v;
    cnt[0] = 0;
    for (int c = 0; c < 3; ++c) { dy[0][c] = T(0); }
    for (int i = 0; ; ++i) {
        if (!(m[i].v < m_end.v && (bd ? (y[i][1].v > P_stop) : (y[i][1].v < P_stop)))) { n = i; break; }
        m.emplace_back();  h.emplace_back();  rh.emplace_back();  gx.emplace_back();  gM.emplace_back();
        grho.emplace_back();  y.emplace_back();  gy.emplace_back();  dy.emplace_back();  ph.emplace_back();
        cnt.emplace_back();  pM.emplace_back();  pP.emplace_back();  pT.emplace_back();
        tn.emplace_back();  y1.emplace_back();  d1.emplace_back();  hn.emplace_back();  st.emplace_back();
        sok.emplace_back();  bh.emplace_back();  f0.emplace_back();  hA.emplace_back();  pc.emplace_back();
        dm.emplace_back();  bk.emplace_back();  fI.emplace_back();  nd.emplace_back();  cr.emplace_back();
        cP.emplace_back();  cT.emplace_back();  cTT.emplace_back();  c0.emplace_back();  mb0.emplace_back();
        hc.emplace_back();  g0.emplace_back();  gb0.emplace_back();  rb.emplace_back();  kb.emplace_back();
        fb.emplace_back();  gb1.emplace_back();  ye.emplace_back();  ee.emplace_back();  de.emplace_back();
        g1.emplace_back();  brk.emplace_back();  gbs.emplace_back();  sN.emplace_back();  sh.emplace_back();
        yb.emplace_back();  eb.emplace_back();  db.emplace_back();  gs.emplace_back();  slope.emplace_back();
        nb.emplace_back();
        mI.emplace_back();  hI.emplace_back();  gxI.emplace_back();  gMI.emplace_back();  grhoI.emplace_back();
        rhI.emplace_back();  yI.emplace_back();  gyI.emplace_back();  dyI.emplace_back();  stI.emplace_back();
        npI.emplace_back();  cntI.emplace_back();  pMI.emplace_back();  pPI.emplace_back();  pTI.emplace_back();
        mI[i].emplace_back();  hI[i].emplace_back();  gxI[i].emplace_back();  gMI[i].emplace_back();
        grhoI[i].emplace_back();  rhI[i].emplace_back();  yI[i].emplace_back();  gyI[i].emplace_back();
        dyI[i].emplace_back();  stI[i].emplace_back();  npI[i].emplace_back();  cntI[i].emplace_back();
        pMI[i].emplace_back();  pPI[i].emplace_back();  pTI[i].emplace_back();
        hh.emplace_back();  rs.emplace_back();  cntR.emplace_back();  gxR.emplace_back();  yR.emplace_back();
        mR.emplace_back();  fh.emplace_back();  tF.emplace_back();  rF.emplace_back();  k1F.emplace_back();
        fr.emplace_back();  gx1.emplace_back();  b1F.emplace_back();  y1F.emplace_back();  eF.emplace_back();
        d1F.emplace_back();  fnF.emplace_back();  rjF.emplace_back();  aok.emplace_back();  fp.emplace_back();
        // A: one adaptive step
        T y_v[3];
        T dy_v[3];
        T y1_v[3];
        T d1_v[3];
        T tn_v;
        for (int c = 0; c < 3; ++c) {
            y_v[c] = y[i][c].v;
            dy_v[c] = dy[i][c].v;
        }
        gxI[i][0] = evolve_step(m[i].v, y_v, h[i].v, m_end.v, dy_v, (cnt[i] > 0) ? 1 : 0, gx[i].v, Mtot.v, ode_tol, dir,
                                ph[i], y1_v, d1_v, tn_v, hn[i], st[i]);
        tn[i] = tn_v;
        for (int c = 0; c < 3; ++c) {
            y1[i][c] = y1_v[c];
            d1[i][c] = d1_v[c];
        }
        sok[i] = (st[i] == ok);
        if (sok[i]) {
            mI[i][0] = +tn[i];
            hA[i] = T(hn[i]);
            for (int c = 0; c < 3; ++c) {
                yI[i][0][c] = +y1[i][c];
                dyI[i][0][c] = +d1[i][c];
            }
            cntI[i][0] = 1;
        }
        if (!sok[i]) {
            bh[i] = (st[i] == badfunc && h[i].v / T(ME) > T(1E-13));
            if (bh[i]) {
                h[i + 1] = T(h[i].v / T(2));
                cnt[i + 1] = 0;
                m[i + 1] = +m[i];
                for (int c = 0; c < 3; ++c) {
                    y[i + 1][c] = +y[i][c];
                    dy[i + 1][c] = +dy[i][c];
                    gy[i + 1][c] = +gy[i][c];
                }
                rh[i + 1] = +rh[i];
                gx[i + 1] = +gxI[i][0];
                gM[i + 1] = +gM[i];
                grho[i + 1] = +grho[i];
                ph[i + 1] = ph[i];
                pM[i + 1] = pM[i];
                pP[i + 1] = pP[i];
                pT[i + 1] = pT[i];
                continue;
            }
            failed = true;
            n = i + 1;
            break;
        }
        // B: phase and density at the new point, inner-loop state [0]
        npI[i][0] = magrathea_find_phase(layer, yI[i][0][1].v, yI[i][0][2].v);
        f0[i] = (npI[i][0] < 0);
        if (f0[i]) {
            failed = true;
            n = i + 1;
            break;
        }
        rhI[i][0] = eos_density(yI[i][0][1].v, yI[i][0][2].v, rh[i].v, npI[i][0]);
        stI[i][0] = st[i];
        gMI[i][0] = +gM[i];
        for (int c = 0; c < 3; ++c) { gyI[i][0][c] = +gy[i][c]; }
        grhoI[i][0] = +grho[i];
        pMI[i][0] = pM[i];
        pPI[i][0] = pP[i];
        pTI[i][0] = pT[i];
        pc[i] = (npI[i][0] != ph[i]);
        if (pc[i]) {
            // C: phase boundary crossed: back up and halve the step until it is at most hmax
            dm[i] = bd ? (mI[i][0].v - gMI[i][0].v) : (gMI[i][0].v - Mtot.v + mI[i][0].v);
            bk[i] = (dm[i] > hmax);
            if (bk[i]) {
                hI[i][0] = T(dm[i]);
                for (int j = 0; ; ++j) {
                    mI[i].emplace_back();  hI[i].emplace_back();  gxI[i].emplace_back();  gMI[i].emplace_back();
                    grhoI[i].emplace_back();  rhI[i].emplace_back();  yI[i].emplace_back();  gyI[i].emplace_back();
                    dyI[i].emplace_back();  stI[i].emplace_back();  npI[i].emplace_back();  cntI[i].emplace_back();
                    pMI[i].emplace_back();  pPI[i].emplace_back();  pTI[i].emplace_back();
                    hh[i].emplace_back();  rs[i].emplace_back();  cntR[i].emplace_back();  gxR[i].emplace_back();
                    yR[i].emplace_back();  mR[i].emplace_back();  fh[i].emplace_back();  tF[i].emplace_back();
                    rF[i].emplace_back();  k1F[i].emplace_back();  fr[i].emplace_back();  gx1[i].emplace_back();
                    b1F[i].emplace_back();  y1F[i].emplace_back();  eF[i].emplace_back();  d1F[i].emplace_back();
                    fnF[i].emplace_back();  rjF[i].emplace_back();  aok[i].emplace_back();  fp[i].emplace_back();
                    hh[i][j] = (hI[i][j].v > hmax || stI[i][j] == failure);
                    if (hh[i][j]) { hI[i][j + 1] = hI[i][j] / T(2); } else { hI[i][j + 1] = +hI[i][j]; }
                    rs[i][j] = (npI[i][j] != ph[i] || stI[i][j] == failure);
                    if (rs[i][j]) {
                        cntR[i][j] = 0;
                        gxR[i][j] = +grhoI[i][j];
                        for (int c = 0; c < 3; ++c) { yR[i][j][c] = +gyI[i][j][c]; }
                        if (bd) { mR[i][j] = +gMI[i][j]; } else { mR[i][j] = Mtot - gMI[i][j]; }
                        pMI[i][j + 1] = pMI[i][j];
                        pPI[i][j + 1] = pPI[i][j];
                        pTI[i][j + 1] = pTI[i][j];
                        gMI[i][j + 1] = +gMI[i][j];
                        for (int c = 0; c < 3; ++c) { gyI[i][j + 1][c] = +gyI[i][j][c]; }
                        grhoI[i][j + 1] = +grhoI[i][j];
                    } else {
                        pMI[i][j + 1] = gMI[i][j].v;
                        pPI[i][j + 1] = gyI[i][j][1].v;
                        pTI[i][j + 1] = gyI[i][j][2].v;
                        if (bd) { gMI[i][j + 1] = +mI[i][j]; } else { gMI[i][j + 1] = Mtot - mI[i][j]; }
                        for (int c = 0; c < 3; ++c) { gyI[i][j + 1][c] = +yI[i][j][c]; }
                        grhoI[i][j + 1] = +rhI[i][j];
                        cntR[i][j] = cntI[i][j];
                        gxR[i][j] = +gxI[i][j];
                        for (int c = 0; c < 3; ++c) { yR[i][j][c] = +yI[i][j][c]; }
                        mR[i][j] = +mI[i][j];
                    }
                    fh[i][j] = (hI[i][j + 1].v < hmax / T(10));
                    if (fh[i][j]) {
                        fI[i] = true;
                        nd[i] = j + 1;
                        break;
                    }
                    // evolve_apply_fixed_step(m, h) with the old phase
                    T yR_v[3];
                    T k1_v[3];
                    tF[i][j] = +mR[i][j];
                    for (int c = 0; c < 3; ++c) { yR_v[c] = yR[i][j][c].v; }
                    rF[i][j] = hydro_rhs(tF[i][j].v, yR_v, Mtot.v, gxR[i][j].v, dir, ph[i], k1_v);
                    for (int c = 0; c < 3; ++c) { k1F[i][j][c] = k1_v[c]; }
                    fr[i][j] = magrathea_finite(rF[i][j].v);
                    if (fr[i][j]) { gx1[i][j] = +rF[i][j]; } else { gx1[i][j] = +gxR[i][j]; }
                    b1F[i][j] = !(magrathea_finite(rF[i][j].v) && magrathea_finite(k1F[i][j][0].v)
                                  && magrathea_finite(k1F[i][j][1].v) && (dir > 0 || magrathea_finite(k1F[i][j][2].v)));
                    if (b1F[i][j]) {
                        stI[i][j + 1] = badfunc;
                        gxI[i][j + 1] = +gx1[i][j];
                        for (int c = 0; c < 3; ++c) { dyI[i][j + 1][c] = +dyI[i][j][c]; }
                        cntI[i][j + 1] = cntR[i][j];
                        mI[i][j + 1] = +mR[i][j];
                        for (int c = 0; c < 3; ++c) { yI[i][j + 1][c] = +yR[i][j][c]; }
                    } else {
                        T yF_v[3];
                        T dF_v[3];
                        gxI[i][j + 1] = rkf45_step(tF[i][j].v, hI[i][j + 1].v, yR_v, k1_v, Mtot.v, gx1[i][j].v, dir, ph[i],
                                                   yF_v, eF[i][j], dF_v);
                        for (int c = 0; c < 3; ++c) {
                            y1F[i][j][c] = yF_v[c];
                            d1F[i][j][c] = dF_v[c];
                        }
                        const T yv[3] = {y1F[i][j][0].v, y1F[i][j][1].v, y1F[i][j][2].v};
                        for (int c = 0; c < 3; ++c) { dyI[i][j + 1][c] = +d1F[i][j][c]; }
                        fnF[i][j] = (magrathea_finite(y1F[i][j][0].v) && magrathea_finite(y1F[i][j][1].v)
                                     && magrathea_finite(y1F[i][j][2].v) && magrathea_finite(d1F[i][j][0].v)
                                     && magrathea_finite(d1F[i][j][1].v) && (dir > 0 || magrathea_finite(d1F[i][j][2].v)));
                        if (!fnF[i][j]) {
                            stI[i][j + 1] = badfunc;
                            cntI[i][j + 1] = cntR[i][j];
                            mI[i][j + 1] = +mR[i][j];
                            for (int c = 0; c < 3; ++c) { yI[i][j + 1][c] = +yR[i][j][c]; }
                        } else {
                            rjF[i][j] = (rkf45_hnew(hI[i][j + 1].v, yv, eF[i][j], ode_tol) < hI[i][j + 1].v);
                            if (rjF[i][j]) {
                                stI[i][j + 1] = failure;
                                cntI[i][j + 1] = cntR[i][j];
                                mI[i][j + 1] = +mR[i][j];
                                for (int c = 0; c < 3; ++c) { yI[i][j + 1][c] = +yR[i][j][c]; }
                            } else {
                                stI[i][j + 1] = ok;
                                cntI[i][j + 1] = cntR[i][j] + 1;
                                mI[i][j + 1] = tF[i][j] + hI[i][j + 1];
                                for (int c = 0; c < 3; ++c) { yI[i][j + 1][c] = +y1F[i][j][c]; }
                            }
                        }
                    }
                    aok[i][j] = (stI[i][j + 1] == ok);
                    if (aok[i][j]) {
                        npI[i][j + 1] = magrathea_find_phase(layer, yI[i][j + 1][1].v, yI[i][j + 1][2].v);
                        fp[i][j] = (npI[i][j + 1] < 0);
                        if (fp[i][j]) {
                            fI[i] = true;
                            nd[i] = j + 1;
                            break;
                        }
                        rhI[i][j + 1] = eos_density(yI[i][j + 1][1].v, yI[i][j + 1][2].v, rhI[i][j].v, npI[i][j + 1]);
                    } else {
                        npI[i][j + 1] = npI[i][j];
                        rhI[i][j + 1] = +rhI[i][j];
                    }
                    if (!(hI[i][j + 1].v > hmax)) {
                        fI[i] = false;
                        nd[i] = j + 1;
                        break;
                    }
                }
                if (fI[i]) {
                    failed = true;
                    n = i + 1;
                    break;
                }
            } else {
                hI[i][0] = +hA[i];
                fI[i] = false;
                nd[i] = 0;
            }
            // D: the crossing step from the last grid point, cut at the phase boundary
            cr[i] = (stI[i][nd[i]] == ok && npI[i][nd[i]] != ph[i]);
            if (cr[i]) {
                const int q = (ph[i] > npI[i][nd[i]]) ? ph[i] : npI[i][nd[i]];
                if (layer == 0) {
                    const bool line1 = T(12.8) * (gyI[i][nd[i]][1].v / T(1E10)) + T(2424)
                                       >= T(13.7) * (gyI[i][nd[i]][1].v / T(1E10)) + T(2328);
                    cP[i] = line1 ? -12.8 : -13.7;
                    cT[i] = 1;
                    cTT[i] = 0;
                    c0[i] = line1 ? -2424 : -2328;
                } else if (q == 6) {
                    cP[i] = 1;
                    cT[i] = -7E-3;
                    cTT[i] = 0;
                    c0[i] = -112.5;
                } else if (q == 5) {
                    cP[i] = 1;
                    cT[i] = 2.12E-4;
                    cTT[i] = 3.49E-7;
                    c0[i] = -24.3;
                } else if (q == 4) {
                    cP[i] = 1;
                    cT[i] = -6.05E-3;
                    cTT[i] = 0;
                    c0[i] = -8.69;
                } else {
                    cP[i] = 1;
                    cT[i] = -2.76E-3;
                    cTT[i] = 0;
                    c0[i] = -9.45;
                }
                if (bd) { mb0[i] = +gMI[i][nd[i]]; } else { mb0[i] = Mtot - gMI[i][nd[i]]; }
                hc[i] = mI[i][nd[i]] - mb0[i];
                g0[i] = T(cP[i]) * (gyI[i][nd[i]][1] / T(1E10)) + T(cT[i]) * gyI[i][nd[i]][2]
                        + T(cTT[i]) * gyI[i][nd[i]][2] * gyI[i][nd[i]][2] + T(c0[i]);
                gb0[i] = +grhoI[i][nd[i]];
                T gyK_v[3];
                T kb_v[3];
                T ye_v[3];
                T de_v[3];
                for (int c = 0; c < 3; ++c) { gyK_v[c] = gyI[i][nd[i]][c].v; }
                rb[i] = hydro_rhs(mb0[i].v, gyK_v, Mtot.v, gb0[i].v, dir, ph[i], kb_v);
                for (int c = 0; c < 3; ++c) { kb[i][c] = kb_v[c]; }
                fb[i] = magrathea_finite(rb[i].v);
                if (fb[i]) { gb1[i] = +rb[i]; } else { gb1[i] = +gb0[i]; }
                gbs[i][0] = rkf45_step(mb0[i].v, hc[i].v, gyK_v, kb_v, Mtot.v, gb1[i].v, dir, ph[i], ye_v, ee[i], de_v);
                for (int c = 0; c < 3; ++c) {
                    ye[i][c] = ye_v[c];
                    de[i][c] = de_v[c];
                }
                g1[i] = T(cP[i]) * (ye[i][1] / T(1E10)) + T(cT[i]) * ye[i][2] + T(cTT[i]) * ye[i][2] * ye[i][2] + T(c0[i]);
                brk[i] = (magrathea_finite(g1[i].v)
                          && ((g0[i].v < T(0) && g1[i].v > T(0)) || (g0[i].v > T(0) && g1[i].v < T(0))));
                if (brk[i]) {
                    T yb_v[3];
                    T db_v[3];
                    sN[i][0] = g0[i] / (g0[i] - g1[i]);
                    sh[i][0] = sN[i][0] * hc[i];
                    gbs[i][1] = rkf45_step(mb0[i].v, sh[i][0].v, gyK_v, kb_v, Mtot.v, gbs[i][0].v, dir, ph[i], yb_v, eb[i][0],
                                           db_v);
                    for (int c = 0; c < 3; ++c) {
                        yb[i][0][c] = yb_v[c];
                        db[i][0][c] = db_v[c];
                    }
                    gs[i][0] = T(cP[i]) * (yb[i][0][1] / T(1E10)) + T(cT[i]) * yb[i][0][2]
                               + T(cTT[i]) * yb[i][0][2] * yb[i][0][2] + T(c0[i]);
                    nb[i] = nb_max;
                    for (int k = 0; k < nb_max; ++k) {
                        slope[i][k] = hc[i] * (T(cP[i]) * (db[i][k][1] / T(1E10))
                                               + (T(cT[i]) + T(2 * cTT[i]) * yb[i][k][2]) * db[i][k][2]);
                        sN[i][k + 1] = aad::min(aad::max(sN[i][k] - gs[i][k] / slope[i][k], T(0)), T(1));
                        sh[i][k + 1] = sN[i][k + 1] * hc[i];
                        gbs[i][k + 2] = rkf45_step(mb0[i].v, sh[i][k + 1].v, gyK_v, kb_v, Mtot.v, gbs[i][k + 1].v, dir, ph[i],
                                                   yb_v, eb[i][k + 1], db_v);
                        for (int c = 0; c < 3; ++c) {
                            yb[i][k + 1][c] = yb_v[c];
                            db[i][k + 1][c] = db_v[c];
                        }
                        gs[i][k + 1] = T(cP[i]) * (yb[i][k + 1][1] / T(1E10)) + T(cT[i]) * yb[i][k + 1][2]
                                       + T(cTT[i]) * yb[i][k + 1][2] * yb[i][k + 1][2] + T(c0[i]);
                        const T size = aad::abs(T(cP[i]) * (yb[i][k + 1][1].v / T(1E10)))
                                       + aad::abs(T(cT[i]) * yb[i][k + 1][2].v)
                                       + aad::abs(T(cTT[i]) * yb[i][k + 1][2].v * yb[i][k + 1][2].v) + aad::abs(T(c0[i]));
                        if (!(aad::abs(gs[i][k + 1].v) > T(g_rel) * size)) {
                            nb[i] = k + 1;
                            break;
                        }
                    }
                    m[i + 1] = mb0[i] + sN[i][nb[i]] * hc[i];
                    for (int c = 0; c < 3; ++c) {
                        y[i + 1][c] = +yb[i][nb[i]][c];
                        dy[i + 1][c] = +db[i][nb[i]][c];
                    }
                    cnt[i + 1] = 1;
                    rh[i + 1] = eos_density(y[i + 1][1].v, y[i + 1][2].v, rhI[i][nd[i]].v, npI[i][nd[i]]);
                } else {
                    m[i + 1] = +mI[i][nd[i]];
                    for (int c = 0; c < 3; ++c) {
                        y[i + 1][c] = +yI[i][nd[i]][c];
                        dy[i + 1][c] = +dyI[i][nd[i]][c];
                    }
                    cnt[i + 1] = cntI[i][nd[i]];
                    rh[i + 1] = +rhI[i][nd[i]];
                }
            } else {
                m[i + 1] = +mI[i][nd[i]];
                for (int c = 0; c < 3; ++c) {
                    y[i + 1][c] = +yI[i][nd[i]][c];
                    dy[i + 1][c] = +dyI[i][nd[i]][c];
                }
                cnt[i + 1] = cntI[i][nd[i]];
                rh[i + 1] = +rhI[i][nd[i]];
            }
            ph[i + 1] = npI[i][nd[i]];
        } else {
            hI[i][0] = +hA[i];
            fI[i] = false;
            nd[i] = 0;
            m[i + 1] = +mI[i][nd[i]];
            for (int c = 0; c < 3; ++c) {
                y[i + 1][c] = +yI[i][nd[i]][c];
                dy[i + 1][c] = +dyI[i][nd[i]][c];
            }
            cnt[i + 1] = cntI[i][nd[i]];
            rh[i + 1] = +rhI[i][nd[i]];
            ph[i + 1] = ph[i];
        }
        // E: new grid point
        h[i + 1] = +hI[i][nd[i]];
        pM[i + 1] = gMI[i][nd[i]].v;
        pP[i + 1] = gyI[i][nd[i]][1].v;
        pT[i + 1] = gyI[i][nd[i]][2].v;
        if (bd) { gM[i + 1] = +m[i + 1]; } else { gM[i + 1] = Mtot - m[i + 1]; }
        for (int c = 0; c < 3; ++c) { gy[i + 1][c] = +y[i + 1][c]; }
        grho[i + 1] = +rh[i + 1];
        gx[i + 1] = +rh[i + 1];
    }
    if (failed) {
        for (int c = 0; c < 4; ++c) {
            out[c] = T(NAN);
            ctl[c] = T(NAN);
        }
    } else {
        out[0] = +m[n];
        out[1] = +y[n][0];
        out[2] = +y[n][1];
        out[3] = +y[n][2];
        ctl[0] = h[n].v;
        ctl[1] = pM[n];
        ctl[2] = pP[n];
        ctl[3] = pT[n];
    }
    // ---- reverse sweep ----
    if (failed) {
        for (int c = 3; c >= 0; --c) { adj(out[c]) = T(NAN); }
    } else {
        adj(out[3]) = +y[n][2];
        adj(out[2]) = +y[n][1];
        adj(out[1]) = +y[n][0];
        adj(out[0]) = +m[n];
    }
    for (int i = n - 1; i >= 0; --i) {
        if (sok[i]) {
            if (!f0[i]) {
                if (!fI[i]) {
                    // E
                    adj(gx[i + 1]) = +rh[i + 1];
                    adj(grho[i + 1]) = +rh[i + 1];
                    for (int c = 2; c >= 0; --c) { adj(gy[i + 1][c]) = +y[i + 1][c]; }
                    if (bd) { adj(gM[i + 1]) = +m[i + 1]; } else { adj(gM[i + 1]) = Mtot - m[i + 1]; }
                    adj(h[i + 1]) = +hI[i][nd[i]];
                }
                if (pc[i]) {
                    if (!fI[i]) {
                        // D
                        if (cr[i]) {
                            if (brk[i]) {
                                eos_density_adj(y[i + 1][1], y[i + 1][2], rhI[i][nd[i]], npI[i][nd[i]], rh[i + 1]);
                                for (int c = 2; c >= 0; --c) {
                                    adj(dy[i + 1][c]) = +db[i][nb[i]][c];
                                    adj(y[i + 1][c]) = +yb[i][nb[i]][c];
                                }
                                adj(m[i + 1]) = mb0[i] + sN[i][nb[i]] * hc[i];
                                for (int k = nb[i] - 1; k >= 0; --k) {
                                    adj(gs[i][k + 1]) = T(cP[i]) * (yb[i][k + 1][1] / T(1E10)) + T(cT[i]) * yb[i][k + 1][2]
                                                        + T(cTT[i]) * yb[i][k + 1][2] * yb[i][k + 1][2] + T(c0[i]);
                                    rkf45_step_adj(mb0[i], sh[i][k + 1], gyI[i][nd[i]], kb[i], Mtot, gbs[i][k + 1], dir, ph[i],
                                                   yb[i][k + 1], eb[i][k + 1], db[i][k + 1], gbs[i][k + 2]);
                                    adj(sh[i][k + 1]) = sN[i][k + 1] * hc[i];
                                    adj(sN[i][k + 1]) = aad::min(aad::max(sN[i][k] - gs[i][k] / slope[i][k], T(0)), T(1));
                                    adj(slope[i][k]) = hc[i] * (T(cP[i]) * (db[i][k][1] / T(1E10))
                                                                + (T(cT[i]) + T(2 * cTT[i]) * yb[i][k][2]) * db[i][k][2]);
                                }
                                adj(gs[i][0]) = T(cP[i]) * (yb[i][0][1] / T(1E10)) + T(cT[i]) * yb[i][0][2]
                                                + T(cTT[i]) * yb[i][0][2] * yb[i][0][2] + T(c0[i]);
                                rkf45_step_adj(mb0[i], sh[i][0], gyI[i][nd[i]], kb[i], Mtot, gbs[i][0], dir, ph[i], yb[i][0],
                                               eb[i][0], db[i][0], gbs[i][1]);
                                adj(sh[i][0]) = sN[i][0] * hc[i];
                                adj(sN[i][0]) = g0[i] / (g0[i] - g1[i]);
                            } else {
                                adj(rh[i + 1]) = +rhI[i][nd[i]];
                                for (int c = 2; c >= 0; --c) {
                                    adj(dy[i + 1][c]) = +dyI[i][nd[i]][c];
                                    adj(y[i + 1][c]) = +yI[i][nd[i]][c];
                                }
                                adj(m[i + 1]) = +mI[i][nd[i]];
                            }
                            adj(g1[i]) = T(cP[i]) * (ye[i][1] / T(1E10)) + T(cT[i]) * ye[i][2]
                                         + T(cTT[i]) * ye[i][2] * ye[i][2] + T(c0[i]);
                            rkf45_step_adj(mb0[i], hc[i], gyI[i][nd[i]], kb[i], Mtot, gb1[i], dir, ph[i], ye[i], ee[i], de[i],
                                           gbs[i][0]);
                            if (fb[i]) { adj(gb1[i]) = +rb[i]; } else { adj(gb1[i]) = +gb0[i]; }
                            hydro_rhs_adj(mb0[i], gyI[i][nd[i]], Mtot, gb0[i], dir, ph[i], kb[i], rb[i]);
                            adj(gb0[i]) = +grhoI[i][nd[i]];
                            adj(g0[i]) = T(cP[i]) * (gyI[i][nd[i]][1] / T(1E10)) + T(cT[i]) * gyI[i][nd[i]][2]
                                         + T(cTT[i]) * gyI[i][nd[i]][2] * gyI[i][nd[i]][2] + T(c0[i]);
                            adj(hc[i]) = mI[i][nd[i]] - mb0[i];
                            if (bd) { adj(mb0[i]) = +gMI[i][nd[i]]; } else { adj(mb0[i]) = Mtot - gMI[i][nd[i]]; }
                        } else {
                            adj(rh[i + 1]) = +rhI[i][nd[i]];
                            for (int c = 2; c >= 0; --c) {
                                adj(dy[i + 1][c]) = +dyI[i][nd[i]][c];
                                adj(y[i + 1][c]) = +yI[i][nd[i]][c];
                            }
                            adj(m[i + 1]) = +mI[i][nd[i]];
                        }
                    }
                    // C
                    if (bk[i]) {
                        for (int j = nd[i] - 1; j >= 0; --j) {
                            if (!fh[i][j]) {
                                if (aok[i][j]) {
                                    if (!fp[i][j]) {
                                        eos_density_adj(yI[i][j + 1][1], yI[i][j + 1][2], rhI[i][j], npI[i][j + 1], rhI[i][j + 1]);
                                    }
                                } else {
                                    adj(rhI[i][j + 1]) = +rhI[i][j];
                                }
                                if (b1F[i][j]) {
                                    for (int c = 2; c >= 0; --c) { adj(yI[i][j + 1][c]) = +yR[i][j][c]; }
                                    adj(mI[i][j + 1]) = +mR[i][j];
                                    for (int c = 2; c >= 0; --c) { adj(dyI[i][j + 1][c]) = +dyI[i][j][c]; }
                                    adj(gxI[i][j + 1]) = +gx1[i][j];
                                } else {
                                    if (!fnF[i][j]) {
                                        for (int c = 2; c >= 0; --c) { adj(yI[i][j + 1][c]) = +yR[i][j][c]; }
                                        adj(mI[i][j + 1]) = +mR[i][j];
                                    } else {
                                        if (rjF[i][j]) {
                                            for (int c = 2; c >= 0; --c) { adj(yI[i][j + 1][c]) = +yR[i][j][c]; }
                                            adj(mI[i][j + 1]) = +mR[i][j];
                                        } else {
                                            for (int c = 2; c >= 0; --c) { adj(yI[i][j + 1][c]) = +y1F[i][j][c]; }
                                            adj(mI[i][j + 1]) = tF[i][j] + hI[i][j + 1];
                                        }
                                    }
                                    for (int c = 2; c >= 0; --c) { adj(dyI[i][j + 1][c]) = +d1F[i][j][c]; }
                                    rkf45_step_adj(tF[i][j], hI[i][j + 1], yR[i][j], k1F[i][j], Mtot, gx1[i][j], dir, ph[i],
                                                   y1F[i][j], eF[i][j], d1F[i][j], gxI[i][j + 1]);
                                }
                                if (fr[i][j]) { adj(gx1[i][j]) = +rF[i][j]; } else { adj(gx1[i][j]) = +gxR[i][j]; }
                                hydro_rhs_adj(tF[i][j], yR[i][j], Mtot, gxR[i][j], dir, ph[i], k1F[i][j], rF[i][j]);
                                adj(tF[i][j]) = +mR[i][j];
                            }
                            if (rs[i][j]) {
                                adj(grhoI[i][j + 1]) = +grhoI[i][j];
                                for (int c = 2; c >= 0; --c) { adj(gyI[i][j + 1][c]) = +gyI[i][j][c]; }
                                adj(gMI[i][j + 1]) = +gMI[i][j];
                                if (bd) { adj(mR[i][j]) = +gMI[i][j]; } else { adj(mR[i][j]) = Mtot - gMI[i][j]; }
                                for (int c = 2; c >= 0; --c) { adj(yR[i][j][c]) = +gyI[i][j][c]; }
                                adj(gxR[i][j]) = +grhoI[i][j];
                            } else {
                                adj(mR[i][j]) = +mI[i][j];
                                for (int c = 2; c >= 0; --c) { adj(yR[i][j][c]) = +yI[i][j][c]; }
                                adj(gxR[i][j]) = +gxI[i][j];
                                adj(grhoI[i][j + 1]) = +rhI[i][j];
                                for (int c = 2; c >= 0; --c) { adj(gyI[i][j + 1][c]) = +yI[i][j][c]; }
                                if (bd) { adj(gMI[i][j + 1]) = +mI[i][j]; } else { adj(gMI[i][j + 1]) = Mtot - mI[i][j]; }
                            }
                            if (hh[i][j]) { adj(hI[i][j + 1]) = hI[i][j] / T(2); } else { adj(hI[i][j + 1]) = +hI[i][j]; }
                        }
                        adj(hI[i][0]) = T(dm[i]);
                    } else {
                        adj(hI[i][0]) = +hA[i];
                    }
                } else {
                    adj(rh[i + 1]) = +rhI[i][nd[i]];
                    for (int c = 2; c >= 0; --c) {
                        adj(dy[i + 1][c]) = +dyI[i][nd[i]][c];
                        adj(y[i + 1][c]) = +yI[i][nd[i]][c];
                    }
                    adj(m[i + 1]) = +mI[i][nd[i]];
                    adj(hI[i][0]) = +hA[i];
                }
                // B
                adj(grhoI[i][0]) = +grho[i];
                for (int c = 2; c >= 0; --c) { adj(gyI[i][0][c]) = +gy[i][c]; }
                adj(gMI[i][0]) = +gM[i];
                eos_density_adj(yI[i][0][1], yI[i][0][2], rh[i], npI[i][0], rhI[i][0]);
            }
        }
        // A
        if (!sok[i]) {
            if (bh[i]) {
                adj(grho[i + 1]) = +grho[i];
                adj(gM[i + 1]) = +gM[i];
                adj(gx[i + 1]) = +gxI[i][0];
                adj(rh[i + 1]) = +rh[i];
                for (int c = 2; c >= 0; --c) {
                    adj(gy[i + 1][c]) = +gy[i][c];
                    adj(dy[i + 1][c]) = +dy[i][c];
                    adj(y[i + 1][c]) = +y[i][c];
                }
                adj(m[i + 1]) = +m[i];
                adj(h[i + 1]) = T(h[i].v / T(2));
            }
        }
        if (sok[i]) {
            for (int c = 2; c >= 0; --c) {
                adj(dyI[i][0][c]) = +d1[i][c];
                adj(yI[i][0][c]) = +y1[i][c];
            }
            adj(hA[i]) = T(hn[i]);
            adj(mI[i][0]) = +tn[i];
        }
        evolve_step_adj(m[i], y[i], h[i], m_end, dy[i], (cnt[i] > 0) ? 1 : 0, gx[i], Mtot, ode_tol, dir, ph[i], y1[i],
                        d1[i], tn[i], hn[i], st[i], gxI[i][0]);
    }
    for (int c = 2; c >= 0; --c) { adj(dy[0][c]) = T(0); }
    adj(grho[0]) = +rho0;
    for (int c = 2; c >= 0; --c) { adj(gy[0][c]) = +y0[c]; }
    if (bd) { adj(gM[0]) = +m0; } else { adj(gM[0]) = Mtot - m0; }
    adj(gx[0]) = +rho0;
    adj(rh[0]) = +rho0;
    adj(h[0]) = +h0;
    for (int c = 2; c >= 0; --c) { adj(y[0][c]) = +y0[c]; }
    adj(m[0]) = +m0;
}
