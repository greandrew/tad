// src/adjoint/integrate_layer_adj.hpp — adjoint of src/forward/tierC/integrate_layer.hpp::integrate_layer (derived via
// derive-adjoint). Host only (AAD_HOST, registry profile = "host"): the layer loop and the phase-boundary do-loop have no
// cap (R5 host-only form, std::deque storage, executed counts recorded in n and nd[i]); the boundary Newton loop is
// bounded by the forward's nb_max = 8 (R5 bounded form, count recorded in nbn[i]). m0, y0[0..2], h0, rho0, m_end and Mtot
// are differentiated inputs (y0 a pure-input array, never assigned); P_stop and ode_tol are R7 and keep their position as
// plain T, dir, layer and phase0 are R7 control integers. out[0..3] are pure output slots (§4), each written exactly once
// on each exit path; ctl[0..3] are non-differentiated outputs (§4, R7): plain T, set from .v, no reverse statement.
// SSA key (statement numbers used on the TBR line; i = outer pass, j = do-loop pass, k = Newton iteration, c = component):
//  1 hmax (R7), fw = (dir > 0) recorded once
//  2 state 0: m[0] = +m0; y[0][c] = +y0[c]; h[0] = +h0; rhot[0] = +rho0; gx[0] = +rho0; phase[0]; fw: gM[0] = +m0 |
//    Mtot - m0; gy[0][c] = +y0[c]; grho[0] = +rho0; pM/pP/pT[0]; count[0]; dydt[0][c] = T(0); status[0]
//  3 exit test on m[i].v, y[i][1].v (n = i)
//  4 ru[i]; egx[i] = evolve_step(m[i], y[i], h[i], m_end, dydt[i], ru[i], gx[i], Mtot, ...; ey[i], ed[i], etn[i], ehn[i],
//    est[i])
//  5 eok[i]; !eok: retry[i]; retry: state i+1 = h[i+1] = T(h[i].v / T(2)), count 0, gx[i+1] = +egx[i], the rest value
//    copies (the forward's `continue`) | fl[i] (the forward's failure `break`)
//  6 eok: wm[i][0] = +etn[i]; wy[i][0][c] = +ey[i][c], wdy[i][0][c] = +ed[i][c]; wcn[i][0] = 1
//  7 wnp[i][0] = magrathea_find_phase (R7); npb0[i] -> fl[i]
//  8 wrt[i][0] = eos_density(wy[i][0][1], wy[i][0][2], rhot[i], wnp[i][0])
//  9 pc[i]; pc: dmv[i] (R7), bg[i] = (dmv[i] > hmax) | bg[i] = false; bg: wh[i][0] = T(dmv[i]) | wh[i][0] = T(ehn[i])
//    (the forward's h = S(hn) after an accepted step is a constant: the step control is not differentiated)
// 10 do-loop entry state: wgx[i][0] = +egx[i]; wgM[i][0] = +gM[i]; wgy[i][0][c] = +gy[i][c]; wgr[i][0] = +grho[i];
//    wst/wpM/wpP/wpT[i][0] (R7)
// 11 do-loop pass j (bg only; nd[i] recorded): a bh, wh[i][j+1] = wh / T(2) | +wh; b br, restore arm (bgx = +wgr,
//    by = +wgy, bm = fw ? +wgM : Mtot - wgM, grid point copied) | grid arm (wpM/wpP/wpT, wgM[j+1] = fw ? +wm : Mtot - wm,
//    wgy[j+1] = +wy, wgr[j+1] = +wrt, bm/by/bgx copied); c fh (failure); d ft0 = +bm, fr = hydro_rhs(...; fk1), finr,
//    cgx = +fr | +bgx, g1ok, !g1ok: badfunc (wgx/wdy/wm/wy[j+1] copied) | wgx[j+1] = rkf45_step(ft0, wh[j+1], by, fk1,
//    Mtot, cgx; fy1, fe, fd1), wdy[j+1] = +fd1, g2ok, acc (rkf45_hnew on values), acc: wm[j+1] = ft0 + wh[j+1],
//    wy[j+1] = +fy1 | wm/wy[j+1] copied; e acc: wnp[j+1] (R7), npb (failure), wrt[j+1] = eos_density(wy[j+1][1],
//    wy[j+1][2], wrt[j], wnp[j+1]) | wrt[j+1] = +wrt[j]; exit when fh || npb || !(wh[j+1].v > hmax)
// 12 fl[i] = bg && (fh || npb) at pass nd[i] - 1 (the forward's `if (failed) break;`)
// 13 cs[i] (crossing step); cs: xcP/xcT/xcTT/xc0 (R7, every arm of the forward's layer/q chain assigns all four once),
//    xmb = fw ? +wgM[nd] : Mtot - wgM[nd], xhc = wm[nd] - xmb, xg0, xgb0 = +wgr[nd], xrb = hydro_rhs(...; xkb), xfin,
//    xgb1 = +xrb | +xgb0, xgb2 = rkf45_step(xmb, xhc, wgy[nd], xkb, Mtot, xgb1; xye, xee, xde), xg1, xb | xb = false
// 14 xb: ns[i][0] = xg0 / (xg0 - xg1); nsh[i][0] = ns * xhc; ngb[i][0] = rkf45_step(xmb, nsh[i][0], wgy[nd], xkb, Mtot,
//    xgb2; nyb, neb, ndb); ngs[i][0]; Newton k < nbn[i]: nsl[k], ns[k+1], nsh[k+1], ngb[k+1] = rkf45_step(..., ngb[k]; ...),
//    ngs[k+1]
// 15 xb: m[i+1] = xmb + ns[nbn] * xhc; y[i+1][c] = +nyb[nbn][c], dydt[i+1][c] = +ndb[nbn][c]; count 1;
//    rhot[i+1] = eos_density(y[i+1][1], y[i+1][2], wrt[nd], wnp[nd]) | m/y/dydt/count/rhot copied from the do-loop state nd
// 16 phase[i+1] (R7); h[i+1] = +wh[i][nd]; status[i+1] (R7)
// 17 grid point: pM/pP/pT[i+1] (R7); gM[i+1] = fw ? +m[i+1] : Mtot - m[i+1]; gy[i+1][c] = +y[i+1][c];
//    grho[i+1] = +rhot[i+1]; gx[i+1] = +rhot[i+1]
// 18 exit when fl[i] (n = i + 1)
// 19 failed; out[k] = T(NAN) | out[0] = +m[n], out[1 + c] = +y[n][c]; ctl (R7)
// The forward's mid-body exits (`continue` after a retried step, the failure `break`s) are the per-pass recorded
// branches eok/retry/npb0/fl with the exit test at the end of the pass; the do-loop's exits are the per-pass recorded
// fh/npb with its `while (h > hmax)` test (on .v) at the end of the pass. Every SSA version of a loop-carried variable
// is assigned on every path that continues (value copies +x in the arms that leave it unchanged, R8). The do-loop's
// state is stored per (pass i, do-loop pass j) in nested deques whose element 0 is the state after the accepted step
// (the do-loop runs only if bg[i], nd[i] = 0 otherwise), so the crossing step and the end of the pass read element
// nd[i]. The crossing step's nested `if (bracket)` is the flat recorded pair cs[i], xb[i] (xb implies cs). The forward
// argument expressions s * hc of rkf45_step are SSA locals nsh (composite call on leaves, §4). dm, size, the boundary
// coefficients and pM/pP/pT are read only as values (step control, stop tests, ctl): R7 plain T, no reverse statement.
// Composite calls (§4): evolve_step / hydro_rhs / rkf45_step / eos_density on values in the forward sweep with plain-T
// value views for their array arguments (rkf45_step_adj precedent), their _adj on the ad<T> objects at the mirrored
// positions; rkf45_hnew is called on values only (the step-size control is not differentiated).
#pragma once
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

#include <cmath>   // NAN

template <class T>
AAD_HOST void integrate_layer_adj(aad::ad<T>& m0, aad::ad<T> (&y0)[3], aad::ad<T>& h0, aad::ad<T>& rho0,
                                  aad::ad<T>& m_end, aad::ad<T>& Mtot, T P_stop, T ode_tol, int dir, int layer,
                                  int phase0, aad::ad<T> (&out)[4], T (&ctl)[4]) {
    // TBR: hmax (stmt 1) R7; fw (stmt 1) recorded (R4); m[i], y[i][c], h[i], rhot[i], gx[i], gM[i], gy[i][c], grho[i], dydt[i][c] (stmts 2, 5, 15-17) stored per pass (R5); phase[i], count[i], status[i], pM[i], pP[i], pT[i] (stmts 2, 5, 15-17) R7; n (stmt 18) recorded (R5); ru[i], ehn[i], est[i] (stmt 4) R7; egx[i], ey[i][c], ed[i][c], etn[i] (stmt 4) stored per pass (R5); eok[i], retry[i], npb0[i], pc[i], bg[i], fl[i] (stmts 5, 7, 9, 12) recorded (R4); dmv[i] (stmt 9) R7; wh[i][j], wm[i][j], wy[i][j][c], wgx[i][j], wgM[i][j], wgy[i][j][c], wgr[i][j], wdy[i][j][c], wrt[i][j] (stmts 6, 8-11) stored per do-loop pass (R5); wst[i][j], wnp[i][j], wcn[i][j], wpM[i][j], wpP[i][j], wpT[i][j] (stmts 6-7, 10-11) R7; nd[i] (stmt 11) recorded (R5); bh[i][j], br[i][j], fh[i][j], finr[i][j], g1ok[i][j], g2ok[i][j], acc[i][j], npb[i][j] (stmt 11) recorded (R4); bm[i][j], by[i][j][c], bgx[i][j], ft0[i][j], cgx[i][j], fr[i][j], fk1[i][j][c], fy1[i][j][c], fd1[i][j][c] (stmt 11) stored per do-loop pass (R5); fe[i][j][c] (stmt 11) R7; cs[i], xfin[i], xb[i] (stmt 13) recorded (R4); xcP[i], xcT[i], xcTT[i], xc0[i], xee[i][c] (stmt 13) R7; xmb[i], xhc[i], xg0[i], xgb0[i], xrb[i], xkb[i][c], xgb1[i], xgb2[i], xye[i][c], xde[i][c], xg1[i] (stmt 13) stored per pass (R5); ns[i][k], nsh[i][k], nsl[i][k], ngs[i][k], ngb[i][k], nyb[i][k][c], ndb[i][k][c] (stmt 14) stored per Newton iteration (R5); neb[i][k][c] (stmt 14) R7; nbn[i] (stmt 14) recorded (R5); y_v, dy_v, ey_v, ed_v, et_v, by_v, fk1_v, fy1_v, fd1_v, yv, cb, q, line1, gy_v, kb_v, ye_v, de_v, yb_v, db_v, size (stmts 4, 11, 13-14) R7; failed (stmt 19) recorded (R4)
    // ARGS: m0 private; y0 private; h0 private; rho0 private; m_end private; Mtot private; out private
    // ---- forward sweep ----
    constexpr double ME = 5.9722E27;
    constexpr int ok = 0;
    constexpr int failure = 1;
    constexpr int badfunc = 2;
    constexpr int nb_max = 8;
    constexpr double g_rel = 1e-13;
    const T hmax = T(ME) * ode_tol;
    const bool fw = (dir > 0);
    std::deque<aad::ad<T>> m(1);
    std::deque<aad::ad<T>[3]> y(1);
    std::deque<aad::ad<T>> h(1);
    std::deque<aad::ad<T>> rhot(1);
    std::deque<aad::ad<T>> gx(1);
    std::deque<int> phase(1);
    std::deque<aad::ad<T>> gM(1);
    std::deque<aad::ad<T>[3]> gy(1);
    std::deque<aad::ad<T>> grho(1);
    std::deque<T> pM(1);
    std::deque<T> pP(1);
    std::deque<T> pT(1);
    std::deque<int> count(1);
    std::deque<aad::ad<T>[3]> dydt(1);
    std::deque<int> status(1);
    std::deque<int> ru;
    std::deque<aad::ad<T>> egx;
    std::deque<aad::ad<T>[3]> ey;
    std::deque<aad::ad<T>[3]> ed;
    std::deque<aad::ad<T>> etn;
    std::deque<T> ehn;
    std::deque<int> est;
    std::deque<bool> eok;
    std::deque<bool> retry;
    std::deque<bool> npb0;
    std::deque<bool> pc;
    std::deque<bool> bg;
    std::deque<bool> fl;
    std::deque<T> dmv;
    std::deque<int> nd;
    std::deque<std::deque<aad::ad<T>>> wh;
    std::deque<std::deque<aad::ad<T>>> wm;
    std::deque<std::deque<aad::ad<T>[3]>> wy;
    std::deque<std::deque<aad::ad<T>>> wgx;
    std::deque<std::deque<aad::ad<T>>> wgM;
    std::deque<std::deque<aad::ad<T>[3]>> wgy;
    std::deque<std::deque<aad::ad<T>>> wgr;
    std::deque<std::deque<aad::ad<T>[3]>> wdy;
    std::deque<std::deque<aad::ad<T>>> wrt;
    std::deque<std::deque<int>> wst;
    std::deque<std::deque<int>> wnp;
    std::deque<std::deque<int>> wcn;
    std::deque<std::deque<T>> wpM;
    std::deque<std::deque<T>> wpP;
    std::deque<std::deque<T>> wpT;
    std::deque<std::deque<bool>> bh;
    std::deque<std::deque<bool>> br;
    std::deque<std::deque<bool>> fh;
    std::deque<std::deque<bool>> finr;
    std::deque<std::deque<bool>> g1ok;
    std::deque<std::deque<bool>> g2ok;
    std::deque<std::deque<bool>> acc;
    std::deque<std::deque<bool>> npb;
    std::deque<std::deque<aad::ad<T>>> bm;
    std::deque<std::deque<aad::ad<T>[3]>> by;
    std::deque<std::deque<aad::ad<T>>> bgx;
    std::deque<std::deque<aad::ad<T>>> ft0;
    std::deque<std::deque<aad::ad<T>>> fr;
    std::deque<std::deque<aad::ad<T>[3]>> fk1;
    std::deque<std::deque<aad::ad<T>>> cgx;
    std::deque<std::deque<aad::ad<T>[3]>> fy1;
    std::deque<std::deque<T[3]>> fe;
    std::deque<std::deque<aad::ad<T>[3]>> fd1;
    std::deque<bool> cs;
    std::deque<bool> xfin;
    std::deque<bool> xb;
    std::deque<T> xcP;
    std::deque<T> xcT;
    std::deque<T> xcTT;
    std::deque<T> xc0;
    std::deque<aad::ad<T>> xmb;
    std::deque<aad::ad<T>> xhc;
    std::deque<aad::ad<T>> xg0;
    std::deque<aad::ad<T>> xgb0;
    std::deque<aad::ad<T>> xrb;
    std::deque<aad::ad<T>[3]> xkb;
    std::deque<aad::ad<T>> xgb1;
    std::deque<aad::ad<T>> xgb2;
    std::deque<aad::ad<T>[3]> xye;
    std::deque<T[3]> xee;
    std::deque<aad::ad<T>[3]> xde;
    std::deque<aad::ad<T>> xg1;
    std::deque<aad::ad<T>[nb_max + 1]> ns;
    std::deque<aad::ad<T>[nb_max + 1]> nsh;
    std::deque<aad::ad<T>[nb_max + 1]> ngb;
    std::deque<aad::ad<T>[nb_max + 1][3]> nyb;
    std::deque<T[nb_max + 1][3]> neb;
    std::deque<aad::ad<T>[nb_max + 1][3]> ndb;
    std::deque<aad::ad<T>[nb_max + 1]> ngs;
    std::deque<aad::ad<T>[nb_max]> nsl;
    std::deque<int> nbn;
    int n = 0;
    m[0] = +m0;
    for (int c = 0; c < 3; ++c) { y[0][c] = +y0[c]; }
    h[0] = +h0;
    rhot[0] = +rho0;
    gx[0] = +rho0;
    phase[0] = phase0;
    if (fw) { gM[0] = +m0; } else { gM[0] = Mtot - m0; }
    for (int c = 0; c < 3; ++c) { gy[0][c] = +y0[c]; }
    grho[0] = +rho0;
    pM[0] = gM[0].v;
    pP[0] = y0[1].v;
    pT[0] = y0[2].v;
    count[0] = 0;
    for (int c = 0; c < 3; ++c) { dydt[0][c] = T(0); }
    status[0] = ok;
    for (int i = 0; ; ++i) {
        if (!(m[i].v < m_end.v && (fw ? (y[i][1].v > P_stop) : (y[i][1].v < P_stop)))) { n = i; break; }
        m.emplace_back();  y.emplace_back();  h.emplace_back();  rhot.emplace_back();  gx.emplace_back();
        phase.emplace_back();  gM.emplace_back();  gy.emplace_back();  grho.emplace_back();  pM.emplace_back();
        pP.emplace_back();  pT.emplace_back();  count.emplace_back();  dydt.emplace_back();  status.emplace_back();
        ru.emplace_back();  egx.emplace_back();  ey.emplace_back();  ed.emplace_back();  etn.emplace_back();
        ehn.emplace_back();  est.emplace_back();  eok.emplace_back();  retry.emplace_back();  npb0.emplace_back();
        pc.emplace_back();  bg.emplace_back();  fl.emplace_back();  dmv.emplace_back();
        nd.emplace_back();
        wh.emplace_back(1);  wm.emplace_back(1);  wy.emplace_back(1);  wgx.emplace_back(1);  wgM.emplace_back(1);
        wgy.emplace_back(1);  wgr.emplace_back(1);  wdy.emplace_back(1);  wrt.emplace_back(1);  wst.emplace_back(1);
        wnp.emplace_back(1);  wcn.emplace_back(1);  wpM.emplace_back(1);  wpP.emplace_back(1);  wpT.emplace_back(1);
        bh.emplace_back();  br.emplace_back();  fh.emplace_back();  finr.emplace_back();  g1ok.emplace_back();
        g2ok.emplace_back();  acc.emplace_back();  npb.emplace_back();  bm.emplace_back();  by.emplace_back();
        bgx.emplace_back();  ft0.emplace_back();  fr.emplace_back();  fk1.emplace_back();  cgx.emplace_back();
        fy1.emplace_back();  fe.emplace_back();  fd1.emplace_back();
        cs.emplace_back();  xfin.emplace_back();  xb.emplace_back();  xcP.emplace_back();  xcT.emplace_back();
        xcTT.emplace_back();  xc0.emplace_back();  xmb.emplace_back();  xhc.emplace_back();  xg0.emplace_back();
        xgb0.emplace_back();  xrb.emplace_back();  xkb.emplace_back();  xgb1.emplace_back();  xgb2.emplace_back();
        xye.emplace_back();  xee.emplace_back();  xde.emplace_back();  xg1.emplace_back();
        ns.emplace_back();  nsh.emplace_back();  ngb.emplace_back();  nyb.emplace_back();  neb.emplace_back();
        ndb.emplace_back();  ngs.emplace_back();  nsl.emplace_back();  nbn.emplace_back();
        T y_v[3];
        T dy_v[3];
        T ey_v[3];
        T ed_v[3];
        T et_v;
        for (int c = 0; c < 3; ++c) { y_v[c] = y[i][c].v; }
        for (int c = 0; c < 3; ++c) { dy_v[c] = dydt[i][c].v; }
        ru[i] = (count[i] > 0) ? 1 : 0;
        egx[i] = evolve_step(m[i].v, y_v, h[i].v, m_end.v, dy_v, ru[i], gx[i].v, Mtot.v, ode_tol, dir, phase[i], ey_v,
                             ed_v, et_v, ehn[i], est[i]);
        for (int c = 0; c < 3; ++c) { ey[i][c] = ey_v[c]; }
        for (int c = 0; c < 3; ++c) { ed[i][c] = ed_v[c]; }
        etn[i] = et_v;
        eok[i] = (est[i] == ok);
        if (!eok[i]) {
            retry[i] = (est[i] == badfunc && h[i].v / T(ME) > T(1E-13));
            if (retry[i]) {
                h[i + 1] = T(h[i].v / T(2));
                count[i + 1] = 0;
                m[i + 1] = +m[i];
                for (int c = 0; c < 3; ++c) {
                    y[i + 1][c] = +y[i][c];
                    dydt[i + 1][c] = +dydt[i][c];
                }
                gx[i + 1] = +egx[i];
                rhot[i + 1] = +rhot[i];
                phase[i + 1] = phase[i];
                gM[i + 1] = +gM[i];
                for (int c = 0; c < 3; ++c) { gy[i + 1][c] = +gy[i][c]; }
                grho[i + 1] = +grho[i];
                pM[i + 1] = pM[i];
                pP[i + 1] = pP[i];
                pT[i + 1] = pT[i];
                status[i + 1] = est[i];
                fl[i] = false;
            } else {
                fl[i] = true;
            }
        } else {
            retry[i] = false;
            wm[i][0] = +etn[i];
            for (int c = 0; c < 3; ++c) {
                wy[i][0][c] = +ey[i][c];
                wdy[i][0][c] = +ed[i][c];
            }
            wcn[i][0] = 1;
            wnp[i][0] = magrathea_find_phase(layer, wy[i][0][1].v, wy[i][0][2].v);
            npb0[i] = (wnp[i][0] < 0);
            if (npb0[i]) {
                fl[i] = true;
            } else {
                wrt[i][0] = eos_density(wy[i][0][1].v, wy[i][0][2].v, rhot[i].v, wnp[i][0]);
                pc[i] = (wnp[i][0] != phase[i]);
                if (pc[i]) {
                    dmv[i] = fw ? wm[i][0].v - gM[i].v : gM[i].v - Mtot.v + wm[i][0].v;
                    bg[i] = (dmv[i] > hmax);
                } else {
                    bg[i] = false;
                }
                if (bg[i]) { wh[i][0] = T(dmv[i]); } else { wh[i][0] = T(ehn[i]); }
                wgx[i][0] = +egx[i];
                wgM[i][0] = +gM[i];
                for (int c = 0; c < 3; ++c) { wgy[i][0][c] = +gy[i][c]; }
                wgr[i][0] = +grho[i];
                wst[i][0] = est[i];
                wpM[i][0] = pM[i];
                wpP[i][0] = pP[i];
                wpT[i][0] = pT[i];
                nd[i] = 0;
                if (bg[i]) {
                    for (int j = 0; ; ++j) {
                        wh[i].emplace_back();  wm[i].emplace_back();  wy[i].emplace_back();  wgx[i].emplace_back();
                        wgM[i].emplace_back();  wgy[i].emplace_back();  wgr[i].emplace_back();  wdy[i].emplace_back();
                        wrt[i].emplace_back();  wst[i].emplace_back();  wnp[i].emplace_back();  wcn[i].emplace_back();
                        wpM[i].emplace_back();  wpP[i].emplace_back();  wpT[i].emplace_back();
                        bh[i].emplace_back();  br[i].emplace_back();  fh[i].emplace_back();  finr[i].emplace_back();
                        g1ok[i].emplace_back();  g2ok[i].emplace_back();  acc[i].emplace_back();  npb[i].emplace_back();
                        bm[i].emplace_back();  by[i].emplace_back();  bgx[i].emplace_back();  ft0[i].emplace_back();
                        fr[i].emplace_back();  fk1[i].emplace_back();  cgx[i].emplace_back();  fy1[i].emplace_back();
                        fe[i].emplace_back();  fd1[i].emplace_back();
                        bh[i][j] = (wh[i][j].v > hmax || wst[i][j] == failure);
                        if (bh[i][j]) { wh[i][j + 1] = wh[i][j] / T(2); } else { wh[i][j + 1] = +wh[i][j]; }
                        br[i][j] = (wnp[i][j] != phase[i] || wst[i][j] == failure);
                        int cb;
                        if (br[i][j]) {
                            cb = 0;
                            bgx[i][j] = +wgr[i][j];
                            for (int c = 0; c < 3; ++c) { by[i][j][c] = +wgy[i][j][c]; }
                            if (fw) { bm[i][j] = +wgM[i][j]; } else { bm[i][j] = Mtot - wgM[i][j]; }
                            wpM[i][j + 1] = wpM[i][j];
                            wpP[i][j + 1] = wpP[i][j];
                            wpT[i][j + 1] = wpT[i][j];
                            wgM[i][j + 1] = +wgM[i][j];
                            for (int c = 0; c < 3; ++c) { wgy[i][j + 1][c] = +wgy[i][j][c]; }
                            wgr[i][j + 1] = +wgr[i][j];
                        } else {
                            cb = wcn[i][j];
                            wpM[i][j + 1] = wgM[i][j].v;
                            wpP[i][j + 1] = wgy[i][j][1].v;
                            wpT[i][j + 1] = wgy[i][j][2].v;
                            if (fw) { wgM[i][j + 1] = +wm[i][j]; } else { wgM[i][j + 1] = Mtot - wm[i][j]; }
                            for (int c = 0; c < 3; ++c) { wgy[i][j + 1][c] = +wy[i][j][c]; }
                            wgr[i][j + 1] = +wrt[i][j];
                            bm[i][j] = +wm[i][j];
                            for (int c = 0; c < 3; ++c) { by[i][j][c] = +wy[i][j][c]; }
                            bgx[i][j] = +wgx[i][j];
                        }
                        fh[i][j] = (wh[i][j + 1].v < hmax / T(10));
                        if (!fh[i][j]) {
                            T by_v[3];
                            T fk1_v[3];
                            ft0[i][j] = +bm[i][j];
                            for (int c = 0; c < 3; ++c) { by_v[c] = by[i][j][c].v; }
                            fr[i][j] = hydro_rhs(ft0[i][j].v, by_v, Mtot.v, bgx[i][j].v, dir, phase[i], fk1_v);
                            for (int c = 0; c < 3; ++c) { fk1[i][j][c] = fk1_v[c]; }
                            finr[i][j] = magrathea_finite(fr[i][j].v);
                            if (finr[i][j]) { cgx[i][j] = +fr[i][j]; } else { cgx[i][j] = +bgx[i][j]; }
                            g1ok[i][j] = (magrathea_finite(fr[i][j].v) && magrathea_finite(fk1[i][j][0].v)
                                          && magrathea_finite(fk1[i][j][1].v)
                                          && (dir > 0 || magrathea_finite(fk1[i][j][2].v)));
                            if (!g1ok[i][j]) {
                                wst[i][j + 1] = badfunc;
                                wgx[i][j + 1] = +cgx[i][j];
                                for (int c = 0; c < 3; ++c) { wdy[i][j + 1][c] = +wdy[i][j][c]; }
                                wm[i][j + 1] = +bm[i][j];
                                for (int c = 0; c < 3; ++c) { wy[i][j + 1][c] = +by[i][j][c]; }
                                wcn[i][j + 1] = cb;
                                g2ok[i][j] = false;
                                acc[i][j] = false;
                            } else {
                                T fy1_v[3];
                                T fd1_v[3];
                                wgx[i][j + 1] = rkf45_step(ft0[i][j].v, wh[i][j + 1].v, by_v, fk1_v, Mtot.v, cgx[i][j].v,
                                                           dir, phase[i], fy1_v, fe[i][j], fd1_v);
                                for (int c = 0; c < 3; ++c) { fy1[i][j][c] = fy1_v[c]; }
                                for (int c = 0; c < 3; ++c) { fd1[i][j][c] = fd1_v[c]; }
                                const T yv[3] = {fy1[i][j][0].v, fy1[i][j][1].v, fy1[i][j][2].v};
                                for (int c = 0; c < 3; ++c) { wdy[i][j + 1][c] = +fd1[i][j][c]; }
                                g2ok[i][j] = (magrathea_finite(fy1[i][j][0].v) && magrathea_finite(fy1[i][j][1].v)
                                              && magrathea_finite(fy1[i][j][2].v) && magrathea_finite(fd1[i][j][0].v)
                                              && magrathea_finite(fd1[i][j][1].v)
                                              && (dir > 0 || magrathea_finite(fd1[i][j][2].v)));
                                acc[i][j] = (g2ok[i][j] && !(rkf45_hnew(wh[i][j + 1].v, yv, fe[i][j], ode_tol) < wh[i][j + 1].v));
                                if (acc[i][j]) {
                                    wst[i][j + 1] = ok;
                                    wcn[i][j + 1] = cb + 1;
                                    wm[i][j + 1] = ft0[i][j] + wh[i][j + 1];
                                    for (int c = 0; c < 3; ++c) { wy[i][j + 1][c] = +fy1[i][j][c]; }
                                } else {
                                    wst[i][j + 1] = g2ok[i][j] ? failure : badfunc;
                                    wcn[i][j + 1] = cb;
                                    wm[i][j + 1] = +bm[i][j];
                                    for (int c = 0; c < 3; ++c) { wy[i][j + 1][c] = +by[i][j][c]; }
                                }
                            }
                            if (acc[i][j]) {
                                wnp[i][j + 1] = magrathea_find_phase(layer, wy[i][j + 1][1].v, wy[i][j + 1][2].v);
                                npb[i][j] = (wnp[i][j + 1] < 0);
                                if (!npb[i][j]) {
                                    wrt[i][j + 1] = eos_density(wy[i][j + 1][1].v, wy[i][j + 1][2].v, wrt[i][j].v,
                                                                wnp[i][j + 1]);
                                }
                            } else {
                                wnp[i][j + 1] = wnp[i][j];
                                npb[i][j] = false;
                                wrt[i][j + 1] = +wrt[i][j];
                            }
                        }
                        if (fh[i][j] || npb[i][j] || !(wh[i][j + 1].v > hmax)) { nd[i] = j + 1; break; }
                    }
                }
                fl[i] = (bg[i] && (fh[i][nd[i] - 1] || npb[i][nd[i] - 1]));
                if (!fl[i]) {
                    T gy_v[3];
                    T kb_v[3];
                    cs[i] = (pc[i] && wst[i][nd[i]] == ok && wnp[i][nd[i]] != phase[i]);
                    if (cs[i]) {
                        const int q = (phase[i] > wnp[i][nd[i]]) ? phase[i] : wnp[i][nd[i]];
                        if (layer == 0) {
                            const bool line1 = (T(12.8) * (wgy[i][nd[i]][1].v / T(1E10)) + T(2424)
                                                >= T(13.7) * (wgy[i][nd[i]][1].v / T(1E10)) + T(2328));
                            xcP[i] = line1 ? T(-12.8) : T(-13.7);
                            xcT[i] = T(1);
                            xcTT[i] = T(0);
                            xc0[i] = line1 ? T(-2424) : T(-2328);
                        } else if (q == 6) {
                            xcP[i] = T(1);
                            xcT[i] = T(-7E-3);
                            xcTT[i] = T(0);
                            xc0[i] = T(-112.5);
                        } else if (q == 5) {
                            xcP[i] = T(1);
                            xcT[i] = T(2.12E-4);
                            xcTT[i] = T(3.49E-7);
                            xc0[i] = T(-24.3);
                        } else if (q == 4) {
                            xcP[i] = T(1);
                            xcT[i] = T(-6.05E-3);
                            xcTT[i] = T(0);
                            xc0[i] = T(-8.69);
                        } else {
                            xcP[i] = T(1);
                            xcT[i] = T(-2.76E-3);
                            xcTT[i] = T(0);
                            xc0[i] = T(-9.45);
                        }
                        if (fw) { xmb[i] = +wgM[i][nd[i]]; } else { xmb[i] = Mtot - wgM[i][nd[i]]; }
                        xhc[i] = wm[i][nd[i]] - xmb[i];
                        xg0[i] = xcP[i] * (wgy[i][nd[i]][1] / T(1E10)) + xcT[i] * wgy[i][nd[i]][2]
                                 + xcTT[i] * wgy[i][nd[i]][2] * wgy[i][nd[i]][2] + xc0[i];
                        xgb0[i] = +wgr[i][nd[i]];
                        for (int c = 0; c < 3; ++c) { gy_v[c] = wgy[i][nd[i]][c].v; }
                        xrb[i] = hydro_rhs(xmb[i].v, gy_v, Mtot.v, xgb0[i].v, dir, phase[i], kb_v);
                        for (int c = 0; c < 3; ++c) { xkb[i][c] = kb_v[c]; }
                        xfin[i] = magrathea_finite(xrb[i].v);
                        if (xfin[i]) { xgb1[i] = +xrb[i]; } else { xgb1[i] = +xgb0[i]; }
                        T ye_v[3];
                        T de_v[3];
                        xgb2[i] = rkf45_step(xmb[i].v, xhc[i].v, gy_v, kb_v, Mtot.v, xgb1[i].v, dir, phase[i], ye_v,
                                             xee[i], de_v);
                        for (int c = 0; c < 3; ++c) { xye[i][c] = ye_v[c]; }
                        for (int c = 0; c < 3; ++c) { xde[i][c] = de_v[c]; }
                        xg1[i] = xcP[i] * (xye[i][1] / T(1E10)) + xcT[i] * xye[i][2] + xcTT[i] * xye[i][2] * xye[i][2]
                                 + xc0[i];
                        xb[i] = (magrathea_finite(xg1[i].v)
                                 && ((xg0[i].v < T(0) && xg1[i].v > T(0)) || (xg0[i].v > T(0) && xg1[i].v < T(0))));
                    } else {
                        xb[i] = false;
                    }
                    if (xb[i]) {
                        T yb_v[3];
                        T db_v[3];
                        ns[i][0] = xg0[i] / (xg0[i] - xg1[i]);
                        nsh[i][0] = ns[i][0] * xhc[i];
                        ngb[i][0] = rkf45_step(xmb[i].v, nsh[i][0].v, gy_v, kb_v, Mtot.v, xgb2[i].v, dir, phase[i], yb_v,
                                               neb[i][0], db_v);
                        for (int c = 0; c < 3; ++c) { nyb[i][0][c] = yb_v[c]; }
                        for (int c = 0; c < 3; ++c) { ndb[i][0][c] = db_v[c]; }
                        ngs[i][0] = xcP[i] * (nyb[i][0][1] / T(1E10)) + xcT[i] * nyb[i][0][2]
                                    + xcTT[i] * nyb[i][0][2] * nyb[i][0][2] + xc0[i];
                        nbn[i] = nb_max;
                        for (int k = 0; k < nb_max; ++k) {
                            const T size = aad::abs(xcP[i] * (nyb[i][k][1].v / T(1E10))) + aad::abs(xcT[i] * nyb[i][k][2].v)
                                           + aad::abs(xcTT[i] * nyb[i][k][2].v * nyb[i][k][2].v) + aad::abs(xc0[i]);
                            if (!(aad::abs(ngs[i][k].v) > T(g_rel) * size)) { nbn[i] = k; break; }
                            nsl[i][k] = xhc[i] * (xcP[i] * (ndb[i][k][1] / T(1E10))
                                                  + (xcT[i] + (T(2) * xcTT[i]) * nyb[i][k][2]) * ndb[i][k][2]);
                            ns[i][k + 1] = aad::min(aad::max(ns[i][k] - ngs[i][k] / nsl[i][k], T(0)), T(1));
                            nsh[i][k + 1] = ns[i][k + 1] * xhc[i];
                            ngb[i][k + 1] = rkf45_step(xmb[i].v, nsh[i][k + 1].v, gy_v, kb_v, Mtot.v, ngb[i][k].v, dir,
                                                       phase[i], yb_v, neb[i][k + 1], db_v);
                            for (int c = 0; c < 3; ++c) { nyb[i][k + 1][c] = yb_v[c]; }
                            for (int c = 0; c < 3; ++c) { ndb[i][k + 1][c] = db_v[c]; }
                            ngs[i][k + 1] = xcP[i] * (nyb[i][k + 1][1] / T(1E10)) + xcT[i] * nyb[i][k + 1][2]
                                            + xcTT[i] * nyb[i][k + 1][2] * nyb[i][k + 1][2] + xc0[i];
                        }
                        m[i + 1] = xmb[i] + ns[i][nbn[i]] * xhc[i];
                        for (int c = 0; c < 3; ++c) {
                            y[i + 1][c] = +nyb[i][nbn[i]][c];
                            dydt[i + 1][c] = +ndb[i][nbn[i]][c];
                        }
                        count[i + 1] = 1;
                        rhot[i + 1] = eos_density(y[i + 1][1].v, y[i + 1][2].v, wrt[i][nd[i]].v, wnp[i][nd[i]]);
                    } else {
                        m[i + 1] = +wm[i][nd[i]];
                        for (int c = 0; c < 3; ++c) {
                            y[i + 1][c] = +wy[i][nd[i]][c];
                            dydt[i + 1][c] = +wdy[i][nd[i]][c];
                        }
                        count[i + 1] = wcn[i][nd[i]];
                        rhot[i + 1] = +wrt[i][nd[i]];
                    }
                    if (pc[i]) { phase[i + 1] = wnp[i][nd[i]]; } else { phase[i + 1] = phase[i]; }
                    h[i + 1] = +wh[i][nd[i]];
                    status[i + 1] = wst[i][nd[i]];
                    pM[i + 1] = wgM[i][nd[i]].v;
                    pP[i + 1] = wgy[i][nd[i]][1].v;
                    pT[i + 1] = wgy[i][nd[i]][2].v;
                    if (fw) { gM[i + 1] = +m[i + 1]; } else { gM[i + 1] = Mtot - m[i + 1]; }
                    for (int c = 0; c < 3; ++c) { gy[i + 1][c] = +y[i + 1][c]; }
                    grho[i + 1] = +rhot[i + 1];
                    gx[i + 1] = +rhot[i + 1];
                }
            }
        }
        if (fl[i]) { n = i + 1; break; }
    }
    const bool failed = (n > 0 && fl[n - 1]);
    if (failed) {
        for (int k = 0; k < 4; ++k) {
            out[k] = T(NAN);
            ctl[k] = T(NAN);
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
        for (int k = 3; k >= 0; --k) { adj(out[k]) = T(NAN); }
    } else {
        adj(out[3]) = +y[n][2];
        adj(out[2]) = +y[n][1];
        adj(out[1]) = +y[n][0];
        adj(out[0]) = +m[n];
    }
    for (int i = n - 1; i >= 0; --i) {
        if (!eok[i]) {
            if (retry[i]) {
                adj(grho[i + 1]) = +grho[i];
                for (int c = 2; c >= 0; --c) { adj(gy[i + 1][c]) = +gy[i][c]; }
                adj(gM[i + 1]) = +gM[i];
                adj(rhot[i + 1]) = +rhot[i];
                adj(gx[i + 1]) = +egx[i];
                for (int c = 2; c >= 0; --c) {
                    adj(dydt[i + 1][c]) = +dydt[i][c];
                    adj(y[i + 1][c]) = +y[i][c];
                }
                adj(m[i + 1]) = +m[i];
                adj(h[i + 1]) = T(h[i].v / T(2));
            }
        } else {
            if (!npb0[i]) {
                if (!fl[i]) {
                    adj(gx[i + 1]) = +rhot[i + 1];
                    adj(grho[i + 1]) = +rhot[i + 1];
                    for (int c = 2; c >= 0; --c) { adj(gy[i + 1][c]) = +y[i + 1][c]; }
                    if (fw) { adj(gM[i + 1]) = +m[i + 1]; } else { adj(gM[i + 1]) = Mtot - m[i + 1]; }
                    adj(h[i + 1]) = +wh[i][nd[i]];
                    if (xb[i]) {
                        eos_density_adj(y[i + 1][1], y[i + 1][2], wrt[i][nd[i]], wnp[i][nd[i]], rhot[i + 1]);
                        for (int c = 2; c >= 0; --c) {
                            adj(dydt[i + 1][c]) = +ndb[i][nbn[i]][c];
                            adj(y[i + 1][c]) = +nyb[i][nbn[i]][c];
                        }
                        adj(m[i + 1]) = xmb[i] + ns[i][nbn[i]] * xhc[i];
                        for (int k = nbn[i] - 1; k >= 0; --k) {
                            adj(ngs[i][k + 1]) = xcP[i] * (nyb[i][k + 1][1] / T(1E10)) + xcT[i] * nyb[i][k + 1][2]
                                                 + xcTT[i] * nyb[i][k + 1][2] * nyb[i][k + 1][2] + xc0[i];
                            rkf45_step_adj(xmb[i], nsh[i][k + 1], wgy[i][nd[i]], xkb[i], Mtot, ngb[i][k], dir, phase[i],
                                           nyb[i][k + 1], neb[i][k + 1], ndb[i][k + 1], ngb[i][k + 1]);
                            adj(nsh[i][k + 1]) = ns[i][k + 1] * xhc[i];
                            adj(ns[i][k + 1]) = aad::min(aad::max(ns[i][k] - ngs[i][k] / nsl[i][k], T(0)), T(1));
                            adj(nsl[i][k]) = xhc[i] * (xcP[i] * (ndb[i][k][1] / T(1E10))
                                                       + (xcT[i] + (T(2) * xcTT[i]) * nyb[i][k][2]) * ndb[i][k][2]);
                        }
                        adj(ngs[i][0]) = xcP[i] * (nyb[i][0][1] / T(1E10)) + xcT[i] * nyb[i][0][2]
                                         + xcTT[i] * nyb[i][0][2] * nyb[i][0][2] + xc0[i];
                        rkf45_step_adj(xmb[i], nsh[i][0], wgy[i][nd[i]], xkb[i], Mtot, xgb2[i], dir, phase[i], nyb[i][0],
                                       neb[i][0], ndb[i][0], ngb[i][0]);
                        adj(nsh[i][0]) = ns[i][0] * xhc[i];
                        adj(ns[i][0]) = xg0[i] / (xg0[i] - xg1[i]);
                    } else {
                        adj(rhot[i + 1]) = +wrt[i][nd[i]];
                        for (int c = 2; c >= 0; --c) {
                            adj(dydt[i + 1][c]) = +wdy[i][nd[i]][c];
                            adj(y[i + 1][c]) = +wy[i][nd[i]][c];
                        }
                        adj(m[i + 1]) = +wm[i][nd[i]];
                    }
                    if (cs[i]) {
                        adj(xg1[i]) = xcP[i] * (xye[i][1] / T(1E10)) + xcT[i] * xye[i][2] + xcTT[i] * xye[i][2] * xye[i][2]
                                      + xc0[i];
                        rkf45_step_adj(xmb[i], xhc[i], wgy[i][nd[i]], xkb[i], Mtot, xgb1[i], dir, phase[i], xye[i],
                                       xee[i], xde[i], xgb2[i]);
                        if (xfin[i]) { adj(xgb1[i]) = +xrb[i]; } else { adj(xgb1[i]) = +xgb0[i]; }
                        hydro_rhs_adj(xmb[i], wgy[i][nd[i]], Mtot, xgb0[i], dir, phase[i], xkb[i], xrb[i]);
                        adj(xgb0[i]) = +wgr[i][nd[i]];
                        adj(xg0[i]) = xcP[i] * (wgy[i][nd[i]][1] / T(1E10)) + xcT[i] * wgy[i][nd[i]][2]
                                      + xcTT[i] * wgy[i][nd[i]][2] * wgy[i][nd[i]][2] + xc0[i];
                        adj(xhc[i]) = wm[i][nd[i]] - xmb[i];
                        if (fw) { adj(xmb[i]) = +wgM[i][nd[i]]; } else { adj(xmb[i]) = Mtot - wgM[i][nd[i]]; }
                    }
                }
                if (bg[i]) {
                    for (int j = nd[i] - 1; j >= 0; --j) {
                        if (!fh[i][j]) {
                            if (acc[i][j]) {
                                if (!npb[i][j]) {
                                    eos_density_adj(wy[i][j + 1][1], wy[i][j + 1][2], wrt[i][j], wnp[i][j + 1], wrt[i][j + 1]);
                                }
                            } else {
                                adj(wrt[i][j + 1]) = +wrt[i][j];
                            }
                            if (!g1ok[i][j]) {
                                for (int c = 2; c >= 0; --c) { adj(wy[i][j + 1][c]) = +by[i][j][c]; }
                                adj(wm[i][j + 1]) = +bm[i][j];
                                for (int c = 2; c >= 0; --c) { adj(wdy[i][j + 1][c]) = +wdy[i][j][c]; }
                                adj(wgx[i][j + 1]) = +cgx[i][j];
                            } else {
                                if (acc[i][j]) {
                                    for (int c = 2; c >= 0; --c) { adj(wy[i][j + 1][c]) = +fy1[i][j][c]; }
                                    adj(wm[i][j + 1]) = ft0[i][j] + wh[i][j + 1];
                                } else {
                                    for (int c = 2; c >= 0; --c) { adj(wy[i][j + 1][c]) = +by[i][j][c]; }
                                    adj(wm[i][j + 1]) = +bm[i][j];
                                }
                                for (int c = 2; c >= 0; --c) { adj(wdy[i][j + 1][c]) = +fd1[i][j][c]; }
                                rkf45_step_adj(ft0[i][j], wh[i][j + 1], by[i][j], fk1[i][j], Mtot, cgx[i][j], dir, phase[i],
                                               fy1[i][j], fe[i][j], fd1[i][j], wgx[i][j + 1]);
                            }
                            if (finr[i][j]) { adj(cgx[i][j]) = +fr[i][j]; } else { adj(cgx[i][j]) = +bgx[i][j]; }
                            hydro_rhs_adj(ft0[i][j], by[i][j], Mtot, bgx[i][j], dir, phase[i], fk1[i][j], fr[i][j]);
                            adj(ft0[i][j]) = +bm[i][j];
                        }
                        if (br[i][j]) {
                            adj(wgr[i][j + 1]) = +wgr[i][j];
                            for (int c = 2; c >= 0; --c) { adj(wgy[i][j + 1][c]) = +wgy[i][j][c]; }
                            adj(wgM[i][j + 1]) = +wgM[i][j];
                            if (fw) { adj(bm[i][j]) = +wgM[i][j]; } else { adj(bm[i][j]) = Mtot - wgM[i][j]; }
                            for (int c = 2; c >= 0; --c) { adj(by[i][j][c]) = +wgy[i][j][c]; }
                            adj(bgx[i][j]) = +wgr[i][j];
                        } else {
                            adj(bgx[i][j]) = +wgx[i][j];
                            for (int c = 2; c >= 0; --c) { adj(by[i][j][c]) = +wy[i][j][c]; }
                            adj(bm[i][j]) = +wm[i][j];
                            adj(wgr[i][j + 1]) = +wrt[i][j];
                            for (int c = 2; c >= 0; --c) { adj(wgy[i][j + 1][c]) = +wy[i][j][c]; }
                            if (fw) { adj(wgM[i][j + 1]) = +wm[i][j]; } else { adj(wgM[i][j + 1]) = Mtot - wm[i][j]; }
                        }
                        if (bh[i][j]) { adj(wh[i][j + 1]) = wh[i][j] / T(2); } else { adj(wh[i][j + 1]) = +wh[i][j]; }
                    }
                }
                adj(wgr[i][0]) = +grho[i];
                for (int c = 2; c >= 0; --c) { adj(wgy[i][0][c]) = +gy[i][c]; }
                adj(wgM[i][0]) = +gM[i];
                adj(wgx[i][0]) = +egx[i];
                if (bg[i]) { adj(wh[i][0]) = T(dmv[i]); } else { adj(wh[i][0]) = T(ehn[i]); }
                eos_density_adj(wy[i][0][1], wy[i][0][2], rhot[i], wnp[i][0], wrt[i][0]);
            }
            for (int c = 2; c >= 0; --c) {
                adj(wdy[i][0][c]) = +ed[i][c];
                adj(wy[i][0][c]) = +ey[i][c];
            }
            adj(wm[i][0]) = +etn[i];
        }
        evolve_step_adj(m[i], y[i], h[i], m_end, dydt[i], ru[i], gx[i], Mtot, ode_tol, dir, phase[i], ey[i], ed[i], etn[i],
                        ehn[i], est[i], egx[i]);
    }
    for (int c = 2; c >= 0; --c) { adj(dydt[0][c]) = T(0); }
    adj(grho[0]) = +rho0;
    for (int c = 2; c >= 0; --c) { adj(gy[0][c]) = +y0[c]; }
    if (fw) { adj(gM[0]) = +m0; } else { adj(gM[0]) = Mtot - m0; }
    adj(gx[0]) = +rho0;
    adj(rhot[0]) = +rho0;
    adj(h[0]) = +h0;
    for (int c = 2; c >= 0; --c) { adj(y[0][c]) = +y0[c]; }
    adj(m[0]) = +m0;
}
