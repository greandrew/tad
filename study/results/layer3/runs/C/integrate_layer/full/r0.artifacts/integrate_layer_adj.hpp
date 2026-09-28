// src/adjoint/integrate_layer_adj.hpp — adjoint of src/forward/tierC/integrate_layer.hpp::integrate_layer (derived via
// derive-adjoint). Host only (AAD_HOST, registry profile = "host"): the layer loop and the phase-boundary halving loop have
// no cap (R5 host-only form, std::deque storage, executed counts recorded); the boundary Newton loop is bounded (cap
// nb_max = 8, count recorded in nb[i]). m0, y0[0..2], h0, rho0, m_end and Mtot are differentiated inputs (y0 a pure-input
// array, never assigned); P_stop and ode_tol are R7 constants (plain T), dir, layer and phase0 R7 control integers, all in
// their forward positions. out[0..3] are pure output slots, each written once on every path; ctl[0..3] are the
// non-differentiated outputs (§4, R7): plain T, set from .v as the forward sets them, no reverse statement.
// SSA. Outer iteration i (i = 0 … n - 1) reads the loop state m, y, h, rt (rhot), gx, dy (dydt), gM, gy, grho (gr) at index
// i and writes it at index i + 1 on every completed path (value copies +x where the forward leaves a variable alone);
// pM/pP/pT (only feed ctl), the phase ph and count cn are plain per-index values (R7). evolve_step's outputs are
// ge/ye/de/te[i], the accepted-step versions ma/ha/ya/da[i], the density after it ra[i]. The halving do-while is
// flattened into slots w: instance i uses slots w0[i] … w0[i] + nw[i] (state wh, wm, wy, wx, wgM, wgy, wgr, wr, wd, plain
// wpM/wpP/wpT, control wst/wnp/wcn); do-iteration w reads slot w and writes slot w + 1, with fx/fy/fm (gx, y, m after
// the restore/keep arms), ft (t0), fr/fk (hydro_rhs), fxb (gx after the finiteness test), fy1/fd1/fe (rkf45_step).
// The crossing step is mb, hc, g0, gb0, rb/kb, gb1, gb2/yc/dc/ec, g1 per i, the Newton iterates s, sh, gn/yb/db/eb, gs,
// sl per i and k. Mid-body break/continue are the recorded bools bok, brt, bnp, bgo (outer) and bhl, bso, bnf, bwk
// (do-iteration) with the remainder in the corresponding arm (R4). Composite calls (§4): evolve_step, hydro_rhs,
// rkf45_step, eos_density on values in the forward sweep with plain-T value views of array arguments (R7, forward sweep
// only, no mirror; rkf45_step_adj precedent), their _adj on the ad<T> objects at the mirrored positions; rkf45_hnew and
// magrathea_find_phase run on values only (step control and phase ids, R7), never differentiated, so they have no mirror.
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
    // TBR: hmax R7 constant (plain T); bd recorded once (R4); m[i] (stmts 1, 67, 71, 76, 86) stored per iteration (R5, std::deque); y[i][j] (stmts 2, 68, 72, 77, 87) stored per iteration (R5); h[i] (stmts 3, 75, 79, 85) stored per iteration (R5); rt[i] (stmts 4, 70, 74, 80, 88) stored per iteration (R5); gx[i] (stmts 5, 84, 89) stored per iteration (R5); gM[i] (stmts 6, 81, 91) stored per iteration (R5); gy[i][j] (stmts 7, 82, 92) stored per iteration (R5); gr[i] (stmts 8, 83, 93) stored per iteration (R5); dy[i][j] (stmts 9, 69, 73, 78, 90) stored per iteration (R5); pM[i] plain-T per iteration (R7), feeds ctl only; pP[i] plain-T per iteration (R7), feeds ctl only; pT[i] plain-T per iteration (R7), feeds ctl only; ph[i] control integer per iteration (R7); cn[i] control integer per iteration (R7); ru[i] control integer per iteration (R7); n recorded (R5); y_v[j] plain-T value view (R7), forward sweep only; dy_v[j] plain-T value view (R7), forward sweep only; ye_v[j] plain-T value view (R7), forward sweep only; de_v[j] plain-T value view (R7), forward sweep only; te_v plain-T value view (R7), forward sweep only; ge[i] (stmt 10) stored per iteration, value recomputed identically by evolve_step_adj; ye[i][j] (stmt 10) stored per iteration, recomputed identically by evolve_step_adj; de[i][j] (stmt 10) stored per iteration, recomputed identically by evolve_step_adj; te[i] (stmt 10) stored per iteration, recomputed identically by evolve_step_adj; hn[i] plain-T per iteration (R7), not differentiated; st[i] control integer per iteration (R7); bok[i] recorded per iteration (R4); brt[i] recorded per iteration (R4); bnp[i] recorded per iteration (R4); bpc[i] recorded per iteration (R4); bdm[i] recorded per iteration (R4); bgo[i] recorded per iteration (R4); bcr[i] recorded per iteration (R4); bbr[i] recorded per iteration (R4); bfb[i] recorded per iteration (R4); ma[i] (stmt 11) stored per iteration (R5); ha[i] (stmt 12) stored per iteration (R5); ya[i][j] (stmt 13) stored per iteration (R5); da[i][j] (stmt 14) stored per iteration (R5); ra[i] (stmt 15) stored per iteration, recomputed identically by eos_density_adj; ca[i] control integer per iteration (R7); np[i] control integer per iteration (R7); dmv[i] plain-T per iteration (R7); w0[i] recorded slot offset per iteration (R5); nw[i] recorded do-while count per iteration (R5); cP[i] plain-T per iteration (R7); cT[i] plain-T per iteration (R7); cTT[i] plain-T per iteration (R7); c0[i] plain-T per iteration (R7); q control integer, forward sweep only (R7); line1 control bool, forward sweep only (R7); mb[i] (stmt 50) stored per iteration (R5); hc[i] (stmt 51) stored per iteration (R5); g0[i] (stmt 52) stored per iteration (R5); gb0[i] (stmt 53) stored per iteration (R5); rb[i] (stmt 54) stored per iteration, recomputed identically by hydro_rhs_adj; kb[i][j] (stmt 54) stored per iteration, recomputed identically by hydro_rhs_adj; gb1[i] (stmt 55) stored per iteration (R5); gb2[i] (stmt 56) stored per iteration, recomputed identically by rkf45_step_adj; yc[i][j] (stmt 56) stored per iteration, recomputed identically by rkf45_step_adj; dc[i][j] (stmt 56) stored per iteration, recomputed identically by rkf45_step_adj; ec[i][j] plain-T per iteration (R7), not differentiated; g1[i] (stmt 57) stored per iteration (R5); gy_v[j] plain-T value view (R7), forward sweep only; kb_v[j] plain-T value view (R7), forward sweep only; yc_v[j] plain-T value view (R7), forward sweep only; dc_v[j] plain-T value view (R7), forward sweep only; s[i][k] (stmts 58, 63) stored per Newton iteration (R5 bounded, cap nb_max); sh[i][k] (stmts 59, 64) stored per Newton iteration (R5); gn[i][k] (stmts 60, 65) stored per Newton iteration, recomputed identically by rkf45_step_adj; yb[i][k][j] (stmts 60, 65) stored per Newton iteration, recomputed identically by rkf45_step_adj; db[i][k][j] (stmts 60, 65) stored per Newton iteration, recomputed identically by rkf45_step_adj; eb[i][k][j] plain-T per Newton iteration (R7), not differentiated; gs[i][k] (stmts 61, 66) stored per Newton iteration (R5); sl[i][k] (stmt 62) stored per Newton iteration (R5); nb[i] recorded Newton count per iteration (R5); size plain T, forward sweep only (R7); yb_v[k][j] plain-T value view (R7), forward sweep only; db_v[k][j] plain-T value view (R7), forward sweep only; wh[w] (stmts 16, 25) stored per slot (R5, std::deque); wm[w] (stmts 17, 43, 47) stored per slot (R5); wy[w][j] (stmts 18, 44, 48) stored per slot (R5); wx[w] (stmts 19, 41, 45) stored per slot (R5); wgM[w] (stmts 20, 29, 32) stored per slot (R5); wgy[w][j] (stmts 21, 30, 33) stored per slot (R5); wgr[w] (stmts 22, 31, 34) stored per slot (R5); wr[w] (stmts 23, 49) stored per slot (R5); wd[w][j] (stmts 24, 42, 46) stored per slot (R5); wpM[w] plain-T per slot (R7); wpP[w] plain-T per slot (R7); wpT[w] plain-T per slot (R7); wst[w] control integer per slot (R7); wnp[w] control integer per slot (R7); wcn[w] control integer per slot (R7); bh[w] recorded per do-iteration (R4); brs[w] recorded per do-iteration (R4); bhl[w] recorded per do-iteration (R4); bfr[w] recorded per do-iteration (R4); bfk[w] recorded per do-iteration (R4); bfy[w] recorded per do-iteration (R4); brj[w] recorded per do-iteration (R4); bso[w] recorded per do-iteration (R4); bnf[w] recorded per do-iteration (R4); bwk[w] recorded per do-iteration (R4); fcn[w] control integer per do-iteration (R7); fx[w] (stmts 26, 35) stored per do-iteration (R5); fy[w][j] (stmts 27, 36) stored per do-iteration (R5); fm[w] (stmts 28, 37) stored per do-iteration (R5); ft[w] (stmt 38) stored per do-iteration (R5); fr[w] (stmt 39) stored per do-iteration, recomputed identically by hydro_rhs_adj; fk[w][j] (stmt 39) stored per do-iteration, recomputed identically by hydro_rhs_adj; fxb[w] (stmt 40) stored per do-iteration (R5); fy1[w][j] (stmt 41) stored per do-iteration, recomputed identically by rkf45_step_adj; fd1[w][j] (stmt 41) stored per do-iteration, recomputed identically by rkf45_step_adj; fe[w][j] plain-T per do-iteration (R7), not differentiated; fy_v[j] plain-T value view (R7), forward sweep only; fk_v[j] plain-T value view (R7), forward sweep only; fy1_v[j] plain-T value view (R7), forward sweep only; fd1_v[j] plain-T value view (R7), forward sweep only; yv[j] plain-T value view (R7), forward sweep only; bfail recorded once (R4); out[j] pure output slots (stmts 94, 95), written once, never read, no snapshot; ctl[j] non-differentiated outputs (R7), no reverse statement; no external state updated in place, no snapshot
    // ARGS: m0 private; y0 private; h0 private; rho0 private; m_end private; Mtot private; out private
    // ---- forward sweep ----
    constexpr double ME = 5.9722E27;   // Earth mass, g
    constexpr int ok = 0;              // GSL_SUCCESS
    constexpr int failure = 1;         // GSL_FAILURE
    constexpr int badfunc = 2;         // GSL_EBADFUNC
    constexpr int nb_max = 8;          // cap on the Newton iterations of the boundary solve
    constexpr double g_rel = 1e-13;    // boundary solve: |g| below this fraction of its terms' size
    // outer loop state, index i = 0 … n
    std::deque<aad::ad<T>> m(1);
    std::deque<aad::ad<T>[3]> y(1);
    std::deque<aad::ad<T>> h(1);
    std::deque<aad::ad<T>> rt(1);
    std::deque<aad::ad<T>> gx(1);
    std::deque<aad::ad<T>[3]> dy(1);
    std::deque<aad::ad<T>> gM(1);
    std::deque<aad::ad<T>[3]> gy(1);
    std::deque<aad::ad<T>> gr(1);
    std::deque<T> pM(1);
    std::deque<T> pP(1);
    std::deque<T> pT(1);
    std::deque<int> ph(1);
    std::deque<int> cn(1);
    // per outer iteration i
    std::deque<int> ru;
    std::deque<aad::ad<T>> ge;
    std::deque<aad::ad<T>[3]> ye;
    std::deque<aad::ad<T>[3]> de;
    std::deque<aad::ad<T>> te;
    std::deque<T> hn;
    std::deque<int> st;
    std::deque<bool> bok;
    std::deque<bool> brt;
    std::deque<bool> bnp;
    std::deque<bool> bpc;
    std::deque<bool> bdm;
    std::deque<bool> bgo;
    std::deque<bool> bcr;
    std::deque<bool> bbr;
    std::deque<bool> bfb;
    std::deque<aad::ad<T>> ma;
    std::deque<aad::ad<T>> ha;
    std::deque<aad::ad<T>[3]> ya;
    std::deque<aad::ad<T>[3]> da;
    std::deque<aad::ad<T>> ra;
    std::deque<int> ca;
    std::deque<int> np;
    std::deque<T> dmv;
    std::deque<int> w0;
    std::deque<int> nw;
    std::deque<T> cP;
    std::deque<T> cT;
    std::deque<T> cTT;
    std::deque<T> c0;
    std::deque<aad::ad<T>> mb;
    std::deque<aad::ad<T>> hc;
    std::deque<aad::ad<T>> g0;
    std::deque<aad::ad<T>> gb0;
    std::deque<aad::ad<T>> rb;
    std::deque<aad::ad<T>[3]> kb;
    std::deque<aad::ad<T>> gb1;
    std::deque<aad::ad<T>> gb2;
    std::deque<aad::ad<T>[3]> yc;
    std::deque<aad::ad<T>[3]> dc;
    std::deque<T[3]> ec;
    std::deque<aad::ad<T>> g1;
    std::deque<aad::ad<T>[nb_max + 1]> s;
    std::deque<aad::ad<T>[nb_max + 1]> sh;
    std::deque<aad::ad<T>[nb_max + 1]> gn;
    std::deque<aad::ad<T>[nb_max + 1][3]> yb;
    std::deque<aad::ad<T>[nb_max + 1][3]> db;
    std::deque<T[nb_max + 1][3]> eb;
    std::deque<aad::ad<T>[nb_max + 1]> gs;
    std::deque<aad::ad<T>[nb_max]> sl;
    std::deque<int> nb;
    // halving do-while slots, index w
    std::deque<aad::ad<T>> wh;
    std::deque<aad::ad<T>> wm;
    std::deque<aad::ad<T>[3]> wy;
    std::deque<aad::ad<T>> wx;
    std::deque<aad::ad<T>> wgM;
    std::deque<aad::ad<T>[3]> wgy;
    std::deque<aad::ad<T>> wgr;
    std::deque<aad::ad<T>> wr;
    std::deque<aad::ad<T>[3]> wd;
    std::deque<T> wpM;
    std::deque<T> wpP;
    std::deque<T> wpT;
    std::deque<int> wst;
    std::deque<int> wnp;
    std::deque<int> wcn;
    // per do-iteration w
    std::deque<bool> bh;
    std::deque<bool> brs;
    std::deque<bool> bhl;
    std::deque<bool> bfr;
    std::deque<bool> bfk;
    std::deque<bool> bfy;
    std::deque<bool> brj;
    std::deque<bool> bso;
    std::deque<bool> bnf;
    std::deque<bool> bwk;
    std::deque<int> fcn;
    std::deque<aad::ad<T>> fx;
    std::deque<aad::ad<T>[3]> fy;
    std::deque<aad::ad<T>> fm;
    std::deque<aad::ad<T>> ft;
    std::deque<aad::ad<T>> fr;
    std::deque<aad::ad<T>[3]> fk;
    std::deque<aad::ad<T>> fxb;
    std::deque<aad::ad<T>[3]> fy1;
    std::deque<aad::ad<T>[3]> fd1;
    std::deque<T[3]> fe;
    int n = 0;
    const T hmax = T(ME) * ode_tol;
    const bool bd = (dir > 0);
    m[0] = +m0;
    for (int j = 0; j < 3; ++j) { y[0][j] = +y0[j]; }
    h[0] = +h0;
    rt[0] = +rho0;
    gx[0] = +rho0;
    ph[0] = phase0;
    if (bd) { gM[0] = +m0; } else { gM[0] = Mtot - m0; }
    for (int j = 0; j < 3; ++j) { gy[0][j] = +y0[j]; }
    gr[0] = +rho0;
    pM[0] = gM[0].v;
    pP[0] = y0[1].v;
    pT[0] = y0[2].v;
    cn[0] = 0;
    for (int j = 0; j < 3; ++j) { dy[0][j] = T(0); }
    for (int i = 0; ; ++i) {
        if (!(m[i].v < m_end.v && (bd ? (y[i][1].v > P_stop) : (y[i][1].v < P_stop)))) { n = i; break; }
        m.emplace_back();  y.emplace_back();  h.emplace_back();  rt.emplace_back();  gx.emplace_back();  dy.emplace_back();
        gM.emplace_back();  gy.emplace_back();  gr.emplace_back();  pM.emplace_back();  pP.emplace_back();  pT.emplace_back();
        ph.emplace_back();  cn.emplace_back();
        ru.emplace_back();  ge.emplace_back();  ye.emplace_back();  de.emplace_back();  te.emplace_back();  hn.emplace_back();
        st.emplace_back();  bok.emplace_back();  brt.emplace_back();  bnp.emplace_back();  bpc.emplace_back();
        bdm.emplace_back();  bgo.emplace_back();  bcr.emplace_back();  bbr.emplace_back();  bfb.emplace_back();
        ma.emplace_back();  ha.emplace_back();  ya.emplace_back();  da.emplace_back();  ra.emplace_back();  ca.emplace_back();
        np.emplace_back();  dmv.emplace_back();  w0.emplace_back();  nw.emplace_back();  cP.emplace_back();  cT.emplace_back();
        cTT.emplace_back();  c0.emplace_back();  mb.emplace_back();  hc.emplace_back();  g0.emplace_back();  gb0.emplace_back();
        rb.emplace_back();  kb.emplace_back();  gb1.emplace_back();  gb2.emplace_back();  yc.emplace_back();  dc.emplace_back();
        ec.emplace_back();  g1.emplace_back();  s.emplace_back();  sh.emplace_back();  gn.emplace_back();  yb.emplace_back();
        db.emplace_back();  eb.emplace_back();  gs.emplace_back();  sl.emplace_back();  nb.emplace_back();
        T y_v[3];
        T dy_v[3];
        T ye_v[3];
        T de_v[3];
        T te_v = T(0);
        for (int j = 0; j < 3; ++j) {
            y_v[j] = y[i][j].v;
            dy_v[j] = dy[i][j].v;
        }
        ru[i] = (cn[i] > 0) ? 1 : 0;
        ge[i] = evolve_step(m[i].v, y_v, h[i].v, m_end.v, dy_v, ru[i], gx[i].v, Mtot.v, ode_tol, dir, ph[i], ye_v, de_v,
                            te_v, hn[i], st[i]);
        for (int j = 0; j < 3; ++j) {
            ye[i][j] = ye_v[j];
            de[i][j] = de_v[j];
        }
        te[i] = te_v;
        bok[i] = (st[i] == ok);
        if (bok[i]) {
            ma[i] = +te[i];
            ha[i] = T(hn[i]);
            for (int j = 0; j < 3; ++j) {
                ya[i][j] = +ye[i][j];
                da[i][j] = +de[i][j];
            }
            ca[i] = 1;
            np[i] = magrathea_find_phase(layer, ya[i][1].v, ya[i][2].v);
            bnp[i] = (np[i] >= 0);
            if (bnp[i]) {
                ra[i] = eos_density(ya[i][1].v, ya[i][2].v, rt[i].v, np[i]);
                bpc[i] = (np[i] != ph[i]);
                if (bpc[i]) {
                    dmv[i] = bd ? (ma[i].v - gM[i].v) : (gM[i].v - Mtot.v + ma[i].v);
                    bdm[i] = (dmv[i] > hmax);
                    w0[i] = int(wh.size());
                    wh.emplace_back();  wm.emplace_back();  wy.emplace_back();  wx.emplace_back();  wgM.emplace_back();
                    wgy.emplace_back();  wgr.emplace_back();  wr.emplace_back();  wd.emplace_back();  wpM.emplace_back();
                    wpP.emplace_back();  wpT.emplace_back();  wst.emplace_back();  wnp.emplace_back();  wcn.emplace_back();
                    bh.emplace_back();  brs.emplace_back();  bhl.emplace_back();  bfr.emplace_back();  bfk.emplace_back();
                    bfy.emplace_back();  brj.emplace_back();  bso.emplace_back();  bnf.emplace_back();  bwk.emplace_back();
                    fcn.emplace_back();  fx.emplace_back();  fy.emplace_back();  fm.emplace_back();  ft.emplace_back();
                    fr.emplace_back();  fk.emplace_back();  fxb.emplace_back();  fy1.emplace_back();  fd1.emplace_back();
                    fe.emplace_back();
                    if (bdm[i]) { wh[w0[i]] = T(dmv[i]); } else { wh[w0[i]] = +ha[i]; }
                    wm[w0[i]] = +ma[i];
                    for (int j = 0; j < 3; ++j) { wy[w0[i]][j] = +ya[i][j]; }
                    wx[w0[i]] = +ge[i];
                    wgM[w0[i]] = +gM[i];
                    for (int j = 0; j < 3; ++j) { wgy[w0[i]][j] = +gy[i][j]; }
                    wgr[w0[i]] = +gr[i];
                    wr[w0[i]] = +ra[i];
                    for (int j = 0; j < 3; ++j) { wd[w0[i]][j] = +da[i][j]; }
                    wpM[w0[i]] = pM[i];
                    wpP[w0[i]] = pP[i];
                    wpT[w0[i]] = pT[i];
                    wst[w0[i]] = st[i];
                    wnp[w0[i]] = np[i];
                    wcn[w0[i]] = ca[i];
                    if (bdm[i]) {
                        for (int w = w0[i]; ; ++w) {
                            wh.emplace_back();  wm.emplace_back();  wy.emplace_back();  wx.emplace_back();  wgM.emplace_back();
                            wgy.emplace_back();  wgr.emplace_back();  wr.emplace_back();  wd.emplace_back();  wpM.emplace_back();
                            wpP.emplace_back();  wpT.emplace_back();  wst.emplace_back();  wnp.emplace_back();  wcn.emplace_back();
                            bh.emplace_back();  brs.emplace_back();  bhl.emplace_back();  bfr.emplace_back();  bfk.emplace_back();
                            bfy.emplace_back();  brj.emplace_back();  bso.emplace_back();  bnf.emplace_back();  bwk.emplace_back();
                            fcn.emplace_back();  fx.emplace_back();  fy.emplace_back();  fm.emplace_back();  ft.emplace_back();
                            fr.emplace_back();  fk.emplace_back();  fxb.emplace_back();  fy1.emplace_back();  fd1.emplace_back();
                            fe.emplace_back();
                            bh[w] = (wh[w].v > hmax || wst[w] == failure);
                            if (bh[w]) { wh[w + 1] = wh[w] / T(2); } else { wh[w + 1] = +wh[w]; }
                            brs[w] = (wnp[w] != ph[i] || wst[w] == failure);
                            if (brs[w]) {
                                fcn[w] = 0;
                                fx[w] = +wgr[w];
                                for (int j = 0; j < 3; ++j) { fy[w][j] = +wgy[w][j]; }
                                if (bd) { fm[w] = +wgM[w]; } else { fm[w] = Mtot - wgM[w]; }
                                wpM[w + 1] = wpM[w];
                                wpP[w + 1] = wpP[w];
                                wpT[w + 1] = wpT[w];
                                wgM[w + 1] = +wgM[w];
                                for (int j = 0; j < 3; ++j) { wgy[w + 1][j] = +wgy[w][j]; }
                                wgr[w + 1] = +wgr[w];
                            } else {
                                wpM[w + 1] = wgM[w].v;
                                wpP[w + 1] = wgy[w][1].v;
                                wpT[w + 1] = wgy[w][2].v;
                                if (bd) { wgM[w + 1] = +wm[w]; } else { wgM[w + 1] = Mtot - wm[w]; }
                                for (int j = 0; j < 3; ++j) { wgy[w + 1][j] = +wy[w][j]; }
                                wgr[w + 1] = +wr[w];
                                fcn[w] = wcn[w];
                                fx[w] = +wx[w];
                                for (int j = 0; j < 3; ++j) { fy[w][j] = +wy[w][j]; }
                                fm[w] = +wm[w];
                            }
                            bhl[w] = (wh[w + 1].v < hmax / T(10));
                            if (!bhl[w]) {
                                // evolve_apply_fixed_step(m, h) with the old phase
                                T fy_v[3];
                                T fk_v[3];
                                ft[w] = +fm[w];
                                for (int j = 0; j < 3; ++j) { fy_v[j] = fy[w][j].v; }
                                fr[w] = hydro_rhs(ft[w].v, fy_v, Mtot.v, fx[w].v, dir, ph[i], fk_v);
                                for (int j = 0; j < 3; ++j) { fk[w][j] = fk_v[j]; }
                                bfr[w] = magrathea_finite(fr[w].v);
                                if (bfr[w]) { fxb[w] = +fr[w]; } else { fxb[w] = +fx[w]; }
                                bfk[w] = (magrathea_finite(fr[w].v) && magrathea_finite(fk[w][0].v)
                                          && magrathea_finite(fk[w][1].v) && (dir > 0 || magrathea_finite(fk[w][2].v)));
                                if (bfk[w]) {
                                    T fy1_v[3];
                                    T fd1_v[3];
                                    wx[w + 1] = rkf45_step(ft[w].v, wh[w + 1].v, fy_v, fk_v, Mtot.v, fxb[w].v, dir, ph[i],
                                                           fy1_v, fe[w], fd1_v);
                                    for (int j = 0; j < 3; ++j) {
                                        fy1[w][j] = fy1_v[j];
                                        fd1[w][j] = fd1_v[j];
                                    }
                                    const T yv[3] = {fy1[w][0].v, fy1[w][1].v, fy1[w][2].v};
                                    for (int j = 0; j < 3; ++j) { wd[w + 1][j] = +fd1[w][j]; }
                                    bfy[w] = (magrathea_finite(fy1[w][0].v) && magrathea_finite(fy1[w][1].v)
                                              && magrathea_finite(fy1[w][2].v) && magrathea_finite(fd1[w][0].v)
                                              && magrathea_finite(fd1[w][1].v) && (dir > 0 || magrathea_finite(fd1[w][2].v)));
                                    if (bfy[w]) {
                                        brj[w] = (rkf45_hnew(wh[w + 1].v, yv, fe[w], ode_tol) < wh[w + 1].v);
                                        if (brj[w]) {
                                            wst[w + 1] = failure;
                                            wcn[w + 1] = fcn[w];
                                            wm[w + 1] = +fm[w];
                                            for (int j = 0; j < 3; ++j) { wy[w + 1][j] = +fy[w][j]; }
                                        } else {
                                            wst[w + 1] = ok;
                                            wcn[w + 1] = fcn[w] + 1;
                                            wm[w + 1] = ft[w] + wh[w + 1];
                                            for (int j = 0; j < 3; ++j) { wy[w + 1][j] = +fy1[w][j]; }
                                        }
                                    } else {
                                        wst[w + 1] = badfunc;
                                        wcn[w + 1] = fcn[w];
                                        wm[w + 1] = +fm[w];
                                        for (int j = 0; j < 3; ++j) { wy[w + 1][j] = +fy[w][j]; }
                                    }
                                } else {
                                    wst[w + 1] = badfunc;
                                    wx[w + 1] = +fxb[w];
                                    for (int j = 0; j < 3; ++j) { wd[w + 1][j] = +wd[w][j]; }
                                    wcn[w + 1] = fcn[w];
                                    wm[w + 1] = +fm[w];
                                    for (int j = 0; j < 3; ++j) { wy[w + 1][j] = +fy[w][j]; }
                                }
                                bso[w] = (wst[w + 1] == ok);
                                if (bso[w]) {
                                    wnp[w + 1] = magrathea_find_phase(layer, wy[w + 1][1].v, wy[w + 1][2].v);
                                    bnf[w] = (wnp[w + 1] < 0);
                                    if (!bnf[w]) {
                                        wr[w + 1] = eos_density(wy[w + 1][1].v, wy[w + 1][2].v, wr[w].v, wnp[w + 1]);
                                    }
                                } else {
                                    wnp[w + 1] = wnp[w];
                                    wr[w + 1] = +wr[w];
                                }
                            }
                            bwk[w] = !bhl[w] && !(bso[w] && bnf[w]);
                            if (!(bwk[w] && wh[w + 1].v > hmax)) { nw[i] = w - w0[i] + 1; break; }
                        }
                    } else {
                        nw[i] = 0;
                    }
                    bgo[i] = !bdm[i] || bwk[w0[i] + nw[i] - 1];
                    if (bgo[i]) {
                        const int wf = w0[i] + nw[i];
                        bcr[i] = (wst[wf] == ok && wnp[wf] != ph[i]);
                        if (bcr[i]) {
                            // the crossing step from the last grid point, cut at the phase boundary
                            const int q = (ph[i] > wnp[wf]) ? ph[i] : wnp[wf];
                            if (layer == 0) {
                                const bool line1 = T(12.8) * (wgy[wf][1].v / T(1E10)) + T(2424)
                                                   >= T(13.7) * (wgy[wf][1].v / T(1E10)) + T(2328);
                                cP[i] = line1 ? T(-12.8) : T(-13.7);
                                cT[i] = T(1);
                                cTT[i] = T(0);
                                c0[i] = line1 ? T(-2424) : T(-2328);
                            } else if (q == 6) {
                                cP[i] = T(1);
                                cT[i] = T(-7E-3);
                                cTT[i] = T(0);
                                c0[i] = T(-112.5);
                            } else if (q == 5) {
                                cP[i] = T(1);
                                cT[i] = T(2.12E-4);
                                cTT[i] = T(3.49E-7);
                                c0[i] = T(-24.3);
                            } else if (q == 4) {
                                cP[i] = T(1);
                                cT[i] = T(-6.05E-3);
                                cTT[i] = T(0);
                                c0[i] = T(-8.69);
                            } else {
                                cP[i] = T(1);
                                cT[i] = T(-2.76E-3);
                                cTT[i] = T(0);
                                c0[i] = T(-9.45);
                            }
                            T gy_v[3];
                            T kb_v[3];
                            T yc_v[3];
                            T dc_v[3];
                            if (bd) { mb[i] = +wgM[wf]; } else { mb[i] = Mtot - wgM[wf]; }
                            hc[i] = wm[wf] - mb[i];
                            g0[i] = cP[i] * (wgy[wf][1] / T(1E10)) + cT[i] * wgy[wf][2] + cTT[i] * wgy[wf][2] * wgy[wf][2] + c0[i];
                            gb0[i] = +wgr[wf];
                            for (int j = 0; j < 3; ++j) { gy_v[j] = wgy[wf][j].v; }
                            rb[i] = hydro_rhs(mb[i].v, gy_v, Mtot.v, gb0[i].v, dir, ph[i], kb_v);
                            for (int j = 0; j < 3; ++j) { kb[i][j] = kb_v[j]; }
                            bfb[i] = magrathea_finite(rb[i].v);
                            if (bfb[i]) { gb1[i] = +rb[i]; } else { gb1[i] = +gb0[i]; }
                            gb2[i] = rkf45_step(mb[i].v, hc[i].v, gy_v, kb_v, Mtot.v, gb1[i].v, dir, ph[i], yc_v, ec[i], dc_v);
                            for (int j = 0; j < 3; ++j) {
                                yc[i][j] = yc_v[j];
                                dc[i][j] = dc_v[j];
                            }
                            g1[i] = cP[i] * (yc[i][1] / T(1E10)) + cT[i] * yc[i][2] + cTT[i] * yc[i][2] * yc[i][2] + c0[i];
                            bbr[i] = magrathea_finite(g1[i].v)
                                     && ((g0[i].v < T(0) && g1[i].v > T(0)) || (g0[i].v > T(0) && g1[i].v < T(0)));
                            if (bbr[i]) {
                                T yb_v[nb_max + 1][3];
                                T db_v[nb_max + 1][3];
                                s[i][0] = g0[i] / (g0[i] - g1[i]);
                                sh[i][0] = s[i][0] * hc[i];
                                gn[i][0] = rkf45_step(mb[i].v, sh[i][0].v, gy_v, kb_v, Mtot.v, gb2[i].v, dir, ph[i], yb_v[0],
                                                      eb[i][0], db_v[0]);
                                for (int j = 0; j < 3; ++j) {
                                    yb[i][0][j] = yb_v[0][j];
                                    db[i][0][j] = db_v[0][j];
                                }
                                gs[i][0] = cP[i] * (yb[i][0][1] / T(1E10)) + cT[i] * yb[i][0][2]
                                           + cTT[i] * yb[i][0][2] * yb[i][0][2] + c0[i];
                                nb[i] = nb_max;
                                for (int k = 0; k < nb_max; ++k) {
                                    const T size = aad::abs(cP[i] * (yb[i][k][1].v / T(1E10))) + aad::abs(cT[i] * yb[i][k][2].v)
                                                   + aad::abs(cTT[i] * yb[i][k][2].v * yb[i][k][2].v) + aad::abs(c0[i]);
                                    if (!(aad::abs(gs[i][k].v) > T(g_rel) * size)) { nb[i] = k; break; }
                                    sl[i][k] = hc[i] * (cP[i] * (db[i][k][1] / T(1E10))
                                                        + (cT[i] + T(2) * cTT[i] * yb[i][k][2]) * db[i][k][2]);
                                    s[i][k + 1] = aad::min(aad::max(s[i][k] - gs[i][k] / sl[i][k], T(0)), T(1));
                                    sh[i][k + 1] = s[i][k + 1] * hc[i];
                                    gn[i][k + 1] = rkf45_step(mb[i].v, sh[i][k + 1].v, gy_v, kb_v, Mtot.v, gn[i][k].v, dir, ph[i],
                                                              yb_v[k + 1], eb[i][k + 1], db_v[k + 1]);
                                    for (int j = 0; j < 3; ++j) {
                                        yb[i][k + 1][j] = yb_v[k + 1][j];
                                        db[i][k + 1][j] = db_v[k + 1][j];
                                    }
                                    gs[i][k + 1] = cP[i] * (yb[i][k + 1][1] / T(1E10)) + cT[i] * yb[i][k + 1][2]
                                                   + cTT[i] * yb[i][k + 1][2] * yb[i][k + 1][2] + c0[i];
                                }
                                m[i + 1] = mb[i] + s[i][nb[i]] * hc[i];
                                for (int j = 0; j < 3; ++j) {
                                    y[i + 1][j] = +yb[i][nb[i]][j];
                                    dy[i + 1][j] = +db[i][nb[i]][j];
                                }
                                cn[i + 1] = 1;
                                rt[i + 1] = eos_density(y[i + 1][1].v, y[i + 1][2].v, wr[wf].v, wnp[wf]);
                            } else {
                                m[i + 1] = +wm[wf];
                                for (int j = 0; j < 3; ++j) {
                                    y[i + 1][j] = +wy[wf][j];
                                    dy[i + 1][j] = +wd[wf][j];
                                }
                                cn[i + 1] = wcn[wf];
                                rt[i + 1] = +wr[wf];
                            }
                        } else {
                            m[i + 1] = +wm[wf];
                            for (int j = 0; j < 3; ++j) {
                                y[i + 1][j] = +wy[wf][j];
                                dy[i + 1][j] = +wd[wf][j];
                            }
                            cn[i + 1] = wcn[wf];
                            rt[i + 1] = +wr[wf];
                        }
                        h[i + 1] = +wh[wf];
                        ph[i + 1] = wnp[wf];
                        pM[i + 1] = wgM[wf].v;
                        pP[i + 1] = wgy[wf][1].v;
                        pT[i + 1] = wgy[wf][2].v;
                    }
                } else {
                    m[i + 1] = +ma[i];
                    for (int j = 0; j < 3; ++j) {
                        y[i + 1][j] = +ya[i][j];
                        dy[i + 1][j] = +da[i][j];
                    }
                    h[i + 1] = +ha[i];
                    rt[i + 1] = +ra[i];
                    cn[i + 1] = ca[i];
                    ph[i + 1] = ph[i];
                    pM[i + 1] = gM[i].v;
                    pP[i + 1] = gy[i][1].v;
                    pT[i + 1] = gy[i][2].v;
                    bgo[i] = true;
                }
                if (bgo[i]) {
                    // new grid point
                    if (bd) { gM[i + 1] = +m[i + 1]; } else { gM[i + 1] = Mtot - m[i + 1]; }
                    for (int j = 0; j < 3; ++j) { gy[i + 1][j] = +y[i + 1][j]; }
                    gr[i + 1] = +rt[i + 1];
                    gx[i + 1] = +rt[i + 1];
                }
            } else {
                bgo[i] = false;
            }
        } else {
            brt[i] = (st[i] == badfunc && h[i].v / T(ME) > T(1E-13));
            if (brt[i]) {
                h[i + 1] = T(h[i].v / T(2));
                cn[i + 1] = 0;
                m[i + 1] = +m[i];
                for (int j = 0; j < 3; ++j) { y[i + 1][j] = +y[i][j]; }
                rt[i + 1] = +rt[i];
                gx[i + 1] = +ge[i];
                for (int j = 0; j < 3; ++j) { dy[i + 1][j] = +dy[i][j]; }
                gM[i + 1] = +gM[i];
                for (int j = 0; j < 3; ++j) { gy[i + 1][j] = +gy[i][j]; }
                gr[i + 1] = +gr[i];
                pM[i + 1] = pM[i];
                pP[i + 1] = pP[i];
                pT[i + 1] = pT[i];
                ph[i + 1] = ph[i];
            }
            bgo[i] = brt[i];
        }
        if (!bgo[i]) { n = i + 1; break; }
    }
    const bool bfail = (n > 0 && !bgo[n - 1]);
    if (bfail) {
        for (int j = 0; j < 4; ++j) {
            out[j] = T(NAN);
            ctl[j] = T(NAN);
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
    if (bfail) {
        for (int j = 3; j >= 0; --j) { adj(out[j]) = T(NAN); }
    } else {
        adj(out[3]) = +y[n][2];
        adj(out[2]) = +y[n][1];
        adj(out[1]) = +y[n][0];
        adj(out[0]) = +m[n];
    }
    for (int i = n - 1; i >= 0; --i) {
        if (bok[i]) {
            if (bnp[i]) {
                if (bgo[i]) {
                    adj(gx[i + 1]) = +rt[i + 1];
                    adj(gr[i + 1]) = +rt[i + 1];
                    for (int j = 2; j >= 0; --j) { adj(gy[i + 1][j]) = +y[i + 1][j]; }
                    if (bd) { adj(gM[i + 1]) = +m[i + 1]; } else { adj(gM[i + 1]) = Mtot - m[i + 1]; }
                }
                if (bpc[i]) {
                    if (bgo[i]) {
                        const int wf = w0[i] + nw[i];
                        adj(h[i + 1]) = +wh[wf];
                        if (bcr[i]) {
                            if (bbr[i]) {
                                eos_density_adj(y[i + 1][1], y[i + 1][2], wr[wf], wnp[wf], rt[i + 1]);
                                for (int j = 2; j >= 0; --j) {
                                    adj(dy[i + 1][j]) = +db[i][nb[i]][j];
                                    adj(y[i + 1][j]) = +yb[i][nb[i]][j];
                                }
                                adj(m[i + 1]) = mb[i] + s[i][nb[i]] * hc[i];
                                for (int k = nb[i] - 1; k >= 0; --k) {
                                    adj(gs[i][k + 1]) = cP[i] * (yb[i][k + 1][1] / T(1E10)) + cT[i] * yb[i][k + 1][2]
                                                        + cTT[i] * yb[i][k + 1][2] * yb[i][k + 1][2] + c0[i];
                                    rkf45_step_adj(mb[i], sh[i][k + 1], wgy[wf], kb[i], Mtot, gn[i][k], dir, ph[i], yb[i][k + 1],
                                                   eb[i][k + 1], db[i][k + 1], gn[i][k + 1]);
                                    adj(sh[i][k + 1]) = s[i][k + 1] * hc[i];
                                    adj(s[i][k + 1]) = aad::min(aad::max(s[i][k] - gs[i][k] / sl[i][k], T(0)), T(1));
                                    adj(sl[i][k]) = hc[i] * (cP[i] * (db[i][k][1] / T(1E10))
                                                             + (cT[i] + T(2) * cTT[i] * yb[i][k][2]) * db[i][k][2]);
                                }
                                adj(gs[i][0]) = cP[i] * (yb[i][0][1] / T(1E10)) + cT[i] * yb[i][0][2]
                                                + cTT[i] * yb[i][0][2] * yb[i][0][2] + c0[i];
                                rkf45_step_adj(mb[i], sh[i][0], wgy[wf], kb[i], Mtot, gb2[i], dir, ph[i], yb[i][0], eb[i][0],
                                               db[i][0], gn[i][0]);
                                adj(sh[i][0]) = s[i][0] * hc[i];
                                adj(s[i][0]) = g0[i] / (g0[i] - g1[i]);
                            } else {
                                adj(rt[i + 1]) = +wr[wf];
                                for (int j = 2; j >= 0; --j) {
                                    adj(dy[i + 1][j]) = +wd[wf][j];
                                    adj(y[i + 1][j]) = +wy[wf][j];
                                }
                                adj(m[i + 1]) = +wm[wf];
                            }
                            adj(g1[i]) = cP[i] * (yc[i][1] / T(1E10)) + cT[i] * yc[i][2] + cTT[i] * yc[i][2] * yc[i][2] + c0[i];
                            rkf45_step_adj(mb[i], hc[i], wgy[wf], kb[i], Mtot, gb1[i], dir, ph[i], yc[i], ec[i], dc[i], gb2[i]);
                            if (bfb[i]) { adj(gb1[i]) = +rb[i]; } else { adj(gb1[i]) = +gb0[i]; }
                            hydro_rhs_adj(mb[i], wgy[wf], Mtot, gb0[i], dir, ph[i], kb[i], rb[i]);
                            adj(gb0[i]) = +wgr[wf];
                            adj(g0[i]) = cP[i] * (wgy[wf][1] / T(1E10)) + cT[i] * wgy[wf][2] + cTT[i] * wgy[wf][2] * wgy[wf][2]
                                         + c0[i];
                            adj(hc[i]) = wm[wf] - mb[i];
                            if (bd) { adj(mb[i]) = +wgM[wf]; } else { adj(mb[i]) = Mtot - wgM[wf]; }
                        } else {
                            adj(rt[i + 1]) = +wr[wf];
                            for (int j = 2; j >= 0; --j) {
                                adj(dy[i + 1][j]) = +wd[wf][j];
                                adj(y[i + 1][j]) = +wy[wf][j];
                            }
                            adj(m[i + 1]) = +wm[wf];
                        }
                    }
                    if (bdm[i]) {
                        for (int w = w0[i] + nw[i] - 1; w >= w0[i]; --w) {
                            if (!bhl[w]) {
                                if (bso[w]) {
                                    if (!bnf[w]) { eos_density_adj(wy[w + 1][1], wy[w + 1][2], wr[w], wnp[w + 1], wr[w + 1]); }
                                } else {
                                    adj(wr[w + 1]) = +wr[w];
                                }
                                if (bfk[w]) {
                                    if (bfy[w]) {
                                        if (brj[w]) {
                                            for (int j = 2; j >= 0; --j) { adj(wy[w + 1][j]) = +fy[w][j]; }
                                            adj(wm[w + 1]) = +fm[w];
                                        } else {
                                            for (int j = 2; j >= 0; --j) { adj(wy[w + 1][j]) = +fy1[w][j]; }
                                            adj(wm[w + 1]) = ft[w] + wh[w + 1];
                                        }
                                    } else {
                                        for (int j = 2; j >= 0; --j) { adj(wy[w + 1][j]) = +fy[w][j]; }
                                        adj(wm[w + 1]) = +fm[w];
                                    }
                                    for (int j = 2; j >= 0; --j) { adj(wd[w + 1][j]) = +fd1[w][j]; }
                                    rkf45_step_adj(ft[w], wh[w + 1], fy[w], fk[w], Mtot, fxb[w], dir, ph[i], fy1[w], fe[w], fd1[w],
                                                   wx[w + 1]);
                                } else {
                                    for (int j = 2; j >= 0; --j) { adj(wy[w + 1][j]) = +fy[w][j]; }
                                    adj(wm[w + 1]) = +fm[w];
                                    for (int j = 2; j >= 0; --j) { adj(wd[w + 1][j]) = +wd[w][j]; }
                                    adj(wx[w + 1]) = +fxb[w];
                                }
                                if (bfr[w]) { adj(fxb[w]) = +fr[w]; } else { adj(fxb[w]) = +fx[w]; }
                                hydro_rhs_adj(ft[w], fy[w], Mtot, fx[w], dir, ph[i], fk[w], fr[w]);
                                adj(ft[w]) = +fm[w];
                            }
                            if (brs[w]) {
                                adj(wgr[w + 1]) = +wgr[w];
                                for (int j = 2; j >= 0; --j) { adj(wgy[w + 1][j]) = +wgy[w][j]; }
                                adj(wgM[w + 1]) = +wgM[w];
                                if (bd) { adj(fm[w]) = +wgM[w]; } else { adj(fm[w]) = Mtot - wgM[w]; }
                                for (int j = 2; j >= 0; --j) { adj(fy[w][j]) = +wgy[w][j]; }
                                adj(fx[w]) = +wgr[w];
                            } else {
                                adj(fm[w]) = +wm[w];
                                for (int j = 2; j >= 0; --j) { adj(fy[w][j]) = +wy[w][j]; }
                                adj(fx[w]) = +wx[w];
                                adj(wgr[w + 1]) = +wr[w];
                                for (int j = 2; j >= 0; --j) { adj(wgy[w + 1][j]) = +wy[w][j]; }
                                if (bd) { adj(wgM[w + 1]) = +wm[w]; } else { adj(wgM[w + 1]) = Mtot - wm[w]; }
                            }
                            if (bh[w]) { adj(wh[w + 1]) = wh[w] / T(2); } else { adj(wh[w + 1]) = +wh[w]; }
                        }
                    }
                    for (int j = 2; j >= 0; --j) { adj(wd[w0[i]][j]) = +da[i][j]; }
                    adj(wr[w0[i]]) = +ra[i];
                    adj(wgr[w0[i]]) = +gr[i];
                    for (int j = 2; j >= 0; --j) { adj(wgy[w0[i]][j]) = +gy[i][j]; }
                    adj(wgM[w0[i]]) = +gM[i];
                    adj(wx[w0[i]]) = +ge[i];
                    for (int j = 2; j >= 0; --j) { adj(wy[w0[i]][j]) = +ya[i][j]; }
                    adj(wm[w0[i]]) = +ma[i];
                    if (bdm[i]) { adj(wh[w0[i]]) = T(dmv[i]); } else { adj(wh[w0[i]]) = +ha[i]; }
                } else {
                    adj(rt[i + 1]) = +ra[i];
                    adj(h[i + 1]) = +ha[i];
                    for (int j = 2; j >= 0; --j) {
                        adj(dy[i + 1][j]) = +da[i][j];
                        adj(y[i + 1][j]) = +ya[i][j];
                    }
                    adj(m[i + 1]) = +ma[i];
                }
                eos_density_adj(ya[i][1], ya[i][2], rt[i], np[i], ra[i]);
            }
            for (int j = 2; j >= 0; --j) {
                adj(da[i][j]) = +de[i][j];
                adj(ya[i][j]) = +ye[i][j];
            }
            adj(ha[i]) = T(hn[i]);
            adj(ma[i]) = +te[i];
        } else {
            if (brt[i]) {
                adj(gr[i + 1]) = +gr[i];
                for (int j = 2; j >= 0; --j) { adj(gy[i + 1][j]) = +gy[i][j]; }
                adj(gM[i + 1]) = +gM[i];
                for (int j = 2; j >= 0; --j) { adj(dy[i + 1][j]) = +dy[i][j]; }
                adj(gx[i + 1]) = +ge[i];
                adj(rt[i + 1]) = +rt[i];
                for (int j = 2; j >= 0; --j) { adj(y[i + 1][j]) = +y[i][j]; }
                adj(m[i + 1]) = +m[i];
                adj(h[i + 1]) = T(h[i].v / T(2));
            }
        }
        evolve_step_adj(m[i], y[i], h[i], m_end, dy[i], ru[i], gx[i], Mtot, ode_tol, dir, ph[i], ye[i], de[i], te[i], hn[i],
                        st[i], ge[i]);
    }
    for (int j = 2; j >= 0; --j) { adj(dy[0][j]) = T(0); }
    adj(gr[0]) = +rho0;
    for (int j = 2; j >= 0; --j) { adj(gy[0][j]) = +y0[j]; }
    if (bd) { adj(gM[0]) = +m0; } else { adj(gM[0]) = Mtot - m0; }
    adj(gx[0]) = +rho0;
    adj(rt[0]) = +rho0;
    adj(h[0]) = +h0;
    for (int j = 2; j >= 0; --j) { adj(y[0][j]) = +y0[j]; }
    adj(m[0]) = +m0;
}
