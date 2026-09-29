// src/adjoint/integrate_layer_adj.hpp — adjoint of src/forward/tierC/integrate_layer.hpp::integrate_layer (derived via
// derive-adjoint). Host only (AAD_HOST, registry profile = "host"): the layer loop and the phase-boundary halving loop have
// no cap (R5 host-only form, std::deque storage, executed counts recorded in n and nd[k]); the boundary Newton loop is
// bounded (cap nb_max = 8, count recorded in nN[k]). m0, y0[0..2], h0, rho0, m_end and Mtot are differentiated inputs (y0
// a pure-input array, never assigned); P_stop and ode_tol are R7 constants (plain T), dir, layer, phase0 R7 control
// integers, all in their forward positions. out[0..3] are pure output slots (§4), written once on each exit path; ctl[0..3]
// is the non-differentiated output (§4, R7): plain T&, set from .v, no reverse statement.
// SSA: every loop-carried variable of the forward (m, y, h, rhot, gx, gM, gy, grho, dydt, and the plain pM, pP, pT, count,
// phase, status, new_phase) is versioned per outer iteration k (s* = state at the top of iteration k) and, inside the
// phase-boundary loop, per inner iteration j (w*[k][j]; w*[k][0] is the state after the accepted evolve step). Where two
// arms of a branch leave a variable in different versions, both arms assign the next version (value copies +x, R8).
// SSA key (statement numbers used on the TBR line):
//  1 hmax (plain)   2 in = (dir > 0) recorded   3-13 initial state: sm[0], sy[0][i], sh[0], srt[0], sgx[0], sgM[0] (in: +m0
//    | Mtot - m0), sgy[0][i], sgr[0], spM/spP/spT[0] (plain), sd[0][i] = T(0), scnt[0], ph[0] (plain)
// layer loop k (host-only): 14 run test on sm[k].v, sy[k][1].v (exit: n = k)   15 reuse[k]
//  16 eg[k] = evolve_step(sm[k], sy[k], sh[k], m_end, sd[k], reuse[k], sgx[k], Mtot, ...) with ey[k][i], ed[k][i], et[k];
//     ehn[k], est[k] plain   17 ok1[k] = (est[k] == ok)
//  ok1 arm: 18 wm[k][0] = +et[k]  19 hA[k] = T(ehn[k])  20 wy[k][0][i] = +ey[k][i]  21 wd[k][0][i] = +ed[k][i]
//     22 merge copies wgx[k][0] = +eg[k], wgM[k][0], wgy[k][0][i], wgr[k][0] from s*[k] (plain wcnt, wpM.., wst)
//     23 wnp[k][0] = find_phase (plain), bp0[k] recorded   24 !bp0: wrt[k][0] = eos_density(wy[k][0][1], wy[k][0][2],
//     srt[k], wnp[k][0])   25 cross[k] recorded; cross: sdm[k] (plain), big[k] = (sdm[k] > hmax) | big[k] = false
//     (the forward's `if (new_phase != phase) { if (dm > hmax) ... }` as one recorded big[k] = cross && dm > hmax)
//     phase-boundary loop j (host-only, big[k]; storage [k][j], executed count nd[k]): 26 dwh[k][0] = T(sdm[k])
//       27 bh[k][j]: dwh[k][j+1] = dwh[k][j] / T(2) | +dwh[k][j]
//       28 br[k][j]: restore rgx = +wgr, ry[i] = +wgy[i], rm = (in ? +wgM : Mtot - wgM); wgM/wgy/wgr[j+1] copies | grid
//          wgM[j+1] = (in ? +wm : Mtot - wm), wgy[j+1][i] = +wy[i], wgr[j+1] = +wrt; rgx = +wgx, ry[i] = +wy[i], rm = +wm
//       29 bf1[k][j] recorded   30 fr = hydro_rhs(rm, ry, Mtot, rgx, ...) with fk1[i]   31 bfr: fgx1 = +fr | +rgx
//       32 bb1: wgx[j+1] = +fgx1, wd[j+1][i] = +wd[j][i], wm[j+1] = +rm, wy[j+1][i] = +ry[i]
//          | 33 wgx[j+1] = rkf45_step(rm, dwh[j+1], ry, fk1, Mtot, fgx1, ...) with fy1[i], fe[i] (plain), fd1[i];
//            34 wd[j+1][i] = +fd1[i]; 35 bb2, bacc recorded; bacc: wm[j+1] = rm + dwh[j+1], wy[j+1][i] = +fy1[i] |
//            wm[j+1] = +rm, wy[j+1][i] = +ry[i]
//       36 stok: wnp[j+1] = find_phase, bf2; !bf2: wrt[j+1] = eos_density(wy[j+1][1], wy[j+1][2], wrt[j], wnp[j+1])
//          | wrt[j+1] = +wrt[j], bf2 = false   37 exit on bf1 || bf2 || !(dwh[j+1].v > hmax): nd[k] = j+1; after the
//          loop fdw[k] = big[k] && (bf1 || bf2 of iteration nd[k] - 1) recorded
//     (C = slot nd[k] of the w chain)  38 bc[k] recorded; bc: 39 cP..c0[k] plain  40 mb0 (in: +C.gM | Mtot - C.gM)
//       41 hc = C.m - mb0  42 g0  43 gb0 = +C.gr  44 rb = hydro_rhs(mb0, C.gy, Mtot, gb0, ...) with kb[i]
//       45 bfrb: gb1 = +rb | +gb0  46 gb2 = rkf45_step(mb0, hc, C.gy, kb, Mtot, gb1, ...) with ye[i], ee[i], de[i]
//       47 g1  48 bk recorded; bk: 49 s[0] = g0 / (g0 - g1)  50 shc[0] = s[0] * hc  51 gbn[0] = rkf45_step(mb0,
//       shc[0], C.gy, kb, Mtot, gb2, ...) with yb[0][i], eb[0][i], db[0][i]  52 gs[0]
//       53 Newton nb (bounded, exit test on .v first, nN[k] recorded): slope[nb]; s[nb+1] = min(max(s[nb] -
//          gs[nb] / slope[nb], 0), 1); shc[nb+1] = s[nb+1] * hc; gbn[nb+1] = rkf45_step(..., shc[nb+1], ..., gbn[nb], ...)
//          with yb/eb/db[nb+1]; gs[nb+1]
//     54 bx[k] = bc && bk: sm[k+1] = mb0 + s[nN] * hc, sy[k+1][i] = +yb[nN][i], sd[k+1][i] = +db[nN][i], srt[k+1] =
//        eos_density(sy[k+1][1], sy[k+1][2], C.rt, C.np) | sm/sy/sd/srt[k+1] = +C.m/+C.y/+C.d/+C.rt
//     55 new grid point: sh[k+1] = +dwh[k][nd] (big) | +hA[k]; sgM[k+1] (in: +sm[k+1] | Mtot - sm[k+1]); sgy[k+1][i] =
//        +sy[k+1][i]; sgr[k+1] = +srt[k+1]; sgx[k+1] = +srt[k+1] (plain spM.., ph[k+1] = C.np)
//  !ok1 arm: 56 retry[k] recorded; retry: sh[k+1] = T(sh[k].v / T(2)); sm/sy/sd/srt/sgM/sgy/sgr[k+1] copies of s*[k],
//     sgx[k+1] = +eg[k]
//  57 failure exit (ok1 ? bp0 || fdw : !retry): n = k+1, failed
// 58 failed: out[i] = T(NAN) | out[0] = +sm[n], out[1+i] = +sy[n][i]; ctl[] from .v
// The forward's mid-body exits (break / continue) are written as recorded branches with one exit test at the end of each
// loop body (bounded-loop form); `t0 = m` of the fixed step is the SSA rename rm[k][j]; `s * hc` passed to rkf45_step is
// the SSA local shc (the callee adjoint needs an lvalue). Composite calls (§4): the callees on values in the forward
// sweep with plain-T value views for their array arguments (rkf45_step_adj precedent), their adjoints on the ad<T>
// objects at the mirrored positions. rkf45_hnew and magrathea_find_phase run on values only (step control and phase ids
// are not differentiated): the step lengths set from them (T(ehn[k]), T(sdm[k]), T(sh[k].v / T(2))) are constants whose
// reverse statements consume the seed and push nothing.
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
    // TBR: hmax (stmt 1) plain R7, forward sweep only; in (stmt 2) recorded once (R4); sm[k], sy[k][i], sh[k], srt[k], sgx[k], sgM[k], sgy[k][i], sgr[k], sd[k][i] (stmts 3-12, 54-56) loop state stored per iteration (std::deque, R5); spM[k], spP[k], spT[k], scnt[k] (stmts 11, 13, 54-56) plain per-iteration state (R7), forward sweep only; ph[k] (stmts 13, 55-56) plain per-iteration phase id (R7), recorded for the callee adjoints; reuse[k] (stmt 15) recorded per iteration; eg[k], ey[k][i], ed[k][i], et[k] (stmt 16) stored per iteration, values recomputed identically by evolve_step_adj; ehn[k], est[k] (stmt 16) plain per-iteration storage (R7), rewritten identically by evolve_step_adj; ok1[k], bp0[k], cross[k], big[k], fdw[k], bc[k], bk[k], bx[k], retry[k] (stmts 17, 23, 25, 37, 38, 48, 54, 56) recorded per iteration (R4); hA[k] (stmt 19) stored per iteration; sdm[k] (stmt 25) plain per-iteration storage (R7); wm[k][j], wy[k][j][i], wd[k][j][i], wrt[k][j], wgx[k][j], wgM[k][j], wgy[k][j][i], wgr[k][j] (stmts 18-24, 28-36) stored per inner iteration (nested std::deque, R5); wpM[k][j], wpP[k][j], wpT[k][j], wcnt[k][j], wst[k][j] (stmts 22, 28-35) plain per-inner-iteration state (R7), forward sweep only; wnp[k][j] (stmts 23, 36) plain per-inner-iteration phase id (R7), recorded for eos_density_adj; dwh[k][j] (stmts 26-27) stored per inner iteration; rm[k][j], ry[k][j][i], rgx[k][j], fr[k][j], fk1[k][j][i], fgx1[k][j], fy1[k][j][i], fd1[k][j][i] (stmts 28-33) stored per inner iteration, callee values recomputed identically by hydro_rhs_adj / rkf45_step_adj; fe[k][j][i] (stmt 33) plain per-inner-iteration storage (R7), rewritten identically by rkf45_step_adj; bh[k][j], br[k][j], bf1[k][j], bfr[k][j], bb1[k][j], bb2[k][j], bacc[k][j], stok[k][j], bf2[k][j] (stmts 27-36) recorded per inner iteration (R4); rc (stmt 28) plain loop-body count (R7), forward sweep only; nd[k] (stmt 37) recorded (R5); cP[k], cT[k], cTT[k], c0[k] (stmt 39) plain per-iteration constants (R7); mb0[k], hc[k], g0[k], gb0[k], rb[k], kb[k][i], gb1[k], gb2[k], ye[k][i], de[k][i], g1[k] (stmts 40-47) stored per iteration, callee values recomputed identically; ee[k][i] (stmt 46) plain per-iteration storage (R7); bfrb[k] (stmt 45) recorded per iteration (R4); s[k][nb], shc[k][nb], gbn[k][nb], yb[k][nb][i], db[k][nb][i], gs[k][nb], slope[k][nb] (stmts 49-53) stored per Newton iteration (R5), callee values recomputed identically by rkf45_step_adj; eb[k][nb][i] (stmts 51, 53) plain per-Newton-iteration storage (R7); nN[k] (stmt 53) recorded (R5); q, line1, size, e_*/f_*/c_*/n_* value views (stmts 16-53) plain loop-body locals (R7), forward sweep only; n, failed (stmts 14, 57) recorded (R5)
    // ARGS: m0 private; y0 private; h0 private; rho0 private; m_end private; Mtot private; out private
    // ---- forward sweep ----
    constexpr double ME = 5.9722E27;
    constexpr int ok = 0;
    constexpr int failure = 1;
    constexpr int badfunc = 2;
    constexpr int nb_max = 8;
    constexpr double g_rel = 1e-13;
    std::deque<aad::ad<T>> sm(1);
    std::deque<aad::ad<T>[3]> sy(1);
    std::deque<aad::ad<T>> sh(1);
    std::deque<aad::ad<T>> srt(1);
    std::deque<aad::ad<T>> sgx(1);
    std::deque<aad::ad<T>> sgM(1);
    std::deque<aad::ad<T>[3]> sgy(1);
    std::deque<aad::ad<T>> sgr(1);
    std::deque<aad::ad<T>[3]> sd(1);
    std::deque<T> spM(1);
    std::deque<T> spP(1);
    std::deque<T> spT(1);
    std::deque<int> scnt(1);
    std::deque<int> ph(1);
    std::deque<int> reuse;
    std::deque<aad::ad<T>> eg;
    std::deque<aad::ad<T>[3]> ey;
    std::deque<aad::ad<T>[3]> ed;
    std::deque<aad::ad<T>> et;
    std::deque<T> ehn;
    std::deque<int> est;
    std::deque<bool> ok1;
    std::deque<bool> retry;
    std::deque<bool> bp0;
    std::deque<bool> cross;
    std::deque<bool> big;
    std::deque<bool> fdw;
    std::deque<bool> bc;
    std::deque<bool> bk;
    std::deque<bool> bx;
    std::deque<aad::ad<T>> hA;
    std::deque<T> sdm;
    std::deque<int> nd;
    std::deque<std::deque<aad::ad<T>>> wm;
    std::deque<std::deque<aad::ad<T>[3]>> wy;
    std::deque<std::deque<aad::ad<T>[3]>> wd;
    std::deque<std::deque<aad::ad<T>>> wrt;
    std::deque<std::deque<aad::ad<T>>> wgx;
    std::deque<std::deque<aad::ad<T>>> wgM;
    std::deque<std::deque<aad::ad<T>[3]>> wgy;
    std::deque<std::deque<aad::ad<T>>> wgr;
    std::deque<std::deque<T>> wpM;
    std::deque<std::deque<T>> wpP;
    std::deque<std::deque<T>> wpT;
    std::deque<std::deque<int>> wcnt;
    std::deque<std::deque<int>> wst;
    std::deque<std::deque<int>> wnp;
    std::deque<std::deque<aad::ad<T>>> dwh;
    std::deque<std::deque<aad::ad<T>>> rm;
    std::deque<std::deque<aad::ad<T>[3]>> ry;
    std::deque<std::deque<aad::ad<T>>> rgx;
    std::deque<std::deque<aad::ad<T>>> fr;
    std::deque<std::deque<aad::ad<T>[3]>> fk1;
    std::deque<std::deque<aad::ad<T>>> fgx1;
    std::deque<std::deque<aad::ad<T>[3]>> fy1;
    std::deque<std::deque<T[3]>> fe;
    std::deque<std::deque<aad::ad<T>[3]>> fd1;
    std::deque<std::deque<bool>> bh;
    std::deque<std::deque<bool>> br;
    std::deque<std::deque<bool>> bf1;
    std::deque<std::deque<bool>> bfr;
    std::deque<std::deque<bool>> bb1;
    std::deque<std::deque<bool>> bb2;
    std::deque<std::deque<bool>> bacc;
    std::deque<std::deque<bool>> stok;
    std::deque<std::deque<bool>> bf2;
    std::deque<T> cP;
    std::deque<T> cT;
    std::deque<T> cTT;
    std::deque<T> c0;
    std::deque<aad::ad<T>> mb0;
    std::deque<aad::ad<T>> hc;
    std::deque<aad::ad<T>> g0;
    std::deque<aad::ad<T>> gb0;
    std::deque<aad::ad<T>> rb;
    std::deque<aad::ad<T>[3]> kb;
    std::deque<bool> bfrb;
    std::deque<aad::ad<T>> gb1;
    std::deque<aad::ad<T>> gb2;
    std::deque<aad::ad<T>[3]> ye;
    std::deque<T[3]> ee;
    std::deque<aad::ad<T>[3]> de;
    std::deque<aad::ad<T>> g1;
    std::deque<aad::ad<T>[nb_max + 1]> s;
    std::deque<aad::ad<T>[nb_max + 1]> shc;
    std::deque<aad::ad<T>[nb_max + 1]> gbn;
    std::deque<aad::ad<T>[nb_max + 1][3]> yb;
    std::deque<T[nb_max + 1][3]> eb;
    std::deque<aad::ad<T>[nb_max + 1][3]> db;
    std::deque<aad::ad<T>[nb_max + 1]> gs;
    std::deque<aad::ad<T>[nb_max]> slope;
    std::deque<int> nN;
    int n = 0;
    bool failed = false;
    const T hmax = T(ME) * ode_tol;
    const bool in = (dir > 0);
    sm[0] = +m0;
    for (int i = 0; i < 3; ++i) { sy[0][i] = +y0[i]; }
    sh[0] = +h0;
    srt[0] = +rho0;
    sgx[0] = +rho0;
    if (in) { sgM[0] = +m0; } else { sgM[0] = Mtot - m0; }
    for (int i = 0; i < 3; ++i) { sgy[0][i] = +y0[i]; }
    sgr[0] = +rho0;
    spM[0] = sgM[0].v;
    spP[0] = y0[1].v;
    spT[0] = y0[2].v;
    for (int i = 0; i < 3; ++i) { sd[0][i] = T(0); }
    scnt[0] = 0;
    ph[0] = phase0;
    for (int k = 0; ; ++k) {
        if (!(sm[k].v < m_end.v && (in ? (sy[k][1].v > P_stop) : (sy[k][1].v < P_stop)))) { n = k; break; }
        reuse.emplace_back();  eg.emplace_back();  ey.emplace_back();  ed.emplace_back();  et.emplace_back();
        ehn.emplace_back();  est.emplace_back();  ok1.emplace_back();  retry.emplace_back();  bp0.emplace_back();
        cross.emplace_back();  big.emplace_back();  fdw.emplace_back();  bc.emplace_back();  bk.emplace_back();
        bx.emplace_back();  hA.emplace_back();  sdm.emplace_back();  nd.emplace_back();
        wm.emplace_back();  wy.emplace_back();  wd.emplace_back();  wrt.emplace_back();  wgx.emplace_back();
        wgM.emplace_back();  wgy.emplace_back();  wgr.emplace_back();  wpM.emplace_back();  wpP.emplace_back();
        wpT.emplace_back();  wcnt.emplace_back();  wst.emplace_back();  wnp.emplace_back();
        dwh.emplace_back();  rm.emplace_back();  ry.emplace_back();  rgx.emplace_back();  fr.emplace_back();
        fk1.emplace_back();  fgx1.emplace_back();  fy1.emplace_back();  fe.emplace_back();  fd1.emplace_back();
        bh.emplace_back();  br.emplace_back();  bf1.emplace_back();  bfr.emplace_back();  bb1.emplace_back();
        bb2.emplace_back();  bacc.emplace_back();  stok.emplace_back();  bf2.emplace_back();
        cP.emplace_back();  cT.emplace_back();  cTT.emplace_back();  c0.emplace_back();  mb0.emplace_back();
        hc.emplace_back();  g0.emplace_back();  gb0.emplace_back();  rb.emplace_back();  kb.emplace_back();
        bfrb.emplace_back();  gb1.emplace_back();  gb2.emplace_back();  ye.emplace_back();  ee.emplace_back();
        de.emplace_back();  g1.emplace_back();  s.emplace_back();  shc.emplace_back();  gbn.emplace_back();
        yb.emplace_back();  eb.emplace_back();  db.emplace_back();  gs.emplace_back();  slope.emplace_back();
        nN.emplace_back();
        sm.emplace_back();  sy.emplace_back();  sh.emplace_back();  srt.emplace_back();  sgx.emplace_back();
        sgM.emplace_back();  sgy.emplace_back();  sgr.emplace_back();  sd.emplace_back();  spM.emplace_back();
        spP.emplace_back();  spT.emplace_back();  scnt.emplace_back();  ph.emplace_back();
        reuse[k] = (scnt[k] > 0) ? 1 : 0;
        const T e_yv[3] = {sy[k][0].v, sy[k][1].v, sy[k][2].v};
        const T e_dv[3] = {sd[k][0].v, sd[k][1].v, sd[k][2].v};
        T e_y1v[3];
        T e_d1v[3];
        T e_tv;
        eg[k] = evolve_step(sm[k].v, e_yv, sh[k].v, m_end.v, e_dv, reuse[k], sgx[k].v, Mtot.v, ode_tol, dir, ph[k],
                            e_y1v, e_d1v, e_tv, ehn[k], est[k]);
        for (int i = 0; i < 3; ++i) { ey[k][i] = e_y1v[i]; }
        for (int i = 0; i < 3; ++i) { ed[k][i] = e_d1v[i]; }
        et[k] = e_tv;
        ok1[k] = (est[k] == ok);
        if (ok1[k]) {
            wm[k].emplace_back();  wy[k].emplace_back();  wd[k].emplace_back();  wrt[k].emplace_back();
            wgx[k].emplace_back();  wgM[k].emplace_back();  wgy[k].emplace_back();  wgr[k].emplace_back();
            wpM[k].emplace_back();  wpP[k].emplace_back();  wpT[k].emplace_back();  wcnt[k].emplace_back();
            wst[k].emplace_back();  wnp[k].emplace_back();
            wm[k][0] = +et[k];
            hA[k] = T(ehn[k]);
            for (int i = 0; i < 3; ++i) { wy[k][0][i] = +ey[k][i]; }
            for (int i = 0; i < 3; ++i) { wd[k][0][i] = +ed[k][i]; }
            wcnt[k][0] = 1;
            wgx[k][0] = +eg[k];
            wgM[k][0] = +sgM[k];
            for (int i = 0; i < 3; ++i) { wgy[k][0][i] = +sgy[k][i]; }
            wgr[k][0] = +sgr[k];
            wpM[k][0] = spM[k];
            wpP[k][0] = spP[k];
            wpT[k][0] = spT[k];
            wst[k][0] = est[k];
            wnp[k][0] = magrathea_find_phase(layer, wy[k][0][1].v, wy[k][0][2].v);
            bp0[k] = (wnp[k][0] < 0);
            if (!bp0[k]) {
                wrt[k][0] = eos_density(wy[k][0][1].v, wy[k][0][2].v, srt[k].v, wnp[k][0]);
                cross[k] = (wnp[k][0] != ph[k]);
                if (cross[k]) {
                    sdm[k] = in ? wm[k][0].v - wgM[k][0].v : wgM[k][0].v - Mtot.v + wm[k][0].v;
                    big[k] = (sdm[k] > hmax);
                } else {
                    big[k] = false;
                }
                nd[k] = 0;
                if (big[k]) {
                    dwh[k].emplace_back();
                    dwh[k][0] = T(sdm[k]);
                    for (int j = 0; ; ++j) {
                        dwh[k].emplace_back();  rm[k].emplace_back();  ry[k].emplace_back();  rgx[k].emplace_back();
                        fr[k].emplace_back();  fk1[k].emplace_back();  fgx1[k].emplace_back();  fy1[k].emplace_back();
                        fe[k].emplace_back();  fd1[k].emplace_back();  bh[k].emplace_back();  br[k].emplace_back();
                        bf1[k].emplace_back();  bfr[k].emplace_back();  bb1[k].emplace_back();  bb2[k].emplace_back();
                        bacc[k].emplace_back();  stok[k].emplace_back();  bf2[k].emplace_back();
                        wm[k].emplace_back();  wy[k].emplace_back();  wd[k].emplace_back();  wrt[k].emplace_back();
                        wgx[k].emplace_back();  wgM[k].emplace_back();  wgy[k].emplace_back();  wgr[k].emplace_back();
                        wpM[k].emplace_back();  wpP[k].emplace_back();  wpT[k].emplace_back();  wcnt[k].emplace_back();
                        wst[k].emplace_back();  wnp[k].emplace_back();
                        bh[k][j] = (dwh[k][j].v > hmax || wst[k][j] == failure);
                        if (bh[k][j]) { dwh[k][j + 1] = dwh[k][j] / T(2); } else { dwh[k][j + 1] = +dwh[k][j]; }
                        br[k][j] = (wnp[k][j] != ph[k] || wst[k][j] == failure);
                        int rc;
                        if (br[k][j]) {
                            rc = 0;
                            rgx[k][j] = +wgr[k][j];
                            for (int i = 0; i < 3; ++i) { ry[k][j][i] = +wgy[k][j][i]; }
                            if (in) { rm[k][j] = +wgM[k][j]; } else { rm[k][j] = Mtot - wgM[k][j]; }
                            wpM[k][j + 1] = wpM[k][j];
                            wpP[k][j + 1] = wpP[k][j];
                            wpT[k][j + 1] = wpT[k][j];
                            wgM[k][j + 1] = +wgM[k][j];
                            for (int i = 0; i < 3; ++i) { wgy[k][j + 1][i] = +wgy[k][j][i]; }
                            wgr[k][j + 1] = +wgr[k][j];
                        } else {
                            wpM[k][j + 1] = wgM[k][j].v;
                            wpP[k][j + 1] = wgy[k][j][1].v;
                            wpT[k][j + 1] = wgy[k][j][2].v;
                            if (in) { wgM[k][j + 1] = +wm[k][j]; } else { wgM[k][j + 1] = Mtot - wm[k][j]; }
                            for (int i = 0; i < 3; ++i) { wgy[k][j + 1][i] = +wy[k][j][i]; }
                            wgr[k][j + 1] = +wrt[k][j];
                            rc = wcnt[k][j];
                            rgx[k][j] = +wgx[k][j];
                            for (int i = 0; i < 3; ++i) { ry[k][j][i] = +wy[k][j][i]; }
                            rm[k][j] = +wm[k][j];
                        }
                        bf1[k][j] = (dwh[k][j + 1].v < hmax / T(10));
                        if (!bf1[k][j]) {
                            const T f_yv[3] = {ry[k][j][0].v, ry[k][j][1].v, ry[k][j][2].v};
                            T f_k1v[3];
                            fr[k][j] = hydro_rhs(rm[k][j].v, f_yv, Mtot.v, rgx[k][j].v, dir, ph[k], f_k1v);
                            for (int i = 0; i < 3; ++i) { fk1[k][j][i] = f_k1v[i]; }
                            bfr[k][j] = magrathea_finite(fr[k][j].v);
                            if (bfr[k][j]) { fgx1[k][j] = +fr[k][j]; } else { fgx1[k][j] = +rgx[k][j]; }
                            bb1[k][j] = !(bfr[k][j] && magrathea_finite(fk1[k][j][0].v) && magrathea_finite(fk1[k][j][1].v)
                                          && (dir > 0 || magrathea_finite(fk1[k][j][2].v)));
                            if (bb1[k][j]) {
                                wst[k][j + 1] = badfunc;
                                wgx[k][j + 1] = +fgx1[k][j];
                                for (int i = 0; i < 3; ++i) { wd[k][j + 1][i] = +wd[k][j][i]; }
                                wm[k][j + 1] = +rm[k][j];
                                for (int i = 0; i < 3; ++i) { wy[k][j + 1][i] = +ry[k][j][i]; }
                                wcnt[k][j + 1] = rc;
                            } else {
                                T f_y1v[3];
                                T f_d1v[3];
                                wgx[k][j + 1] = rkf45_step(rm[k][j].v, dwh[k][j + 1].v, f_yv, f_k1v, Mtot.v, fgx1[k][j].v,
                                                           dir, ph[k], f_y1v, fe[k][j], f_d1v);
                                for (int i = 0; i < 3; ++i) { fy1[k][j][i] = f_y1v[i]; }
                                for (int i = 0; i < 3; ++i) { fd1[k][j][i] = f_d1v[i]; }
                                for (int i = 0; i < 3; ++i) { wd[k][j + 1][i] = +fd1[k][j][i]; }
                                bb2[k][j] = !(magrathea_finite(fy1[k][j][0].v) && magrathea_finite(fy1[k][j][1].v)
                                              && magrathea_finite(fy1[k][j][2].v) && magrathea_finite(fd1[k][j][0].v)
                                              && magrathea_finite(fd1[k][j][1].v)
                                              && (dir > 0 || magrathea_finite(fd1[k][j][2].v)));
                                const T f_yn[3] = {fy1[k][j][0].v, fy1[k][j][1].v, fy1[k][j][2].v};
                                bacc[k][j] = (!bb2[k][j]
                                              && !(rkf45_hnew(dwh[k][j + 1].v, f_yn, fe[k][j], ode_tol) < dwh[k][j + 1].v));
                                wst[k][j + 1] = bb2[k][j] ? badfunc : (bacc[k][j] ? ok : failure);
                                if (bacc[k][j]) {
                                    wcnt[k][j + 1] = rc + 1;
                                    wm[k][j + 1] = rm[k][j] + dwh[k][j + 1];
                                    for (int i = 0; i < 3; ++i) { wy[k][j + 1][i] = +fy1[k][j][i]; }
                                } else {
                                    wcnt[k][j + 1] = rc;
                                    wm[k][j + 1] = +rm[k][j];
                                    for (int i = 0; i < 3; ++i) { wy[k][j + 1][i] = +ry[k][j][i]; }
                                }
                            }
                            stok[k][j] = (wst[k][j + 1] == ok);
                            if (stok[k][j]) {
                                wnp[k][j + 1] = magrathea_find_phase(layer, wy[k][j + 1][1].v, wy[k][j + 1][2].v);
                                bf2[k][j] = (wnp[k][j + 1] < 0);
                                if (!bf2[k][j]) {
                                    wrt[k][j + 1] = eos_density(wy[k][j + 1][1].v, wy[k][j + 1][2].v, wrt[k][j].v,
                                                                wnp[k][j + 1]);
                                }
                            } else {
                                wnp[k][j + 1] = wnp[k][j];
                                bf2[k][j] = false;
                                wrt[k][j + 1] = +wrt[k][j];
                            }
                        }
                        if (bf1[k][j] || bf2[k][j] || !(dwh[k][j + 1].v > hmax)) { nd[k] = j + 1; break; }
                    }
                }
                fdw[k] = (big[k] && (bf1[k][nd[k] - 1] || bf2[k][nd[k] - 1]));
                if (!fdw[k]) {
                    bc[k] = (cross[k] && wst[k][nd[k]] == ok && wnp[k][nd[k]] != ph[k]);
                    if (bc[k]) {
                        const int q = (ph[k] > wnp[k][nd[k]]) ? ph[k] : wnp[k][nd[k]];
                        if (layer == 0) {
                            const bool line1 = T(12.8) * (wgy[k][nd[k]][1].v / T(1E10)) + T(2424)
                                               >= T(13.7) * (wgy[k][nd[k]][1].v / T(1E10)) + T(2328);
                            cP[k] = line1 ? T(-12.8) : T(-13.7);
                            cT[k] = T(1);
                            cTT[k] = T(0);
                            c0[k] = line1 ? T(-2424) : T(-2328);
                        } else if (q == 6) {
                            cP[k] = T(1);
                            cT[k] = T(-7E-3);
                            cTT[k] = T(0);
                            c0[k] = T(-112.5);
                        } else if (q == 5) {
                            cP[k] = T(1);
                            cT[k] = T(2.12E-4);
                            cTT[k] = T(3.49E-7);
                            c0[k] = T(-24.3);
                        } else if (q == 4) {
                            cP[k] = T(1);
                            cT[k] = T(-6.05E-3);
                            cTT[k] = T(0);
                            c0[k] = T(-8.69);
                        } else {
                            cP[k] = T(1);
                            cT[k] = T(-2.76E-3);
                            cTT[k] = T(0);
                            c0[k] = T(-9.45);
                        }
                        if (in) { mb0[k] = +wgM[k][nd[k]]; } else { mb0[k] = Mtot - wgM[k][nd[k]]; }
                        hc[k] = wm[k][nd[k]] - mb0[k];
                        g0[k] = T(cP[k]) * (wgy[k][nd[k]][1] / T(1E10)) + T(cT[k]) * wgy[k][nd[k]][2]
                                + T(cTT[k]) * wgy[k][nd[k]][2] * wgy[k][nd[k]][2] + T(c0[k]);
                        gb0[k] = +wgr[k][nd[k]];
                        const T c_gyv[3] = {wgy[k][nd[k]][0].v, wgy[k][nd[k]][1].v, wgy[k][nd[k]][2].v};
                        T c_kbv[3];
                        rb[k] = hydro_rhs(mb0[k].v, c_gyv, Mtot.v, gb0[k].v, dir, ph[k], c_kbv);
                        for (int i = 0; i < 3; ++i) { kb[k][i] = c_kbv[i]; }
                        bfrb[k] = magrathea_finite(rb[k].v);
                        if (bfrb[k]) { gb1[k] = +rb[k]; } else { gb1[k] = +gb0[k]; }
                        T c_yev[3];
                        T c_dev[3];
                        gb2[k] = rkf45_step(mb0[k].v, hc[k].v, c_gyv, c_kbv, Mtot.v, gb1[k].v, dir, ph[k], c_yev, ee[k],
                                            c_dev);
                        for (int i = 0; i < 3; ++i) { ye[k][i] = c_yev[i]; }
                        for (int i = 0; i < 3; ++i) { de[k][i] = c_dev[i]; }
                        g1[k] = T(cP[k]) * (ye[k][1] / T(1E10)) + T(cT[k]) * ye[k][2]
                                + T(cTT[k]) * ye[k][2] * ye[k][2] + T(c0[k]);
                        bk[k] = (magrathea_finite(g1[k].v)
                                 && ((g0[k].v < T(0) && g1[k].v > T(0)) || (g0[k].v > T(0) && g1[k].v < T(0))));
                        if (bk[k]) {
                            s[k][0] = g0[k] / (g0[k] - g1[k]);
                            shc[k][0] = s[k][0] * hc[k];
                            T c_ybv[3];
                            T c_dbv[3];
                            gbn[k][0] = rkf45_step(mb0[k].v, shc[k][0].v, c_gyv, c_kbv, Mtot.v, gb2[k].v, dir, ph[k],
                                                   c_ybv, eb[k][0], c_dbv);
                            for (int i = 0; i < 3; ++i) { yb[k][0][i] = c_ybv[i]; }
                            for (int i = 0; i < 3; ++i) { db[k][0][i] = c_dbv[i]; }
                            gs[k][0] = T(cP[k]) * (yb[k][0][1] / T(1E10)) + T(cT[k]) * yb[k][0][2]
                                       + T(cTT[k]) * yb[k][0][2] * yb[k][0][2] + T(c0[k]);
                            nN[k] = nb_max;
                            for (int nb = 0; nb < nb_max; ++nb) {
                                const T size = aad::abs(T(cP[k]) * (yb[k][nb][1].v / T(1E10)))
                                               + aad::abs(T(cT[k]) * yb[k][nb][2].v)
                                               + aad::abs(T(cTT[k]) * yb[k][nb][2].v * yb[k][nb][2].v)
                                               + aad::abs(T(c0[k]));
                                if (!(aad::abs(gs[k][nb].v) > T(g_rel) * size)) { nN[k] = nb; break; }
                                slope[k][nb] = hc[k] * (T(cP[k]) * (db[k][nb][1] / T(1E10))
                                                        + (T(cT[k]) + T(2 * cTT[k]) * yb[k][nb][2]) * db[k][nb][2]);
                                s[k][nb + 1] = aad::min(aad::max(s[k][nb] - gs[k][nb] / slope[k][nb], T(0)), T(1));
                                shc[k][nb + 1] = s[k][nb + 1] * hc[k];
                                T n_ybv[3];
                                T n_dbv[3];
                                gbn[k][nb + 1] = rkf45_step(mb0[k].v, shc[k][nb + 1].v, c_gyv, c_kbv, Mtot.v,
                                                            gbn[k][nb].v, dir, ph[k], n_ybv, eb[k][nb + 1], n_dbv);
                                for (int i = 0; i < 3; ++i) { yb[k][nb + 1][i] = n_ybv[i]; }
                                for (int i = 0; i < 3; ++i) { db[k][nb + 1][i] = n_dbv[i]; }
                                gs[k][nb + 1] = T(cP[k]) * (yb[k][nb + 1][1] / T(1E10)) + T(cT[k]) * yb[k][nb + 1][2]
                                                + T(cTT[k]) * yb[k][nb + 1][2] * yb[k][nb + 1][2] + T(c0[k]);
                            }
                        }
                    }
                    bx[k] = (bc[k] && bk[k]);
                    if (bx[k]) {
                        sm[k + 1] = mb0[k] + s[k][nN[k]] * hc[k];
                        for (int i = 0; i < 3; ++i) { sy[k + 1][i] = +yb[k][nN[k]][i]; }
                        for (int i = 0; i < 3; ++i) { sd[k + 1][i] = +db[k][nN[k]][i]; }
                        scnt[k + 1] = 1;
                        srt[k + 1] = eos_density(sy[k + 1][1].v, sy[k + 1][2].v, wrt[k][nd[k]].v, wnp[k][nd[k]]);
                    } else {
                        sm[k + 1] = +wm[k][nd[k]];
                        for (int i = 0; i < 3; ++i) { sy[k + 1][i] = +wy[k][nd[k]][i]; }
                        for (int i = 0; i < 3; ++i) { sd[k + 1][i] = +wd[k][nd[k]][i]; }
                        scnt[k + 1] = wcnt[k][nd[k]];
                        srt[k + 1] = +wrt[k][nd[k]];
                    }
                    ph[k + 1] = wnp[k][nd[k]];
                    if (big[k]) { sh[k + 1] = +dwh[k][nd[k]]; } else { sh[k + 1] = +hA[k]; }
                    spM[k + 1] = wgM[k][nd[k]].v;
                    spP[k + 1] = wgy[k][nd[k]][1].v;
                    spT[k + 1] = wgy[k][nd[k]][2].v;
                    if (in) { sgM[k + 1] = +sm[k + 1]; } else { sgM[k + 1] = Mtot - sm[k + 1]; }
                    for (int i = 0; i < 3; ++i) { sgy[k + 1][i] = +sy[k + 1][i]; }
                    sgr[k + 1] = +srt[k + 1];
                    sgx[k + 1] = +srt[k + 1];
                }
            }
        } else {
            retry[k] = (est[k] == badfunc && sh[k].v / T(ME) > T(1E-13));
            if (retry[k]) {
                sh[k + 1] = T(sh[k].v / T(2));
                scnt[k + 1] = 0;
                sm[k + 1] = +sm[k];
                for (int i = 0; i < 3; ++i) { sy[k + 1][i] = +sy[k][i]; }
                for (int i = 0; i < 3; ++i) { sd[k + 1][i] = +sd[k][i]; }
                srt[k + 1] = +srt[k];
                sgx[k + 1] = +eg[k];
                sgM[k + 1] = +sgM[k];
                for (int i = 0; i < 3; ++i) { sgy[k + 1][i] = +sgy[k][i]; }
                sgr[k + 1] = +sgr[k];
                spM[k + 1] = spM[k];
                spP[k + 1] = spP[k];
                spT[k + 1] = spT[k];
                ph[k + 1] = ph[k];
            }
        }
        if (ok1[k] ? (bp0[k] || fdw[k]) : !retry[k]) { n = k + 1; failed = true; break; }
    }
    if (failed) {
        for (int i = 0; i < 4; ++i) {
            out[i] = T(NAN);
            ctl[i] = T(NAN);
        }
    } else {
        out[0] = +sm[n];
        out[1] = +sy[n][0];
        out[2] = +sy[n][1];
        out[3] = +sy[n][2];
        ctl[0] = sh[n].v;
        ctl[1] = spM[n];
        ctl[2] = spP[n];
        ctl[3] = spT[n];
    }
    // ---- reverse sweep ----
    if (failed) {
        for (int i = 3; i >= 0; --i) { adj(out[i]) = T(NAN); }
    } else {
        adj(out[3]) = +sy[n][2];
        adj(out[2]) = +sy[n][1];
        adj(out[1]) = +sy[n][0];
        adj(out[0]) = +sm[n];
    }
    for (int k = n - 1; k >= 0; --k) {
        if (ok1[k]) {
            if (!bp0[k]) {
                if (!fdw[k]) {
                    adj(sgx[k + 1]) = +srt[k + 1];
                    adj(sgr[k + 1]) = +srt[k + 1];
                    for (int i = 2; i >= 0; --i) { adj(sgy[k + 1][i]) = +sy[k + 1][i]; }
                    if (in) { adj(sgM[k + 1]) = +sm[k + 1]; } else { adj(sgM[k + 1]) = Mtot - sm[k + 1]; }
                    if (big[k]) { adj(sh[k + 1]) = +dwh[k][nd[k]]; } else { adj(sh[k + 1]) = +hA[k]; }
                    if (bx[k]) {
                        eos_density_adj(sy[k + 1][1], sy[k + 1][2], wrt[k][nd[k]], wnp[k][nd[k]], srt[k + 1]);
                        for (int i = 2; i >= 0; --i) { adj(sd[k + 1][i]) = +db[k][nN[k]][i]; }
                        for (int i = 2; i >= 0; --i) { adj(sy[k + 1][i]) = +yb[k][nN[k]][i]; }
                        adj(sm[k + 1]) = mb0[k] + s[k][nN[k]] * hc[k];
                    } else {
                        adj(srt[k + 1]) = +wrt[k][nd[k]];
                        for (int i = 2; i >= 0; --i) { adj(sd[k + 1][i]) = +wd[k][nd[k]][i]; }
                        for (int i = 2; i >= 0; --i) { adj(sy[k + 1][i]) = +wy[k][nd[k]][i]; }
                        adj(sm[k + 1]) = +wm[k][nd[k]];
                    }
                    if (bc[k]) {
                        if (bk[k]) {
                            for (int nb = nN[k] - 1; nb >= 0; --nb) {
                                adj(gs[k][nb + 1]) = T(cP[k]) * (yb[k][nb + 1][1] / T(1E10)) + T(cT[k]) * yb[k][nb + 1][2]
                                                     + T(cTT[k]) * yb[k][nb + 1][2] * yb[k][nb + 1][2] + T(c0[k]);
                                rkf45_step_adj(mb0[k], shc[k][nb + 1], wgy[k][nd[k]], kb[k], Mtot, gbn[k][nb], dir, ph[k],
                                               yb[k][nb + 1], eb[k][nb + 1], db[k][nb + 1], gbn[k][nb + 1]);
                                adj(shc[k][nb + 1]) = s[k][nb + 1] * hc[k];
                                adj(s[k][nb + 1]) = aad::min(aad::max(s[k][nb] - gs[k][nb] / slope[k][nb], T(0)), T(1));
                                adj(slope[k][nb]) = hc[k] * (T(cP[k]) * (db[k][nb][1] / T(1E10))
                                                             + (T(cT[k]) + T(2 * cTT[k]) * yb[k][nb][2]) * db[k][nb][2]);
                            }
                            adj(gs[k][0]) = T(cP[k]) * (yb[k][0][1] / T(1E10)) + T(cT[k]) * yb[k][0][2]
                                            + T(cTT[k]) * yb[k][0][2] * yb[k][0][2] + T(c0[k]);
                            rkf45_step_adj(mb0[k], shc[k][0], wgy[k][nd[k]], kb[k], Mtot, gb2[k], dir, ph[k], yb[k][0],
                                           eb[k][0], db[k][0], gbn[k][0]);
                            adj(shc[k][0]) = s[k][0] * hc[k];
                            adj(s[k][0]) = g0[k] / (g0[k] - g1[k]);
                        }
                        adj(g1[k]) = T(cP[k]) * (ye[k][1] / T(1E10)) + T(cT[k]) * ye[k][2]
                                     + T(cTT[k]) * ye[k][2] * ye[k][2] + T(c0[k]);
                        rkf45_step_adj(mb0[k], hc[k], wgy[k][nd[k]], kb[k], Mtot, gb1[k], dir, ph[k], ye[k], ee[k], de[k],
                                       gb2[k]);
                        if (bfrb[k]) { adj(gb1[k]) = +rb[k]; } else { adj(gb1[k]) = +gb0[k]; }
                        hydro_rhs_adj(mb0[k], wgy[k][nd[k]], Mtot, gb0[k], dir, ph[k], kb[k], rb[k]);
                        adj(gb0[k]) = +wgr[k][nd[k]];
                        adj(g0[k]) = T(cP[k]) * (wgy[k][nd[k]][1] / T(1E10)) + T(cT[k]) * wgy[k][nd[k]][2]
                                     + T(cTT[k]) * wgy[k][nd[k]][2] * wgy[k][nd[k]][2] + T(c0[k]);
                        adj(hc[k]) = wm[k][nd[k]] - mb0[k];
                        if (in) { adj(mb0[k]) = +wgM[k][nd[k]]; } else { adj(mb0[k]) = Mtot - wgM[k][nd[k]]; }
                    }
                }
                if (big[k]) {
                    for (int j = nd[k] - 1; j >= 0; --j) {
                        if (!bf1[k][j]) {
                            if (stok[k][j]) {
                                if (!bf2[k][j]) {
                                    eos_density_adj(wy[k][j + 1][1], wy[k][j + 1][2], wrt[k][j], wnp[k][j + 1],
                                                    wrt[k][j + 1]);
                                }
                            } else {
                                adj(wrt[k][j + 1]) = +wrt[k][j];
                            }
                            if (bb1[k][j]) {
                                for (int i = 2; i >= 0; --i) { adj(wy[k][j + 1][i]) = +ry[k][j][i]; }
                                adj(wm[k][j + 1]) = +rm[k][j];
                                for (int i = 2; i >= 0; --i) { adj(wd[k][j + 1][i]) = +wd[k][j][i]; }
                                adj(wgx[k][j + 1]) = +fgx1[k][j];
                            } else {
                                if (bacc[k][j]) {
                                    for (int i = 2; i >= 0; --i) { adj(wy[k][j + 1][i]) = +fy1[k][j][i]; }
                                    adj(wm[k][j + 1]) = rm[k][j] + dwh[k][j + 1];
                                } else {
                                    for (int i = 2; i >= 0; --i) { adj(wy[k][j + 1][i]) = +ry[k][j][i]; }
                                    adj(wm[k][j + 1]) = +rm[k][j];
                                }
                                for (int i = 2; i >= 0; --i) { adj(wd[k][j + 1][i]) = +fd1[k][j][i]; }
                                rkf45_step_adj(rm[k][j], dwh[k][j + 1], ry[k][j], fk1[k][j], Mtot, fgx1[k][j], dir, ph[k],
                                               fy1[k][j], fe[k][j], fd1[k][j], wgx[k][j + 1]);
                            }
                            if (bfr[k][j]) { adj(fgx1[k][j]) = +fr[k][j]; } else { adj(fgx1[k][j]) = +rgx[k][j]; }
                            hydro_rhs_adj(rm[k][j], ry[k][j], Mtot, rgx[k][j], dir, ph[k], fk1[k][j], fr[k][j]);
                        }
                        if (br[k][j]) {
                            adj(wgr[k][j + 1]) = +wgr[k][j];
                            for (int i = 2; i >= 0; --i) { adj(wgy[k][j + 1][i]) = +wgy[k][j][i]; }
                            adj(wgM[k][j + 1]) = +wgM[k][j];
                            if (in) { adj(rm[k][j]) = +wgM[k][j]; } else { adj(rm[k][j]) = Mtot - wgM[k][j]; }
                            for (int i = 2; i >= 0; --i) { adj(ry[k][j][i]) = +wgy[k][j][i]; }
                            adj(rgx[k][j]) = +wgr[k][j];
                        } else {
                            adj(rm[k][j]) = +wm[k][j];
                            for (int i = 2; i >= 0; --i) { adj(ry[k][j][i]) = +wy[k][j][i]; }
                            adj(rgx[k][j]) = +wgx[k][j];
                            adj(wgr[k][j + 1]) = +wrt[k][j];
                            for (int i = 2; i >= 0; --i) { adj(wgy[k][j + 1][i]) = +wy[k][j][i]; }
                            if (in) { adj(wgM[k][j + 1]) = +wm[k][j]; } else { adj(wgM[k][j + 1]) = Mtot - wm[k][j]; }
                        }
                        if (bh[k][j]) { adj(dwh[k][j + 1]) = dwh[k][j] / T(2); } else { adj(dwh[k][j + 1]) = +dwh[k][j]; }
                    }
                    adj(dwh[k][0]) = T(sdm[k]);
                }
                eos_density_adj(wy[k][0][1], wy[k][0][2], srt[k], wnp[k][0], wrt[k][0]);
            }
            adj(wgr[k][0]) = +sgr[k];
            for (int i = 2; i >= 0; --i) { adj(wgy[k][0][i]) = +sgy[k][i]; }
            adj(wgM[k][0]) = +sgM[k];
            adj(wgx[k][0]) = +eg[k];
            for (int i = 2; i >= 0; --i) { adj(wd[k][0][i]) = +ed[k][i]; }
            for (int i = 2; i >= 0; --i) { adj(wy[k][0][i]) = +ey[k][i]; }
            adj(hA[k]) = T(ehn[k]);
            adj(wm[k][0]) = +et[k];
        } else {
            if (retry[k]) {
                adj(sgr[k + 1]) = +sgr[k];
                for (int i = 2; i >= 0; --i) { adj(sgy[k + 1][i]) = +sgy[k][i]; }
                adj(sgM[k + 1]) = +sgM[k];
                adj(sgx[k + 1]) = +eg[k];
                adj(srt[k + 1]) = +srt[k];
                for (int i = 2; i >= 0; --i) { adj(sd[k + 1][i]) = +sd[k][i]; }
                for (int i = 2; i >= 0; --i) { adj(sy[k + 1][i]) = +sy[k][i]; }
                adj(sm[k + 1]) = +sm[k];
                adj(sh[k + 1]) = T(sh[k].v / T(2));
            }
        }
        evolve_step_adj(sm[k], sy[k], sh[k], m_end, sd[k], reuse[k], sgx[k], Mtot, ode_tol, dir, ph[k], ey[k], ed[k], et[k],
                        ehn[k], est[k], eg[k]);
    }
    for (int i = 2; i >= 0; --i) { adj(sd[0][i]) = T(0); }
    adj(sgr[0]) = +rho0;
    for (int i = 2; i >= 0; --i) { adj(sgy[0][i]) = +y0[i]; }
    if (in) { adj(sgM[0]) = +m0; } else { adj(sgM[0]) = Mtot - m0; }
    adj(sgx[0]) = +rho0;
    adj(srt[0]) = +rho0;
    adj(sh[0]) = +h0;
    for (int i = 2; i >= 0; --i) { adj(sy[0][i]) = +y0[i]; }
    adj(sm[0]) = +m0;
}
