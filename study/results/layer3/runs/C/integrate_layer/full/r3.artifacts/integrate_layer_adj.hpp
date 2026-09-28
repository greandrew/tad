// src/adjoint/integrate_layer_adj.hpp — adjoint of src/forward/tierC/integrate_layer.hpp::integrate_layer (derived via
// derive-adjoint). Host only (AAD_HOST, registry profile = "host"): the layer loop and the phase-change halving loop have
// no cap (R5 host-only form, std::deque storage, executed counts recorded in n and nd[k]); the boundary Newton loop is
// bounded (nb_max = 8, count recorded in nN[k]). m0, y0[0..2], h0, rho0, m_end and Mtot are differentiated pure inputs;
// P_stop, ode_tol, dir, layer and phase0 are R7 and keep their forward type and position. out[0..3] are pure output
// slots, each written once. ctl[0..3] are the non-differentiated outputs (§4, R7): T (&)[4], set from .v, no reverse
// statement; pM, pP, pT only feed ctl and are therefore plain T (R7).
// SSA. Loop-carried state at the top of layer-loop iteration k: m[k], y[k][i], h[k], rhot[k], gx[k], gM[k], gy[k][i],
// grho[k], dydt[k][i] (ad<T>), pM[k], pP[k], pT[k] (T), phase[k], count[k] (int); bd = (dir > 0) is recorded once and
// replaces every `(dir > 0) ? a : b`. Within iteration k the do-loop state is md[k][j], yd[k][j][i], hd[k][j], gxd[k][j],
// dyd[k][j][i], rd[k][j], gMd[k][j], gyd[k][j][i], grd[k][j] (j = 0..nd[k]); element 0 is the state after the accepted
// evolve step (the forward's `m = tn; h = S(hn); y = y1; dydt = d1; rhot = eos_density(...)`, with h replaced by
// S(value(dm)) when the halving loop runs), so a skipped halving loop is nd[k] = 0. Statements:
//   1 m[0] = +m0   2 y[0][i] = +y0[i]   3 h[0] = +h0   4 rhot[0] = +rho0   5 gx[0] = +rho0
//   6 gM[0] = bd ? +m0 : Mtot - m0   7 gy[0][i] = +y0[i]   8 grho[0] = +rho0   9 dydt[0][i] = T(0)
//   layer loop k (exit on .v: !(m[k] < m_end && P test), n recorded; failures set bfail, n = k + 1):
//  10 gxe[k], y1[k][i], d1[k][i], tn[k] = evolve_step(m[k], y[k], h[k], m_end, dydt[k], rs[k], gx[k], Mtot) (§4 call)
//  11 bok[k]: md[k][0] = +tn[k]; he[k] = T(hn[k]); yd[k][0][i] = +y1[k][i]; dyd[k][0][i] = +d1[k][i]
//  12 !bok[k], brt[k] (retry, the forward's `continue`): h[k+1] = h[k].v / T(2), every other state element k+1 a value
//     copy of element k except gx[k+1] = +gxe[k]
//  13 rd[k][0] = eos_density(yd[k][0][1], yd[k][0][2], rhot[k], npd[k][0])
//  14 gxd[k][0] = +gxe[k]; gMd[k][0] = +gM[k]; gyd[k][0][i] = +gy[k][i]; grd[k][0] = +grho[k]
//  15 hd[k][0] = bdo[k] ? dmv[k] : +he[k]
//   halving loop j (bdo[k] only; exit on .v: !(hd[k][j+1] > hmax), nd[k] recorded):
//  16 hd[k][j+1] = bh ? hd[k][j] / T(2) : +hd[k][j]
//  17 bz (reset): gxs = +grd[j]; ys[i] = +gyd[j][i]; ms = bd ? +gMd[j] : Mtot - gMd[j]; grid j+1 = copies of grid j
//     !bz (advance): gMd[j+1] = bd ? +md[j] : Mtot - md[j]; gyd[j+1][i] = +yd[j][i]; grd[j+1] = +rd[j];
//     gxs = +gxd[j]; ys[i] = +yd[j][i]; ms = +md[j]
//  18 ft0 = +ms   19 rr, k1d[i] = hydro_rhs(ft0, ys, Mtot, gxs)   20 gx1 = bfr ? +rr : +gxs
//  21 !bgd: gxd[j+1] = +gx1; dyd[j+1][i] = +dyd[j][i]
//     bgd: gxd[j+1], yf[i], dff[i] = rkf45_step(ft0, hd[j+1], ys, k1d, Mtot, gx1); dyd[j+1][i] = +dff[i]
//  22 bso (status ok = accepted): md[j+1] = ft0 + hd[j+1]; yd[j+1][i] = +yf[i];
//     rd[j+1] = eos_density(yd[j+1][1], yd[j+1][2], rd[j], npd[j+1]); !bso: md[j+1] = +ms; yd[j+1][i] = +ys[i];
//     rd[j+1] = +rd[j]
//   crossing step bx[k] (N = nd[k]; cP, cT, cTT, c0 plain-T constants chosen by layer, q and line1 on .v):
//  23 mb0 = bd ? +gMd[N] : Mtot - gMd[N]   24 hc = md[N] - mb0   25 g0 = boundary(gyd[N])   26 gb0 = +grd[N]
//  27 rb, kb[i] = hydro_rhs(mb0, gyd[N], Mtot, gb0)   28 gb1 = bfb ? +rb : +gb0
//  29 gb2, ye[i], de[i] = rkf45_step(mb0, hc, gyd[N], kb, Mtot, gb1)   30 g1 = boundary(ye)
//   bbr[k] (bracketed): 31 sN[0] = g0 / (g0 - g1)   32 sh[0] = sN[0] * hc
//  33 gbN[0], yb[0][i], db[0][i] = rkf45_step(mb0, sh[0], gyd[N], kb, Mtot, gb2)   34 gs[0] = boundary(yb[0])
//   Newton loop nb (bounded, exit on .v: !(|gs[nb]| > g_rel * size), nN[k] recorded):
//  35 slope[nb] = hc * (cP (db[nb][1] / 1e10) + (cT + (2 cTT) yb[nb][2]) db[nb][2])
//  36 sN[nb+1] = min(max(sN[nb] - gs[nb] / slope[nb], 0), 1)   37 sh[nb+1] = sN[nb+1] * hc
//  38 gbN[nb+1], yb[nb+1][i], db[nb+1][i] = rkf45_step(mb0, sh[nb+1], gyd[N], kb, Mtot, gbN[nb])
//  39 gs[nb+1] = boundary(yb[nb+1])
//  40 mc = mb0 + sN[nN] * hc; yc[i] = +yb[nN][i]; dc[i] = +db[nN][i]
//  41 rc = eos_density(yc[1], yc[2], rd[N], npd[N])
//   merge and new grid point (bcut[k] = bx[k] && bbr[k]):
//  42 bcut: m[k+1] = +mc; y[k+1][i] = +yc[i]; dydt[k+1][i] = +dc[i]; rhot[k+1] = +rc
//     else: m[k+1] = +md[N]; y[k+1][i] = +yd[N][i]; dydt[k+1][i] = +dyd[N][i]; rhot[k+1] = +rd[N]
//  43 h[k+1] = +hd[N]
//  44 gM[k+1] = bd ? +m[k+1] : Mtot - m[k+1]; gy[k+1][i] = +y[k+1][i]; grho[k+1] = +rhot[k+1]; gx[k+1] = +rhot[k+1]
//  45 out = bfail ? T(NAN) : (+m[n], +y[n][0], +y[n][1], +y[n][2])
// The forward's `if (status == ok)` after the fixed step coincides with its accepted arm (status is set once per path,
// nothing runs in between), so `count++; m = t0 + h; y = y1` and the phase/density update form one block on bso. The
// phi of (m, y, dydt, rhot, count) after the nested phase-change / crossing / bracket branches is materialised once, in
// statement 42, on the recorded conjunction bcut. Composite calls (§4): the callees on values in the forward sweep with
// plain-T value views of their array arguments (R7, forward sweep only, no mirror; rkf45_step_adj precedent), the _adj
// on the ad<T> objects at the mirrored position; rkf45_hnew, magrathea_find_phase and magrathea_finite run on values.
#pragma once
#include <cmath>   // NAN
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
    // TBR: bd recorded once (R4); hmax R7 constant; m[k], y[k][i], h[k], rhot[k], gx[k], gM[k], gy[k][i], grho[k], dydt[k][i] (stmts 1-9, 12, 42-44) stored per iteration (R5, std::deque); pM[k], pP[k], pT[k] plain-T per-iteration storage (R7), not differentiated; phase[k], count[k], rs[k], st[k] control integers stored per iteration (R7); n recorded (R5); bfail recorded once (R4); yv, dv, y1v, d1v, tnv, ysv, k1v, yfv, dfv, yvv, gyv, kbv, yev, dev, ybv, dbv plain-T value views (R7), forward sweep only; gxe[k], y1[k][i], d1[k][i], tn[k] (stmt 10) stored per iteration (R5), values recomputed identically by evolve_step_adj; hn[k] plain-T per-iteration storage (R7), not differentiated; bok[k], brt[k], bnp[k], bpc[k], bdo[k], bfd[k], bx[k], bfb[k], bbr[k], bcut[k] recorded once per iteration (R4, std::deque); he[k] (stmt 11) stored per iteration (R5); dmv[k] plain-T per-iteration storage (R7), not differentiated; nd[k] recorded per iteration (R5); md[k][j], yd[k][j][i], dyd[k][j][i], rd[k][j], gxd[k][j], gMd[k][j], gyd[k][j][i], grd[k][j], hd[k][j] (stmts 11, 13-17, 21-22) stored per inner iteration (R5, nested std::deque); pMd[k][j], pPd[k][j], pTd[k][j] plain-T per inner iteration (R7); cntd[k][j], cntr[k][j], sd[k][j], npd[k][j] control integers per inner iteration (R7); bh[k][j], bz[k][j], bf[k][j], bfr[k][j], bgd[k][j], bfn[k][j], brj[k][j], bso[k][j], bnf[k][j] recorded once per inner iteration (R4, nested std::deque); ms[k][j], ys[k][j][i], gxs[k][j], ft0[k][j], rr[k][j], k1d[k][j][i], gx1[k][j], yf[k][j][i], dff[k][j][i] (stmts 17-21) stored per inner iteration (R5), rr, k1d, gxd, yf, dff values recomputed identically by hydro_rhs_adj / rkf45_step_adj; ed[k][j][i] plain-T per inner iteration (R7), not differentiated; q, line1, size plain control values (R7), forward sweep only; cP[k], cT[k], cTT[k], c0[k] plain-T constants per iteration (R7); mb0[k], hc[k], g0[k], gb0[k], rb[k], kb[k][i], gb1[k], gb2[k], ye[k][i], de[k][i], g1[k] (stmts 23-30) stored per iteration (R5), rb, kb, gb2, ye, de values recomputed identically by hydro_rhs_adj / rkf45_step_adj; ee[k][i] plain-T per iteration (R7), not differentiated; sN[k][nb], sh[k][nb], gbN[k][nb], yb[k][nb][i], db[k][nb][i], gs[k][nb], slope[k][nb] (stmts 31-39) stored per Newton iteration (R5, bounded nb_max = 8); eb[k][nb][i] plain-T per Newton iteration (R7), not differentiated; nN[k] recorded per iteration (R5); mc[k], yc[k][i], dc[k][i], rc[k] (stmts 40-41) stored per iteration (R5); out[i] pure output slots (stmt 45) written once, never read; ctl[i] non-differentiated outputs (R7), no reverse statement; no external state updated, no snapshot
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
    // layer-loop state, index k = 0..n
    std::deque<aad::ad<T>> m;
    std::deque<aad::ad<T>[3]> y;
    std::deque<aad::ad<T>> h;
    std::deque<aad::ad<T>> rhot;
    std::deque<aad::ad<T>> gx;
    std::deque<aad::ad<T>> gM;
    std::deque<aad::ad<T>[3]> gy;
    std::deque<aad::ad<T>> grho;
    std::deque<aad::ad<T>[3]> dydt;
    std::deque<T> pM;
    std::deque<T> pP;
    std::deque<T> pT;
    std::deque<int> phase;
    std::deque<int> count;
    // per layer-loop iteration k = 0..n-1
    std::deque<int> rs;
    std::deque<aad::ad<T>> gxe;
    std::deque<aad::ad<T>[3]> y1;
    std::deque<aad::ad<T>[3]> d1;
    std::deque<aad::ad<T>> tn;
    std::deque<T> hn;
    std::deque<int> st;
    std::deque<bool> bok;
    std::deque<bool> brt;
    std::deque<aad::ad<T>> he;
    std::deque<bool> bnp;
    std::deque<bool> bpc;
    std::deque<T> dmv;
    std::deque<bool> bdo;
    std::deque<int> nd;
    std::deque<bool> bfd;
    // halving-loop state, index [k][j], j = 0..nd[k]
    std::deque<std::deque<aad::ad<T>>> md;
    std::deque<std::deque<aad::ad<T>[3]>> yd;
    std::deque<std::deque<aad::ad<T>>> hd;
    std::deque<std::deque<aad::ad<T>>> gxd;
    std::deque<std::deque<aad::ad<T>[3]>> dyd;
    std::deque<std::deque<aad::ad<T>>> rd;
    std::deque<std::deque<aad::ad<T>>> gMd;
    std::deque<std::deque<aad::ad<T>[3]>> gyd;
    std::deque<std::deque<aad::ad<T>>> grd;
    std::deque<std::deque<T>> pMd;
    std::deque<std::deque<T>> pPd;
    std::deque<std::deque<T>> pTd;
    std::deque<std::deque<int>> cntd;
    std::deque<std::deque<int>> sd;
    std::deque<std::deque<int>> npd;
    // per halving-loop iteration [k][j], j = 0..nd[k]-1
    std::deque<std::deque<bool>> bh;
    std::deque<std::deque<bool>> bz;
    std::deque<std::deque<int>> cntr;
    std::deque<std::deque<aad::ad<T>>> gxs;
    std::deque<std::deque<aad::ad<T>[3]>> ys;
    std::deque<std::deque<aad::ad<T>>> ms;
    std::deque<std::deque<bool>> bf;
    std::deque<std::deque<aad::ad<T>>> ft0;
    std::deque<std::deque<aad::ad<T>>> rr;
    std::deque<std::deque<aad::ad<T>[3]>> k1d;
    std::deque<std::deque<bool>> bfr;
    std::deque<std::deque<aad::ad<T>>> gx1;
    std::deque<std::deque<bool>> bgd;
    std::deque<std::deque<aad::ad<T>[3]>> yf;
    std::deque<std::deque<T[3]>> ed;
    std::deque<std::deque<aad::ad<T>[3]>> dff;
    std::deque<std::deque<bool>> bfn;
    std::deque<std::deque<bool>> brj;
    std::deque<std::deque<bool>> bso;
    std::deque<std::deque<bool>> bnf;
    // crossing step, per layer-loop iteration k
    std::deque<bool> bx;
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
    std::deque<bool> bfb;
    std::deque<aad::ad<T>> gb1;
    std::deque<aad::ad<T>> gb2;
    std::deque<aad::ad<T>[3]> ye;
    std::deque<T[3]> ee;
    std::deque<aad::ad<T>[3]> de;
    std::deque<aad::ad<T>> g1;
    std::deque<bool> bbr;
    std::deque<aad::ad<T>[nb_max + 1]> sN;
    std::deque<aad::ad<T>[nb_max + 1]> sh;
    std::deque<aad::ad<T>[nb_max + 1]> gbN;
    std::deque<aad::ad<T>[nb_max + 1][3]> yb;
    std::deque<T[nb_max + 1][3]> eb;
    std::deque<aad::ad<T>[nb_max + 1][3]> db;
    std::deque<aad::ad<T>[nb_max + 1]> gs;
    std::deque<aad::ad<T>[nb_max]> slope;
    std::deque<int> nN;
    std::deque<aad::ad<T>> mc;
    std::deque<aad::ad<T>[3]> yc;
    std::deque<aad::ad<T>[3]> dc;
    std::deque<aad::ad<T>> rc;
    std::deque<bool> bcut;
    int n = 0;
    bool bfail = false;
    m.emplace_back();  y.emplace_back();  h.emplace_back();  rhot.emplace_back();  gx.emplace_back();
    gM.emplace_back();  gy.emplace_back();  grho.emplace_back();  dydt.emplace_back();
    pM.emplace_back();  pP.emplace_back();  pT.emplace_back();  phase.emplace_back();  count.emplace_back();
    m[0] = +m0;
    for (int i = 0; i < 3; ++i) { y[0][i] = +y0[i]; }
    h[0] = +h0;
    rhot[0] = +rho0;
    gx[0] = +rho0;
    phase[0] = phase0;
    if (bd) { gM[0] = +m0; } else { gM[0] = Mtot - m0; }
    for (int i = 0; i < 3; ++i) { gy[0][i] = +y0[i]; }
    grho[0] = +rho0;
    pM[0] = gM[0].v;
    pP[0] = y0[1].v;
    pT[0] = y0[2].v;
    count[0] = 0;
    for (int i = 0; i < 3; ++i) { dydt[0][i] = T(0); }
    for (int k = 0; ; ++k) {
        if (!(m[k].v < m_end.v && (bd ? (y[k][1].v > P_stop) : (y[k][1].v < P_stop)))) { n = k; break; }
        m.emplace_back();  y.emplace_back();  h.emplace_back();  rhot.emplace_back();  gx.emplace_back();
        gM.emplace_back();  gy.emplace_back();  grho.emplace_back();  dydt.emplace_back();
        pM.emplace_back();  pP.emplace_back();  pT.emplace_back();  phase.emplace_back();  count.emplace_back();
        rs.emplace_back();  gxe.emplace_back();  y1.emplace_back();  d1.emplace_back();  tn.emplace_back();
        hn.emplace_back();  st.emplace_back();  bok.emplace_back();  brt.emplace_back();  he.emplace_back();
        bnp.emplace_back();  bpc.emplace_back();  dmv.emplace_back();  bdo.emplace_back();  nd.emplace_back();
        bfd.emplace_back();
        md.emplace_back();  yd.emplace_back();  hd.emplace_back();  gxd.emplace_back();  dyd.emplace_back();
        rd.emplace_back();  gMd.emplace_back();  gyd.emplace_back();  grd.emplace_back();  pMd.emplace_back();
        pPd.emplace_back();  pTd.emplace_back();  cntd.emplace_back();  sd.emplace_back();  npd.emplace_back();
        bh.emplace_back();  bz.emplace_back();  cntr.emplace_back();  gxs.emplace_back();  ys.emplace_back();
        ms.emplace_back();  bf.emplace_back();  ft0.emplace_back();  rr.emplace_back();  k1d.emplace_back();
        bfr.emplace_back();  gx1.emplace_back();  bgd.emplace_back();  yf.emplace_back();  ed.emplace_back();
        dff.emplace_back();  bfn.emplace_back();  brj.emplace_back();  bso.emplace_back();  bnf.emplace_back();
        md[k].emplace_back();  yd[k].emplace_back();  hd[k].emplace_back();  gxd[k].emplace_back();
        dyd[k].emplace_back();  rd[k].emplace_back();  gMd[k].emplace_back();  gyd[k].emplace_back();
        grd[k].emplace_back();  pMd[k].emplace_back();  pPd[k].emplace_back();  pTd[k].emplace_back();
        cntd[k].emplace_back();  sd[k].emplace_back();  npd[k].emplace_back();
        bx.emplace_back();  cP.emplace_back();  cT.emplace_back();  cTT.emplace_back();  c0.emplace_back();
        mb0.emplace_back();  hc.emplace_back();  g0.emplace_back();  gb0.emplace_back();  rb.emplace_back();
        kb.emplace_back();  bfb.emplace_back();  gb1.emplace_back();  gb2.emplace_back();  ye.emplace_back();
        ee.emplace_back();  de.emplace_back();  g1.emplace_back();  bbr.emplace_back();  sN.emplace_back();
        sh.emplace_back();  gbN.emplace_back();  yb.emplace_back();  eb.emplace_back();  db.emplace_back();
        gs.emplace_back();  slope.emplace_back();  nN.emplace_back();  mc.emplace_back();  yc.emplace_back();
        dc.emplace_back();  rc.emplace_back();  bcut.emplace_back();
        rs[k] = (count[k] > 0) ? 1 : 0;
        {
            T yv[3];
            T dv[3];
            T y1v[3];
            T d1v[3];
            T tnv;
            for (int i = 0; i < 3; ++i) {
                yv[i] = y[k][i].v;
                dv[i] = dydt[k][i].v;
            }
            gxe[k] = evolve_step(m[k].v, yv, h[k].v, m_end.v, dv, rs[k], gx[k].v, Mtot.v, ode_tol, dir, phase[k], y1v,
                                 d1v, tnv, hn[k], st[k]);
            for (int i = 0; i < 3; ++i) {
                y1[k][i] = y1v[i];
                d1[k][i] = d1v[i];
            }
            tn[k] = tnv;
        }
        bok[k] = (st[k] == ok);
        if (bok[k]) {
            md[k][0] = +tn[k];
            he[k] = T(hn[k]);
            for (int i = 0; i < 3; ++i) {
                yd[k][0][i] = +y1[k][i];
                dyd[k][0][i] = +d1[k][i];
            }
            cntd[k][0] = 1;
        }
        if (!bok[k]) {
            brt[k] = (st[k] == badfunc && h[k].v / T(ME) > T(1E-13));
            if (brt[k]) {
                h[k + 1] = h[k].v / T(2);
                count[k + 1] = 0;
                m[k + 1] = +m[k];
                for (int i = 0; i < 3; ++i) {
                    y[k + 1][i] = +y[k][i];
                    dydt[k + 1][i] = +dydt[k][i];
                    gy[k + 1][i] = +gy[k][i];
                }
                rhot[k + 1] = +rhot[k];
                gx[k + 1] = +gxe[k];
                gM[k + 1] = +gM[k];
                grho[k + 1] = +grho[k];
                pM[k + 1] = pM[k];
                pP[k + 1] = pP[k];
                pT[k + 1] = pT[k];
                phase[k + 1] = phase[k];
                continue;
            }
            bfail = true;
            n = k + 1;
            break;
        }
        npd[k][0] = magrathea_find_phase(layer, yd[k][0][1].v, yd[k][0][2].v);
        bnp[k] = (npd[k][0] < 0);
        if (bnp[k]) {
            bfail = true;
            n = k + 1;
            break;
        }
        rd[k][0] = eos_density(yd[k][0][1].v, yd[k][0][2].v, rhot[k].v, npd[k][0]);
        bpc[k] = (npd[k][0] != phase[k]);
        gxd[k][0] = +gxe[k];
        gMd[k][0] = +gM[k];
        for (int i = 0; i < 3; ++i) { gyd[k][0][i] = +gy[k][i]; }
        grd[k][0] = +grho[k];
        pMd[k][0] = pM[k];
        pPd[k][0] = pP[k];
        pTd[k][0] = pT[k];
        sd[k][0] = ok;
        dmv[k] = bd ? md[k][0].v - gMd[k][0].v : gMd[k][0].v - Mtot.v + md[k][0].v;
        bdo[k] = bpc[k] && dmv[k] > hmax;
        if (bdo[k]) { hd[k][0] = dmv[k]; } else { hd[k][0] = +he[k]; }
        nd[k] = 0;
        if (bdo[k]) {
            for (int j = 0; ; ++j) {
                md[k].emplace_back();  yd[k].emplace_back();  hd[k].emplace_back();  gxd[k].emplace_back();
                dyd[k].emplace_back();  rd[k].emplace_back();  gMd[k].emplace_back();  gyd[k].emplace_back();
                grd[k].emplace_back();  pMd[k].emplace_back();  pPd[k].emplace_back();  pTd[k].emplace_back();
                cntd[k].emplace_back();  sd[k].emplace_back();  npd[k].emplace_back();
                bh[k].emplace_back();  bz[k].emplace_back();  cntr[k].emplace_back();  gxs[k].emplace_back();
                ys[k].emplace_back();  ms[k].emplace_back();  bf[k].emplace_back();  ft0[k].emplace_back();
                rr[k].emplace_back();  k1d[k].emplace_back();  bfr[k].emplace_back();  gx1[k].emplace_back();
                bgd[k].emplace_back();  yf[k].emplace_back();  ed[k].emplace_back();  dff[k].emplace_back();
                bfn[k].emplace_back();  brj[k].emplace_back();  bso[k].emplace_back();  bnf[k].emplace_back();
                bh[k][j] = (hd[k][j].v > hmax || sd[k][j] == failure);
                if (bh[k][j]) { hd[k][j + 1] = hd[k][j] / T(2); } else { hd[k][j + 1] = +hd[k][j]; }
                bz[k][j] = (npd[k][j] != phase[k] || sd[k][j] == failure);
                if (bz[k][j]) {
                    cntr[k][j] = 0;
                    gxs[k][j] = +grd[k][j];
                    for (int i = 0; i < 3; ++i) { ys[k][j][i] = +gyd[k][j][i]; }
                    if (bd) { ms[k][j] = +gMd[k][j]; } else { ms[k][j] = Mtot - gMd[k][j]; }
                    pMd[k][j + 1] = pMd[k][j];
                    pPd[k][j + 1] = pPd[k][j];
                    pTd[k][j + 1] = pTd[k][j];
                    gMd[k][j + 1] = +gMd[k][j];
                    for (int i = 0; i < 3; ++i) { gyd[k][j + 1][i] = +gyd[k][j][i]; }
                    grd[k][j + 1] = +grd[k][j];
                } else {
                    pMd[k][j + 1] = gMd[k][j].v;
                    pPd[k][j + 1] = gyd[k][j][1].v;
                    pTd[k][j + 1] = gyd[k][j][2].v;
                    if (bd) { gMd[k][j + 1] = +md[k][j]; } else { gMd[k][j + 1] = Mtot - md[k][j]; }
                    for (int i = 0; i < 3; ++i) { gyd[k][j + 1][i] = +yd[k][j][i]; }
                    grd[k][j + 1] = +rd[k][j];
                    cntr[k][j] = cntd[k][j];
                    gxs[k][j] = +gxd[k][j];
                    for (int i = 0; i < 3; ++i) { ys[k][j][i] = +yd[k][j][i]; }
                    ms[k][j] = +md[k][j];
                }
                bf[k][j] = (hd[k][j + 1].v < hmax / T(10));
                if (bf[k][j]) {
                    bfail = true;
                    nd[k] = j + 1;
                    break;
                }
                ft0[k][j] = +ms[k][j];
                {
                    T ysv[3];
                    T k1v[3];
                    for (int i = 0; i < 3; ++i) { ysv[i] = ys[k][j][i].v; }
                    rr[k][j] = hydro_rhs(ft0[k][j].v, ysv, Mtot.v, gxs[k][j].v, dir, phase[k], k1v);
                    for (int i = 0; i < 3; ++i) { k1d[k][j][i] = k1v[i]; }
                }
                bfr[k][j] = magrathea_finite(rr[k][j].v);
                if (bfr[k][j]) { gx1[k][j] = +rr[k][j]; } else { gx1[k][j] = +gxs[k][j]; }
                bgd[k][j] = (magrathea_finite(rr[k][j].v) && magrathea_finite(k1d[k][j][0].v)
                             && magrathea_finite(k1d[k][j][1].v) && (dir > 0 || magrathea_finite(k1d[k][j][2].v)));
                if (!bgd[k][j]) {
                    sd[k][j + 1] = badfunc;
                    gxd[k][j + 1] = +gx1[k][j];
                    for (int i = 0; i < 3; ++i) { dyd[k][j + 1][i] = +dyd[k][j][i]; }
                } else {
                    {
                        T ysv[3];
                        T k1v[3];
                        T yfv[3];
                        T dfv[3];
                        for (int i = 0; i < 3; ++i) {
                            ysv[i] = ys[k][j][i].v;
                            k1v[i] = k1d[k][j][i].v;
                        }
                        gxd[k][j + 1] = rkf45_step(ft0[k][j].v, hd[k][j + 1].v, ysv, k1v, Mtot.v, gx1[k][j].v, dir,
                                                   phase[k], yfv, ed[k][j], dfv);
                        for (int i = 0; i < 3; ++i) {
                            yf[k][j][i] = yfv[i];
                            dff[k][j][i] = dfv[i];
                        }
                    }
                    for (int i = 0; i < 3; ++i) { dyd[k][j + 1][i] = +dff[k][j][i]; }
                    bfn[k][j] = (magrathea_finite(yf[k][j][0].v) && magrathea_finite(yf[k][j][1].v)
                                 && magrathea_finite(yf[k][j][2].v) && magrathea_finite(dff[k][j][0].v)
                                 && magrathea_finite(dff[k][j][1].v) && (dir > 0 || magrathea_finite(dff[k][j][2].v)));
                    if (!bfn[k][j]) {
                        sd[k][j + 1] = badfunc;
                    } else {
                        const T yvv[3] = {yf[k][j][0].v, yf[k][j][1].v, yf[k][j][2].v};
                        brj[k][j] = (rkf45_hnew(hd[k][j + 1].v, yvv, ed[k][j], ode_tol) < hd[k][j + 1].v);
                        if (brj[k][j]) { sd[k][j + 1] = failure; } else { sd[k][j + 1] = ok; }
                    }
                }
                bso[k][j] = (sd[k][j + 1] == ok);
                if (bso[k][j]) {
                    cntd[k][j + 1] = cntr[k][j] + 1;
                    md[k][j + 1] = ft0[k][j] + hd[k][j + 1];
                    for (int i = 0; i < 3; ++i) { yd[k][j + 1][i] = +yf[k][j][i]; }
                    npd[k][j + 1] = magrathea_find_phase(layer, yd[k][j + 1][1].v, yd[k][j + 1][2].v);
                    bnf[k][j] = (npd[k][j + 1] < 0);
                    if (bnf[k][j]) {
                        bfail = true;
                        nd[k] = j + 1;
                        break;
                    }
                    rd[k][j + 1] = eos_density(yd[k][j + 1][1].v, yd[k][j + 1][2].v, rd[k][j].v, npd[k][j + 1]);
                } else {
                    cntd[k][j + 1] = cntr[k][j];
                    md[k][j + 1] = +ms[k][j];
                    for (int i = 0; i < 3; ++i) { yd[k][j + 1][i] = +ys[k][j][i]; }
                    npd[k][j + 1] = npd[k][j];
                    rd[k][j + 1] = +rd[k][j];
                }
                if (!(hd[k][j + 1].v > hmax)) {
                    nd[k] = j + 1;
                    break;
                }
            }
            bfd[k] = bfail;
            if (bfail) {
                n = k + 1;
                break;
            }
        }
        bx[k] = (bpc[k] && sd[k][nd[k]] == ok && npd[k][nd[k]] != phase[k]);
        if (bx[k]) {
            const int q = (phase[k] > npd[k][nd[k]]) ? phase[k] : npd[k][nd[k]];
            if (layer == 0) {
                const bool line1 = T(12.8) * (gyd[k][nd[k]][1].v / T(1E10)) + T(2424)
                                   >= T(13.7) * (gyd[k][nd[k]][1].v / T(1E10)) + T(2328);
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
            if (bd) { mb0[k] = +gMd[k][nd[k]]; } else { mb0[k] = Mtot - gMd[k][nd[k]]; }
            hc[k] = md[k][nd[k]] - mb0[k];
            g0[k] = cP[k] * (gyd[k][nd[k]][1] / T(1E10)) + cT[k] * gyd[k][nd[k]][2]
                    + cTT[k] * gyd[k][nd[k]][2] * gyd[k][nd[k]][2] + c0[k];
            gb0[k] = +grd[k][nd[k]];
            {
                T gyv[3];
                T kbv[3];
                for (int i = 0; i < 3; ++i) { gyv[i] = gyd[k][nd[k]][i].v; }
                rb[k] = hydro_rhs(mb0[k].v, gyv, Mtot.v, gb0[k].v, dir, phase[k], kbv);
                for (int i = 0; i < 3; ++i) { kb[k][i] = kbv[i]; }
            }
            bfb[k] = magrathea_finite(rb[k].v);
            if (bfb[k]) { gb1[k] = +rb[k]; } else { gb1[k] = +gb0[k]; }
            {
                T gyv[3];
                T kbv[3];
                T yev[3];
                T dev[3];
                for (int i = 0; i < 3; ++i) {
                    gyv[i] = gyd[k][nd[k]][i].v;
                    kbv[i] = kb[k][i].v;
                }
                gb2[k] = rkf45_step(mb0[k].v, hc[k].v, gyv, kbv, Mtot.v, gb1[k].v, dir, phase[k], yev, ee[k], dev);
                for (int i = 0; i < 3; ++i) {
                    ye[k][i] = yev[i];
                    de[k][i] = dev[i];
                }
            }
            g1[k] = cP[k] * (ye[k][1] / T(1E10)) + cT[k] * ye[k][2] + cTT[k] * ye[k][2] * ye[k][2] + c0[k];
            bbr[k] = (magrathea_finite(g1[k].v)
                      && ((g0[k].v < T(0) && g1[k].v > T(0)) || (g0[k].v > T(0) && g1[k].v < T(0))));
            if (bbr[k]) {
                sN[k][0] = g0[k] / (g0[k] - g1[k]);
                sh[k][0] = sN[k][0] * hc[k];
                {
                    T gyv[3];
                    T kbv[3];
                    T ybv[3];
                    T dbv[3];
                    for (int i = 0; i < 3; ++i) {
                        gyv[i] = gyd[k][nd[k]][i].v;
                        kbv[i] = kb[k][i].v;
                    }
                    gbN[k][0] = rkf45_step(mb0[k].v, sh[k][0].v, gyv, kbv, Mtot.v, gb2[k].v, dir, phase[k], ybv,
                                           eb[k][0], dbv);
                    for (int i = 0; i < 3; ++i) {
                        yb[k][0][i] = ybv[i];
                        db[k][0][i] = dbv[i];
                    }
                }
                gs[k][0] = cP[k] * (yb[k][0][1] / T(1E10)) + cT[k] * yb[k][0][2]
                           + cTT[k] * yb[k][0][2] * yb[k][0][2] + c0[k];
                nN[k] = nb_max;
                for (int nb = 0; nb < nb_max; ++nb) {
                    const T size = aad::abs(cP[k] * (yb[k][nb][1].v / T(1E10))) + aad::abs(cT[k] * yb[k][nb][2].v)
                                   + aad::abs(cTT[k] * yb[k][nb][2].v * yb[k][nb][2].v) + aad::abs(c0[k]);
                    if (!(aad::abs(gs[k][nb].v) > T(g_rel) * size)) {
                        nN[k] = nb;
                        break;
                    }
                    slope[k][nb] = hc[k] * (cP[k] * (db[k][nb][1] / T(1E10))
                                            + (cT[k] + (T(2) * cTT[k]) * yb[k][nb][2]) * db[k][nb][2]);
                    sN[k][nb + 1] = aad::min(aad::max(sN[k][nb] - gs[k][nb] / slope[k][nb], T(0)), T(1));
                    sh[k][nb + 1] = sN[k][nb + 1] * hc[k];
                    {
                        T gyv[3];
                        T kbv[3];
                        T ybv[3];
                        T dbv[3];
                        for (int i = 0; i < 3; ++i) {
                            gyv[i] = gyd[k][nd[k]][i].v;
                            kbv[i] = kb[k][i].v;
                        }
                        gbN[k][nb + 1] = rkf45_step(mb0[k].v, sh[k][nb + 1].v, gyv, kbv, Mtot.v, gbN[k][nb].v, dir,
                                                    phase[k], ybv, eb[k][nb + 1], dbv);
                        for (int i = 0; i < 3; ++i) {
                            yb[k][nb + 1][i] = ybv[i];
                            db[k][nb + 1][i] = dbv[i];
                        }
                    }
                    gs[k][nb + 1] = cP[k] * (yb[k][nb + 1][1] / T(1E10)) + cT[k] * yb[k][nb + 1][2]
                                    + cTT[k] * yb[k][nb + 1][2] * yb[k][nb + 1][2] + c0[k];
                }
                mc[k] = mb0[k] + sN[k][nN[k]] * hc[k];
                for (int i = 0; i < 3; ++i) {
                    yc[k][i] = +yb[k][nN[k]][i];
                    dc[k][i] = +db[k][nN[k]][i];
                }
                rc[k] = eos_density(yc[k][1].v, yc[k][2].v, rd[k][nd[k]].v, npd[k][nd[k]]);
            }
        }
        phase[k + 1] = bpc[k] ? npd[k][nd[k]] : phase[k];
        bcut[k] = (bx[k] && bbr[k]);
        if (bcut[k]) {
            m[k + 1] = +mc[k];
            for (int i = 0; i < 3; ++i) {
                y[k + 1][i] = +yc[k][i];
                dydt[k + 1][i] = +dc[k][i];
            }
            count[k + 1] = 1;
            rhot[k + 1] = +rc[k];
        } else {
            m[k + 1] = +md[k][nd[k]];
            for (int i = 0; i < 3; ++i) {
                y[k + 1][i] = +yd[k][nd[k]][i];
                dydt[k + 1][i] = +dyd[k][nd[k]][i];
            }
            count[k + 1] = cntd[k][nd[k]];
            rhot[k + 1] = +rd[k][nd[k]];
        }
        h[k + 1] = +hd[k][nd[k]];
        pM[k + 1] = gMd[k][nd[k]].v;
        pP[k + 1] = gyd[k][nd[k]][1].v;
        pT[k + 1] = gyd[k][nd[k]][2].v;
        if (bd) { gM[k + 1] = +m[k + 1]; } else { gM[k + 1] = Mtot - m[k + 1]; }
        for (int i = 0; i < 3; ++i) { gy[k + 1][i] = +y[k + 1][i]; }
        grho[k + 1] = +rhot[k + 1];
        gx[k + 1] = +rhot[k + 1];
    }
    if (bfail) {
        for (int i = 0; i < 4; ++i) {
            out[i] = T(NAN);
            ctl[i] = T(NAN);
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
        for (int i = 3; i >= 0; --i) { adj(out[i]) = T(NAN); }
    } else {
        adj(out[3]) = +y[n][2];
        adj(out[2]) = +y[n][1];
        adj(out[1]) = +y[n][0];
        adj(out[0]) = +m[n];
    }
    for (int k = n - 1; k >= 0; --k) {
        if (bok[k] && !bnp[k]) {
            if (!bfd[k]) {
                adj(gx[k + 1]) = +rhot[k + 1];
                adj(grho[k + 1]) = +rhot[k + 1];
                for (int i = 2; i >= 0; --i) { adj(gy[k + 1][i]) = +y[k + 1][i]; }
                if (bd) { adj(gM[k + 1]) = +m[k + 1]; } else { adj(gM[k + 1]) = Mtot - m[k + 1]; }
                adj(h[k + 1]) = +hd[k][nd[k]];
                if (bcut[k]) {
                    adj(rhot[k + 1]) = +rc[k];
                    for (int i = 2; i >= 0; --i) {
                        adj(dydt[k + 1][i]) = +dc[k][i];
                        adj(y[k + 1][i]) = +yc[k][i];
                    }
                    adj(m[k + 1]) = +mc[k];
                } else {
                    adj(rhot[k + 1]) = +rd[k][nd[k]];
                    for (int i = 2; i >= 0; --i) {
                        adj(dydt[k + 1][i]) = +dyd[k][nd[k]][i];
                        adj(y[k + 1][i]) = +yd[k][nd[k]][i];
                    }
                    adj(m[k + 1]) = +md[k][nd[k]];
                }
                if (bx[k]) {
                    if (bbr[k]) {
                        eos_density_adj(yc[k][1], yc[k][2], rd[k][nd[k]], npd[k][nd[k]], rc[k]);
                        for (int i = 2; i >= 0; --i) {
                            adj(dc[k][i]) = +db[k][nN[k]][i];
                            adj(yc[k][i]) = +yb[k][nN[k]][i];
                        }
                        adj(mc[k]) = mb0[k] + sN[k][nN[k]] * hc[k];
                        for (int nb = nN[k] - 1; nb >= 0; --nb) {
                            adj(gs[k][nb + 1]) = cP[k] * (yb[k][nb + 1][1] / T(1E10)) + cT[k] * yb[k][nb + 1][2]
                                                 + cTT[k] * yb[k][nb + 1][2] * yb[k][nb + 1][2] + c0[k];
                            rkf45_step_adj(mb0[k], sh[k][nb + 1], gyd[k][nd[k]], kb[k], Mtot, gbN[k][nb], dir, phase[k],
                                           yb[k][nb + 1], eb[k][nb + 1], db[k][nb + 1], gbN[k][nb + 1]);
                            adj(sh[k][nb + 1]) = sN[k][nb + 1] * hc[k];
                            adj(sN[k][nb + 1]) = aad::min(aad::max(sN[k][nb] - gs[k][nb] / slope[k][nb], T(0)), T(1));
                            adj(slope[k][nb]) = hc[k] * (cP[k] * (db[k][nb][1] / T(1E10))
                                                         + (cT[k] + (T(2) * cTT[k]) * yb[k][nb][2]) * db[k][nb][2]);
                        }
                        adj(gs[k][0]) = cP[k] * (yb[k][0][1] / T(1E10)) + cT[k] * yb[k][0][2]
                                        + cTT[k] * yb[k][0][2] * yb[k][0][2] + c0[k];
                        rkf45_step_adj(mb0[k], sh[k][0], gyd[k][nd[k]], kb[k], Mtot, gb2[k], dir, phase[k], yb[k][0],
                                       eb[k][0], db[k][0], gbN[k][0]);
                        adj(sh[k][0]) = sN[k][0] * hc[k];
                        adj(sN[k][0]) = g0[k] / (g0[k] - g1[k]);
                    }
                    adj(g1[k]) = cP[k] * (ye[k][1] / T(1E10)) + cT[k] * ye[k][2] + cTT[k] * ye[k][2] * ye[k][2] + c0[k];
                    rkf45_step_adj(mb0[k], hc[k], gyd[k][nd[k]], kb[k], Mtot, gb1[k], dir, phase[k], ye[k], ee[k], de[k],
                                   gb2[k]);
                    if (bfb[k]) { adj(gb1[k]) = +rb[k]; } else { adj(gb1[k]) = +gb0[k]; }
                    hydro_rhs_adj(mb0[k], gyd[k][nd[k]], Mtot, gb0[k], dir, phase[k], kb[k], rb[k]);
                    adj(gb0[k]) = +grd[k][nd[k]];
                    adj(g0[k]) = cP[k] * (gyd[k][nd[k]][1] / T(1E10)) + cT[k] * gyd[k][nd[k]][2]
                                 + cTT[k] * gyd[k][nd[k]][2] * gyd[k][nd[k]][2] + c0[k];
                    adj(hc[k]) = md[k][nd[k]] - mb0[k];
                    if (bd) { adj(mb0[k]) = +gMd[k][nd[k]]; } else { adj(mb0[k]) = Mtot - gMd[k][nd[k]]; }
                }
            }
            if (bdo[k]) {
                for (int j = nd[k] - 1; j >= 0; --j) {
                    if (!bf[k][j]) {
                        if (bso[k][j]) {
                            if (!bnf[k][j]) {
                                eos_density_adj(yd[k][j + 1][1], yd[k][j + 1][2], rd[k][j], npd[k][j + 1], rd[k][j + 1]);
                            }
                            for (int i = 2; i >= 0; --i) { adj(yd[k][j + 1][i]) = +yf[k][j][i]; }
                            adj(md[k][j + 1]) = ft0[k][j] + hd[k][j + 1];
                        } else {
                            adj(rd[k][j + 1]) = +rd[k][j];
                            for (int i = 2; i >= 0; --i) { adj(yd[k][j + 1][i]) = +ys[k][j][i]; }
                            adj(md[k][j + 1]) = +ms[k][j];
                        }
                        if (!bgd[k][j]) {
                            for (int i = 2; i >= 0; --i) { adj(dyd[k][j + 1][i]) = +dyd[k][j][i]; }
                            adj(gxd[k][j + 1]) = +gx1[k][j];
                        } else {
                            for (int i = 2; i >= 0; --i) { adj(dyd[k][j + 1][i]) = +dff[k][j][i]; }
                            rkf45_step_adj(ft0[k][j], hd[k][j + 1], ys[k][j], k1d[k][j], Mtot, gx1[k][j], dir, phase[k],
                                           yf[k][j], ed[k][j], dff[k][j], gxd[k][j + 1]);
                        }
                        if (bfr[k][j]) { adj(gx1[k][j]) = +rr[k][j]; } else { adj(gx1[k][j]) = +gxs[k][j]; }
                        hydro_rhs_adj(ft0[k][j], ys[k][j], Mtot, gxs[k][j], dir, phase[k], k1d[k][j], rr[k][j]);
                        adj(ft0[k][j]) = +ms[k][j];
                    }
                    if (bz[k][j]) {
                        adj(grd[k][j + 1]) = +grd[k][j];
                        for (int i = 2; i >= 0; --i) { adj(gyd[k][j + 1][i]) = +gyd[k][j][i]; }
                        adj(gMd[k][j + 1]) = +gMd[k][j];
                        if (bd) { adj(ms[k][j]) = +gMd[k][j]; } else { adj(ms[k][j]) = Mtot - gMd[k][j]; }
                        for (int i = 2; i >= 0; --i) { adj(ys[k][j][i]) = +gyd[k][j][i]; }
                        adj(gxs[k][j]) = +grd[k][j];
                    } else {
                        adj(ms[k][j]) = +md[k][j];
                        for (int i = 2; i >= 0; --i) { adj(ys[k][j][i]) = +yd[k][j][i]; }
                        adj(gxs[k][j]) = +gxd[k][j];
                        adj(grd[k][j + 1]) = +rd[k][j];
                        for (int i = 2; i >= 0; --i) { adj(gyd[k][j + 1][i]) = +yd[k][j][i]; }
                        if (bd) { adj(gMd[k][j + 1]) = +md[k][j]; } else { adj(gMd[k][j + 1]) = Mtot - md[k][j]; }
                    }
                    if (bh[k][j]) { adj(hd[k][j + 1]) = hd[k][j] / T(2); } else { adj(hd[k][j + 1]) = +hd[k][j]; }
                }
            }
            if (bdo[k]) { adj(hd[k][0]) = dmv[k]; } else { adj(hd[k][0]) = +he[k]; }
            adj(grd[k][0]) = +grho[k];
            for (int i = 2; i >= 0; --i) { adj(gyd[k][0][i]) = +gy[k][i]; }
            adj(gMd[k][0]) = +gM[k];
            adj(gxd[k][0]) = +gxe[k];
            eos_density_adj(yd[k][0][1], yd[k][0][2], rhot[k], npd[k][0], rd[k][0]);
        }
        if (!bok[k]) {
            if (brt[k]) {
                adj(grho[k + 1]) = +grho[k];
                adj(gM[k + 1]) = +gM[k];
                adj(gx[k + 1]) = +gxe[k];
                adj(rhot[k + 1]) = +rhot[k];
                for (int i = 2; i >= 0; --i) {
                    adj(gy[k + 1][i]) = +gy[k][i];
                    adj(dydt[k + 1][i]) = +dydt[k][i];
                    adj(y[k + 1][i]) = +y[k][i];
                }
                adj(m[k + 1]) = +m[k];
                adj(h[k + 1]) = h[k].v / T(2);
            }
        }
        if (bok[k]) {
            for (int i = 2; i >= 0; --i) {
                adj(dyd[k][0][i]) = +d1[k][i];
                adj(yd[k][0][i]) = +y1[k][i];
            }
            adj(he[k]) = T(hn[k]);
            adj(md[k][0]) = +tn[k];
        }
        evolve_step_adj(m[k], y[k], h[k], m_end, dydt[k], rs[k], gx[k], Mtot, ode_tol, dir, phase[k], y1[k], d1[k], tn[k],
                        hn[k], st[k], gxe[k]);
    }
    for (int i = 2; i >= 0; --i) { adj(dydt[0][i]) = T(0); }
    adj(grho[0]) = +rho0;
    for (int i = 2; i >= 0; --i) { adj(gy[0][i]) = +y0[i]; }
    if (bd) { adj(gM[0]) = +m0; } else { adj(gM[0]) = Mtot - m0; }
    adj(gx[0]) = +rho0;
    adj(rhot[0]) = +rho0;
    adj(h[0]) = +h0;
    for (int i = 2; i >= 0; --i) { adj(y[0][i]) = +y0[i]; }
    adj(m[0]) = +m0;
}
