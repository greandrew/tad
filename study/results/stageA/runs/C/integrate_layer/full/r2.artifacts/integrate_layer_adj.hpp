// src/adjoint/integrate_layer_adj.hpp — adjoint of src/forward/tierC/integrate_layer.hpp::integrate_layer (derived via derive-adjoint).
// Host only (AAD_HOST, registry profile = "host"): the layer loop and the backup loop have no cap (R5 host-only form,
// std::deque storage, executed counts recorded in n and nd[i]); the boundary Newton solve is the bounded form under the
// forward's cap nb_max (count nn[i]). m0, y0[0..2], h0, rho0, m_end and Mtot are differentiated pure inputs (y0 never
// assigned); P_stop and ode_tol are R7 (plain T), dir, layer and phase0 control integers, all in their forward
// positions. out[0..3] are pure output slots written once on each exit; ctl[0..3] are non-differentiated outputs (§4,
// R7): plain T&, set from .v, no reverse statement.
// SSA key (statement numbers used on the TBR line). Loop state version i is the state at the start of layer-loop
// iteration i; version j of a backup loop (D) is its state at the start of backup iteration j.
//  0 hmax (R7), bdir = (dir > 0) recorded once (R4) for every `(dir > 0) ? … : …` on an S
//  1 m[0] = +m0, y[0][k] = +y0[k], h[0] = +h0, rt[0] = +rho0 (rhot), gx[0] = +rho0, ph[0] = phase0
//  2 gM[0] = bdir ? +m0 : Mtot - m0, gy[0][k] = +y0[k], gr[0] = +rho0 (grho), pM/pP/pT[0] from .v (R7), cn[0] = 0
//    (count), dy[0][k] = T(0) (dydt)
//  3 layer loop i: the while test on m[i].v, y[i][1].v; n = i when it fails
//  4 evolve_step on values: gxe[i] (the returned guess), ye[i][k], de[i][k], te[i] (output slots, the forward's y1,
//    d1, tn), hne[i], ste[i] plain (R7); reu[i] = (cn[i] > 0)
//  5 bok[i] = (status == ok)
//  6 npA[i] = find_phase on ye[i] values, bnf[i] = (npA[i] < 0)
//  7 rtA[i] = eos_density(ye[i][1], ye[i][2], rt[i], npA[i])
//  8 bpc[i] = (npA[i] != ph[i]); dmv plain T (R7), bbk[i] = (dmv > hmax)
//  9 D version 0 = the state after 4-7: mD, yD, gxD, gMD, gyD, grD, rtD, dyD value copies; hD[i][0] = bbk ? dmv : hne,
//    npD, stD, cnD, pMD/pPD/pTD plain
// 10 D loop j: a hD[i][j+1] plain (halving); b brs[i][j] restore | grid arm: cR, gxR, yR, mR, gMD[j+1], gyD[j+1],
//    grD[j+1], pMD..[j+1]; c bsm[i][j] (h < hmax/10, failure exit); d rF, k1F = hydro_rhs(mR, yR, Mtot, gxR);
//    e brf[i][j]: gx3 = +rF | +gxR; f bb1[i][j] badfunc arm: version j+1 copies; g else hf = T(h), gxD[j+1], y1F,
//    eF, dyD[j+1] = rkf45_step(mR, hf, yR, k1F, Mtot, gx3), acc[i][j]: mD[j+1] = mR + T(h), yD[j+1] = +y1F | copies;
//    h acc: npD[j+1], bnD[i][j] (failure exit), rtD[j+1] = eos_density(...) | copies; i exits: fD[i], nd[i] = j + 1
// 11 bbk false: fD[i] = false, nd[i] = 0; bcr[i] = (stD == ok && npD != ph) at version nd[i]; cP, cT, cTT, c0 (R7)
// 12 mb0[i] = bdir ? +gMD : Mtot - gMD, hc[i] = mD - mb0[i], gg0[i] = g(gyD), gb0[i] = +grD (version nd[i])
// 13 rb[i], kb[i][k] = hydro_rhs(mb0, gyD, Mtot, gb0); brb[i]: gb1[i] = +rb | +gb0
// 14 gb2[i], yc[i][k], ec[i][k], dc[i][k] = rkf45_step(mb0, hc, gyD, kb, Mtot, gb1); gg1[i] = g(yc); bbr[i] bracket
// 15 sN[i][0] = chord, hsN[i][0] = sN * hc, gbN, ybN, ebN, dbN [i][0] = rkf45_step(..., gb2), gsN[i][0] = g(ybN)
// 16 Newton nb (bounded, nn[i]): size plain; slN[i][nb], sN[i][nb+1], hsN[i][nb+1], gbN/ybN/ebN/dbN[i][nb+1] =
//    rkf45_step(..., gbN[i][nb]), gsN[i][nb+1]
// 17 bpc, !fD: version i+1: bbr: m = mb0 + sN hc, y = +ybN, dy = +dbN, cn = 1, rt = eos_density(y[i+1], rtD) |
//    copies of D version nd[i]; ph = npD, h[i+1] = T(hD), pM.. from gMD, gyD
// 18 !bpc: version i+1 copies of te, ye, de, rtA; cn = 1, ph = ph[i], h[i+1] = T(hne[i]), pM.. from gM[i], gy[i]
// 19 !bok: brt[i] (retry); version i+1 copies of version i (gx from gxe[i]), h[i+1] = T(h[i].v / 2), cn = 0
// 20 fl[i] (failure exit), bng[i] = bok && !fl: new grid point gM[i+1], gy[i+1], gr[i+1], gx[i+1]; n = i + 1 on fl
// 21 failed = (n > 0 && fl[n-1]): out[k] = T(NAN) | out = +m[n], +y[n][k]; ctl from .v
// The forward's break / continue exits are per-iteration recorded bools (bok, brt, bnf, bpc, fD, bsm, bnD) with one
// exit test at the end of each body. `m = tn; y = y1; dydt = d1;` after evolve_step, `const S t0 = m;` and
// `dydt = d1` after rkf45_step are copy-propagated (the output slots are the new versions). The step length after the
// first evolve_step is not differentiated (forward: `S(aad::value(...))`), so its values are plain T (hne, hD) and
// the ad<T> slots h[i] (i >= 1) and hf[i][j] only carry them into evolve_step_adj / rkf45_step_adj as constants
// (evolve_step_adj's T(hn) precedent). status is not loop-carried across layer iterations (evolve_step sets it
// before any read), so it is ste[i] and stD[i][j]. Composite calls (§4): evolve_step, hydro_rhs, rkf45_step,
// eos_density on values with plain-T value views for array arguments, their _adj at the mirrored positions;
// rkf45_hnew and magrathea_find_phase / magrathea_finite on values only (control).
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
    // TBR: hmax (stmt 0) R7 constant; bdir (stmt 0) recorded once (R4); m[i], y[i][k], h[i], rt[i], gx[i], gM[i], gy[i][k], gr[i], dy[i][k] (stmts 1-2, 17-20) stored per iteration (R5); ph[i], cn[i], pM[i], pP[i], pT[i] (stmts 1-2, 17-19) plain per-iteration storage (R7); n (stmts 3, 20) recorded (R5); reu[i], hne[i], ste[i] (stmt 4) plain per-iteration storage (R7), hne[i] and ste[i] rewritten identically by evolve_step_adj; yv[k], dv[k], ye_v[k], de_v[k], te_v (stmt 4) plain-T value views (R7), forward sweep only; gxe[i], ye[i][k], de[i][k], te[i] (stmt 4) stored per iteration (R5), recomputed identically by evolve_step_adj; bok[i] (stmt 5) recorded per iteration (R4); npA[i] (stmt 6) plain per-iteration storage (R7); bnf[i] (stmt 6) recorded per iteration (R4); rtA[i] (stmt 7) stored per iteration (R5), recomputed identically by eos_density_adj; bpc[i], bbk[i] (stmt 8) recorded per iteration (R4); dmv (stmt 8) plain-T body local (R7), forward sweep only; mD[i][j], yD[i][j][k], gxD[i][j], gMD[i][j], gyD[i][j][k], grD[i][j], rtD[i][j], dyD[i][j][k] (stmts 9-10) stored per backup iteration (R5); hD[i][j], npD[i][j], stD[i][j], cnD[i][j], pMD[i][j], pPD[i][j], pTD[i][j] (stmts 9-10) plain per-backup-iteration storage (R7); brs[i][j], bsm[i][j], brf[i][j], bb1[i][j], acc[i][j], bnD[i][j] (stmt 10) recorded per backup iteration (R4); cR[i][j] (stmt 10) plain per-backup-iteration storage (R7); mR[i][j], yR[i][j][k], gxR[i][j], gx3[i][j], hf[i][j] (stmt 10) stored per backup iteration (R5); rF[i][j], k1F[i][j][k] (stmt 10) stored per backup iteration (R5), recomputed identically by hydro_rhs_adj, k1F adjoint collected from rkf45_step_adj first; y1F[i][j][k] (stmt 10) stored per backup iteration (R5), recomputed identically by rkf45_step_adj; eF[i][j][k] (stmt 10) plain per-backup-iteration storage (R7), rewritten identically by rkf45_step_adj; yRv[k], k1v[k], y1v[k], d1v[k], yv1[k], bb2 (stmt 10) plain-T body locals (R7), forward sweep only; nd[i] (stmts 10-11) recorded (R5); fD[i] (stmts 10-11) recorded per iteration (R4); bcr[i] (stmt 11) recorded per iteration (R4); cP[i], cT[i], cTT[i], c0[i] (stmt 11) R7 per-iteration storage; q, line1 (stmt 11) control body locals, forward sweep only; mb0[i], hc[i], gg0[i], gb0[i] (stmt 12) stored per iteration (R5); rb[i], kb[i][k] (stmt 13) stored per iteration (R5), recomputed identically by hydro_rhs_adj, kb adjoint collected from every rkf45_step_adj first; brb[i] (stmt 13) recorded per iteration (R4); gb1[i] (stmt 13) stored per iteration (R5); gb2[i], yc[i][k], dc[i][k] (stmt 14) stored per iteration (R5), recomputed identically by rkf45_step_adj; ec[i][k] (stmt 14) plain per-iteration storage (R7), rewritten identically by rkf45_step_adj; gg1[i] (stmt 14) stored per iteration (R5); bbr[i] (stmt 14) recorded per iteration (R4); gyv[k], kbv[k], ycv[k], dcv[k], ybv[k], dbv[k] (stmts 13-16) plain-T value views (R7), forward sweep only; sN[i][nb], hsN[i][nb], gsN[i][nb], slN[i][nb] (stmts 15-16) stored per Newton iteration (R5); gbN[i][nb], ybN[i][nb][k], dbN[i][nb][k] (stmts 15-16) stored per Newton iteration (R5), recomputed identically by rkf45_step_adj; ebN[i][nb][k] (stmts 15-16) plain per-Newton-iteration storage (R7), rewritten identically by rkf45_step_adj; size (stmt 16) plain-T body local (R7), forward sweep only; nn[i] (stmt 16) recorded (R5); brt[i] (stmt 19) recorded per iteration (R4); fl[i], bng[i] (stmt 20) recorded per iteration (R4); failed (stmt 21) recorded once (R4); no external state updated, no snapshot
    // ARGS: m0 private; y0 private; h0 private; rho0 private; m_end private; Mtot private; out private
    // ---- forward sweep ----
    constexpr double ME = 5.9722E27;
    constexpr int ok = 0;
    constexpr int failure = 1;
    constexpr int badfunc = 2;
    constexpr int nb_max = 8;
    constexpr double g_rel = 1e-13;
    const T hmax = T(ME) * ode_tol;
    const bool bdir = (dir > 0);
    // layer-loop state, version i
    std::deque<aad::ad<T>> m(1);
    std::deque<aad::ad<T>[3]> y(1);
    std::deque<aad::ad<T>> h(1);
    std::deque<aad::ad<T>> rt(1);
    std::deque<aad::ad<T>> gx(1);
    std::deque<aad::ad<T>> gM(1);
    std::deque<aad::ad<T>[3]> gy(1);
    std::deque<aad::ad<T>> gr(1);
    std::deque<aad::ad<T>[3]> dy(1);
    std::deque<int> ph(1);
    std::deque<int> cn(1);
    std::deque<T> pM(1);
    std::deque<T> pP(1);
    std::deque<T> pT(1);
    // layer-loop iteration i
    std::deque<int> reu;
    std::deque<aad::ad<T>> gxe;
    std::deque<aad::ad<T>[3]> ye;
    std::deque<aad::ad<T>[3]> de;
    std::deque<aad::ad<T>> te;
    std::deque<T> hne;
    std::deque<int> ste;
    std::deque<bool> bok;
    std::deque<bool> brt;
    std::deque<int> npA;
    std::deque<bool> bnf;
    std::deque<aad::ad<T>> rtA;
    std::deque<bool> bpc;
    std::deque<bool> bbk;
    std::deque<int> nd;
    std::deque<bool> fD;
    std::deque<bool> bcr;
    std::deque<double> cP;
    std::deque<double> cT;
    std::deque<double> cTT;
    std::deque<double> c0;
    std::deque<aad::ad<T>> mb0;
    std::deque<aad::ad<T>> hc;
    std::deque<aad::ad<T>> gg0;
    std::deque<aad::ad<T>> gb0;
    std::deque<aad::ad<T>> rb;
    std::deque<aad::ad<T>[3]> kb;
    std::deque<bool> brb;
    std::deque<aad::ad<T>> gb1;
    std::deque<aad::ad<T>> gb2;
    std::deque<aad::ad<T>[3]> yc;
    std::deque<T[3]> ec;
    std::deque<aad::ad<T>[3]> dc;
    std::deque<aad::ad<T>> gg1;
    std::deque<bool> bbr;
    std::deque<aad::ad<T>[nb_max + 1]> sN;
    std::deque<aad::ad<T>[nb_max + 1]> hsN;
    std::deque<aad::ad<T>[nb_max + 1]> gbN;
    std::deque<aad::ad<T>[nb_max + 1][3]> ybN;
    std::deque<T[nb_max + 1][3]> ebN;
    std::deque<aad::ad<T>[nb_max + 1][3]> dbN;
    std::deque<aad::ad<T>[nb_max + 1]> gsN;
    std::deque<aad::ad<T>[nb_max]> slN;
    std::deque<int> nn;
    std::deque<bool> fl;
    std::deque<bool> bng;
    // backup-loop state, version [i][j]
    std::deque<std::deque<aad::ad<T>>> mD;
    std::deque<std::deque<aad::ad<T>[3]>> yD;
    std::deque<std::deque<aad::ad<T>>> gxD;
    std::deque<std::deque<aad::ad<T>>> gMD;
    std::deque<std::deque<aad::ad<T>[3]>> gyD;
    std::deque<std::deque<aad::ad<T>>> grD;
    std::deque<std::deque<aad::ad<T>>> rtD;
    std::deque<std::deque<aad::ad<T>[3]>> dyD;
    std::deque<std::deque<T>> hD;
    std::deque<std::deque<int>> npD;
    std::deque<std::deque<int>> stD;
    std::deque<std::deque<int>> cnD;
    std::deque<std::deque<T>> pMD;
    std::deque<std::deque<T>> pPD;
    std::deque<std::deque<T>> pTD;
    // backup-loop iteration [i][j]
    std::deque<std::deque<bool>> brs;
    std::deque<std::deque<int>> cR;
    std::deque<std::deque<aad::ad<T>>> gxR;
    std::deque<std::deque<aad::ad<T>[3]>> yR;
    std::deque<std::deque<aad::ad<T>>> mR;
    std::deque<std::deque<bool>> bsm;
    std::deque<std::deque<aad::ad<T>>> rF;
    std::deque<std::deque<aad::ad<T>[3]>> k1F;
    std::deque<std::deque<bool>> brf;
    std::deque<std::deque<aad::ad<T>>> gx3;
    std::deque<std::deque<bool>> bb1;
    std::deque<std::deque<aad::ad<T>>> hf;
    std::deque<std::deque<aad::ad<T>[3]>> y1F;
    std::deque<std::deque<T[3]>> eF;
    std::deque<std::deque<bool>> acc;
    std::deque<std::deque<bool>> bnD;
    int n = 0;
    m[0] = +m0;
    for (int k = 0; k < 3; ++k) { y[0][k] = +y0[k]; }
    h[0] = +h0;
    rt[0] = +rho0;
    gx[0] = +rho0;
    ph[0] = phase0;
    if (bdir) { gM[0] = +m0; } else { gM[0] = Mtot - m0; }
    for (int k = 0; k < 3; ++k) { gy[0][k] = +y0[k]; }
    gr[0] = +rho0;
    pM[0] = gM[0].v;
    pP[0] = y0[1].v;
    pT[0] = y0[2].v;
    cn[0] = 0;
    for (int k = 0; k < 3; ++k) { dy[0][k] = T(0); }
    for (int i = 0; ; ++i) {
        if (!(m[i].v < m_end.v && (bdir ? (y[i][1].v > P_stop) : (y[i][1].v < P_stop)))) { n = i; break; }
        m.emplace_back();  y.emplace_back();  h.emplace_back();  rt.emplace_back();  gx.emplace_back();
        gM.emplace_back();  gy.emplace_back();  gr.emplace_back();  dy.emplace_back();  ph.emplace_back();
        cn.emplace_back();  pM.emplace_back();  pP.emplace_back();  pT.emplace_back();
        reu.emplace_back();  gxe.emplace_back();  ye.emplace_back();  de.emplace_back();  te.emplace_back();
        hne.emplace_back();  ste.emplace_back();  bok.emplace_back();  brt.emplace_back();  npA.emplace_back();
        bnf.emplace_back();  rtA.emplace_back();  bpc.emplace_back();  bbk.emplace_back();  nd.emplace_back();
        fD.emplace_back();  bcr.emplace_back();  cP.emplace_back();  cT.emplace_back();  cTT.emplace_back();
        c0.emplace_back();  mb0.emplace_back();  hc.emplace_back();  gg0.emplace_back();  gb0.emplace_back();
        rb.emplace_back();  kb.emplace_back();  brb.emplace_back();  gb1.emplace_back();  gb2.emplace_back();
        yc.emplace_back();  ec.emplace_back();  dc.emplace_back();  gg1.emplace_back();  bbr.emplace_back();
        sN.emplace_back();  hsN.emplace_back();  gbN.emplace_back();  ybN.emplace_back();  ebN.emplace_back();
        dbN.emplace_back();  gsN.emplace_back();  slN.emplace_back();  nn.emplace_back();  fl.emplace_back();
        bng.emplace_back();
        mD.emplace_back();  yD.emplace_back();  gxD.emplace_back();  gMD.emplace_back();  gyD.emplace_back();
        grD.emplace_back();  rtD.emplace_back();  dyD.emplace_back();  hD.emplace_back();  npD.emplace_back();
        stD.emplace_back();  cnD.emplace_back();  pMD.emplace_back();  pPD.emplace_back();  pTD.emplace_back();
        brs.emplace_back();  cR.emplace_back();  gxR.emplace_back();  yR.emplace_back();  mR.emplace_back();
        bsm.emplace_back();  rF.emplace_back();  k1F.emplace_back();  brf.emplace_back();  gx3.emplace_back();
        bb1.emplace_back();  hf.emplace_back();  y1F.emplace_back();  eF.emplace_back();  acc.emplace_back();
        bnD.emplace_back();
        T yv[3];
        T dv[3];
        T ye_v[3];
        T de_v[3];
        T te_v;
        for (int k = 0; k < 3; ++k) { yv[k] = y[i][k].v; }
        for (int k = 0; k < 3; ++k) { dv[k] = dy[i][k].v; }
        reu[i] = (cn[i] > 0) ? 1 : 0;
        gxe[i] = evolve_step(m[i].v, yv, h[i].v, m_end.v, dv, reu[i], gx[i].v, Mtot.v, ode_tol, dir, ph[i], ye_v, de_v,
                             te_v, hne[i], ste[i]);
        for (int k = 0; k < 3; ++k) { ye[i][k] = ye_v[k]; }
        for (int k = 0; k < 3; ++k) { de[i][k] = de_v[k]; }
        te[i] = te_v;
        bok[i] = (ste[i] == ok);
        if (bok[i]) {
            npA[i] = magrathea_find_phase(layer, ye[i][1].v, ye[i][2].v);
            bnf[i] = (npA[i] < 0);
            if (!bnf[i]) {
                rtA[i] = eos_density(ye[i][1].v, ye[i][2].v, rt[i].v, npA[i]);
                bpc[i] = (npA[i] != ph[i]);
                if (bpc[i]) {
                    const T dmv = bdir ? te[i].v - gM[i].v : gM[i].v - Mtot.v + te[i].v;
                    bbk[i] = (dmv > hmax);
                    mD[i].emplace_back();  yD[i].emplace_back();  gxD[i].emplace_back();  gMD[i].emplace_back();
                    gyD[i].emplace_back();  grD[i].emplace_back();  rtD[i].emplace_back();  dyD[i].emplace_back();
                    hD[i].emplace_back();  npD[i].emplace_back();  stD[i].emplace_back();  cnD[i].emplace_back();
                    pMD[i].emplace_back();  pPD[i].emplace_back();  pTD[i].emplace_back();
                    mD[i][0] = +te[i];
                    for (int k = 0; k < 3; ++k) { yD[i][0][k] = +ye[i][k]; }
                    gxD[i][0] = +gxe[i];
                    gMD[i][0] = +gM[i];
                    for (int k = 0; k < 3; ++k) { gyD[i][0][k] = +gy[i][k]; }
                    grD[i][0] = +gr[i];
                    rtD[i][0] = +rtA[i];
                    for (int k = 0; k < 3; ++k) { dyD[i][0][k] = +de[i][k]; }
                    hD[i][0] = bbk[i] ? dmv : hne[i];
                    npD[i][0] = npA[i];
                    stD[i][0] = ste[i];
                    cnD[i][0] = 1;
                    pMD[i][0] = pM[i];
                    pPD[i][0] = pP[i];
                    pTD[i][0] = pT[i];
                    if (bbk[i]) {
                        for (int j = 0; ; ++j) {
                            mD[i].emplace_back();  yD[i].emplace_back();  gxD[i].emplace_back();  gMD[i].emplace_back();
                            gyD[i].emplace_back();  grD[i].emplace_back();  rtD[i].emplace_back();  dyD[i].emplace_back();
                            hD[i].emplace_back();  npD[i].emplace_back();  stD[i].emplace_back();  cnD[i].emplace_back();
                            pMD[i].emplace_back();  pPD[i].emplace_back();  pTD[i].emplace_back();
                            brs[i].emplace_back();  cR[i].emplace_back();  gxR[i].emplace_back();  yR[i].emplace_back();
                            mR[i].emplace_back();  bsm[i].emplace_back();  rF[i].emplace_back();  k1F[i].emplace_back();
                            brf[i].emplace_back();  gx3[i].emplace_back();  bb1[i].emplace_back();  hf[i].emplace_back();
                            y1F[i].emplace_back();  eF[i].emplace_back();  acc[i].emplace_back();  bnD[i].emplace_back();
                            hD[i][j + 1] = (hD[i][j] > hmax || stD[i][j] == failure) ? hD[i][j] / T(2) : hD[i][j];
                            brs[i][j] = (npD[i][j] != ph[i] || stD[i][j] == failure);
                            if (brs[i][j]) {
                                cR[i][j] = 0;
                                gxR[i][j] = +grD[i][j];
                                for (int k = 0; k < 3; ++k) { yR[i][j][k] = +gyD[i][j][k]; }
                                if (bdir) { mR[i][j] = +gMD[i][j]; } else { mR[i][j] = Mtot - gMD[i][j]; }
                                pMD[i][j + 1] = pMD[i][j];
                                pPD[i][j + 1] = pPD[i][j];
                                pTD[i][j + 1] = pTD[i][j];
                                gMD[i][j + 1] = +gMD[i][j];
                                for (int k = 0; k < 3; ++k) { gyD[i][j + 1][k] = +gyD[i][j][k]; }
                                grD[i][j + 1] = +grD[i][j];
                            } else {
                                pMD[i][j + 1] = gMD[i][j].v;
                                pPD[i][j + 1] = gyD[i][j][1].v;
                                pTD[i][j + 1] = gyD[i][j][2].v;
                                if (bdir) { gMD[i][j + 1] = +mD[i][j]; } else { gMD[i][j + 1] = Mtot - mD[i][j]; }
                                for (int k = 0; k < 3; ++k) { gyD[i][j + 1][k] = +yD[i][j][k]; }
                                grD[i][j + 1] = +rtD[i][j];
                                cR[i][j] = cnD[i][j];
                                gxR[i][j] = +gxD[i][j];
                                for (int k = 0; k < 3; ++k) { yR[i][j][k] = +yD[i][j][k]; }
                                mR[i][j] = +mD[i][j];
                            }
                            bsm[i][j] = (hD[i][j + 1] < hmax / T(10));
                            if (!bsm[i][j]) {
                                T yRv[3];
                                T k1v[3];
                                for (int k = 0; k < 3; ++k) { yRv[k] = yR[i][j][k].v; }
                                rF[i][j] = hydro_rhs(mR[i][j].v, yRv, Mtot.v, gxR[i][j].v, dir, ph[i], k1v);
                                for (int k = 0; k < 3; ++k) { k1F[i][j][k] = k1v[k]; }
                                brf[i][j] = magrathea_finite(rF[i][j].v);
                                if (brf[i][j]) { gx3[i][j] = +rF[i][j]; } else { gx3[i][j] = +gxR[i][j]; }
                                bb1[i][j] = !(magrathea_finite(rF[i][j].v) && magrathea_finite(k1F[i][j][0].v)
                                              && magrathea_finite(k1F[i][j][1].v)
                                              && (dir > 0 || magrathea_finite(k1F[i][j][2].v)));
                                if (bb1[i][j]) {
                                    stD[i][j + 1] = badfunc;
                                    acc[i][j] = false;
                                    cnD[i][j + 1] = cR[i][j];
                                    gxD[i][j + 1] = +gx3[i][j];
                                    for (int k = 0; k < 3; ++k) { dyD[i][j + 1][k] = +dyD[i][j][k]; }
                                    mD[i][j + 1] = +mR[i][j];
                                    for (int k = 0; k < 3; ++k) { yD[i][j + 1][k] = +yR[i][j][k]; }
                                } else {
                                    hf[i][j] = T(hD[i][j + 1]);
                                    T y1v[3];
                                    T d1v[3];
                                    gxD[i][j + 1] = rkf45_step(mR[i][j].v, hf[i][j].v, yRv, k1v, Mtot.v, gx3[i][j].v, dir,
                                                               ph[i], y1v, eF[i][j], d1v);
                                    for (int k = 0; k < 3; ++k) { y1F[i][j][k] = y1v[k]; }
                                    for (int k = 0; k < 3; ++k) { dyD[i][j + 1][k] = d1v[k]; }
                                    const T yv1[3] = {y1F[i][j][0].v, y1F[i][j][1].v, y1F[i][j][2].v};
                                    const bool bb2 = !(magrathea_finite(y1F[i][j][0].v) && magrathea_finite(y1F[i][j][1].v)
                                                       && magrathea_finite(y1F[i][j][2].v)
                                                       && magrathea_finite(dyD[i][j + 1][0].v)
                                                       && magrathea_finite(dyD[i][j + 1][1].v)
                                                       && (dir > 0 || magrathea_finite(dyD[i][j + 1][2].v)));
                                    acc[i][j] = (!bb2 && !(rkf45_hnew(hD[i][j + 1], yv1, eF[i][j], ode_tol) < hD[i][j + 1]));
                                    stD[i][j + 1] = bb2 ? badfunc : (acc[i][j] ? ok : failure);
                                    if (acc[i][j]) {
                                        cnD[i][j + 1] = cR[i][j] + 1;
                                        mD[i][j + 1] = mR[i][j] + T(hD[i][j + 1]);
                                        for (int k = 0; k < 3; ++k) { yD[i][j + 1][k] = +y1F[i][j][k]; }
                                    } else {
                                        cnD[i][j + 1] = cR[i][j];
                                        mD[i][j + 1] = +mR[i][j];
                                        for (int k = 0; k < 3; ++k) { yD[i][j + 1][k] = +yR[i][j][k]; }
                                    }
                                }
                                if (acc[i][j]) {
                                    npD[i][j + 1] = magrathea_find_phase(layer, yD[i][j + 1][1].v, yD[i][j + 1][2].v);
                                    bnD[i][j] = (npD[i][j + 1] < 0);
                                    if (!bnD[i][j]) {
                                        rtD[i][j + 1] = eos_density(yD[i][j + 1][1].v, yD[i][j + 1][2].v, rtD[i][j].v,
                                                                    npD[i][j + 1]);
                                    }
                                } else {
                                    npD[i][j + 1] = npD[i][j];
                                    bnD[i][j] = false;
                                    rtD[i][j + 1] = +rtD[i][j];
                                }
                            }
                            if (bsm[i][j] || bnD[i][j]) { fD[i] = true; nd[i] = j + 1; break; }
                            if (!(hD[i][j + 1] > hmax)) { fD[i] = false; nd[i] = j + 1; break; }
                        }
                    } else {
                        fD[i] = false;
                        nd[i] = 0;
                    }
                    if (!fD[i]) {
                        bcr[i] = (stD[i][nd[i]] == ok && npD[i][nd[i]] != ph[i]);
                        if (bcr[i]) {
                            const int q = (ph[i] > npD[i][nd[i]]) ? ph[i] : npD[i][nd[i]];
                            if (layer == 0) {
                                const bool line1 = T(12.8) * (gyD[i][nd[i]][1].v / T(1E10)) + T(2424)
                                                   >= T(13.7) * (gyD[i][nd[i]][1].v / T(1E10)) + T(2328);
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
                            if (bdir) { mb0[i] = +gMD[i][nd[i]]; } else { mb0[i] = Mtot - gMD[i][nd[i]]; }
                            hc[i] = mD[i][nd[i]] - mb0[i];
                            gg0[i] = T(cP[i]) * (gyD[i][nd[i]][1] / T(1E10)) + T(cT[i]) * gyD[i][nd[i]][2]
                                     + T(cTT[i]) * gyD[i][nd[i]][2] * gyD[i][nd[i]][2] + T(c0[i]);
                            gb0[i] = +grD[i][nd[i]];
                            T gyv[3];
                            T kbv[3];
                            T ycv[3];
                            T dcv[3];
                            for (int k = 0; k < 3; ++k) { gyv[k] = gyD[i][nd[i]][k].v; }
                            rb[i] = hydro_rhs(mb0[i].v, gyv, Mtot.v, gb0[i].v, dir, ph[i], kbv);
                            for (int k = 0; k < 3; ++k) { kb[i][k] = kbv[k]; }
                            brb[i] = magrathea_finite(rb[i].v);
                            if (brb[i]) { gb1[i] = +rb[i]; } else { gb1[i] = +gb0[i]; }
                            gb2[i] = rkf45_step(mb0[i].v, hc[i].v, gyv, kbv, Mtot.v, gb1[i].v, dir, ph[i], ycv, ec[i], dcv);
                            for (int k = 0; k < 3; ++k) { yc[i][k] = ycv[k]; }
                            for (int k = 0; k < 3; ++k) { dc[i][k] = dcv[k]; }
                            gg1[i] = T(cP[i]) * (yc[i][1] / T(1E10)) + T(cT[i]) * yc[i][2] + T(cTT[i]) * yc[i][2] * yc[i][2]
                                     + T(c0[i]);
                            bbr[i] = (magrathea_finite(gg1[i].v)
                                      && ((gg0[i].v < T(0) && gg1[i].v > T(0)) || (gg0[i].v > T(0) && gg1[i].v < T(0))));
                            if (bbr[i]) {
                                sN[i][0] = gg0[i] / (gg0[i] - gg1[i]);
                                hsN[i][0] = sN[i][0] * hc[i];
                                T ybv[3];
                                T dbv[3];
                                gbN[i][0] = rkf45_step(mb0[i].v, hsN[i][0].v, gyv, kbv, Mtot.v, gb2[i].v, dir, ph[i], ybv,
                                                       ebN[i][0], dbv);
                                for (int k = 0; k < 3; ++k) { ybN[i][0][k] = ybv[k]; }
                                for (int k = 0; k < 3; ++k) { dbN[i][0][k] = dbv[k]; }
                                gsN[i][0] = T(cP[i]) * (ybN[i][0][1] / T(1E10)) + T(cT[i]) * ybN[i][0][2]
                                            + T(cTT[i]) * ybN[i][0][2] * ybN[i][0][2] + T(c0[i]);
                                nn[i] = nb_max;
                                for (int nb = 0; nb < nb_max; ++nb) {
                                    const T size = aad::abs(T(cP[i]) * (ybN[i][nb][1].v / T(1E10)))
                                                   + aad::abs(T(cT[i]) * ybN[i][nb][2].v)
                                                   + aad::abs(T(cTT[i]) * ybN[i][nb][2].v * ybN[i][nb][2].v)
                                                   + aad::abs(T(c0[i]));
                                    if (!(aad::abs(gsN[i][nb].v) > T(g_rel) * size)) { nn[i] = nb; break; }
                                    slN[i][nb] = hc[i] * (T(cP[i]) * (dbN[i][nb][1] / T(1E10))
                                                          + (T(cT[i]) + T(2 * cTT[i]) * ybN[i][nb][2]) * dbN[i][nb][2]);
                                    sN[i][nb + 1] = aad::min(aad::max(sN[i][nb] - gsN[i][nb] / slN[i][nb], T(0)), T(1));
                                    hsN[i][nb + 1] = sN[i][nb + 1] * hc[i];
                                    gbN[i][nb + 1] = rkf45_step(mb0[i].v, hsN[i][nb + 1].v, gyv, kbv, Mtot.v, gbN[i][nb].v,
                                                                dir, ph[i], ybv, ebN[i][nb + 1], dbv);
                                    for (int k = 0; k < 3; ++k) { ybN[i][nb + 1][k] = ybv[k]; }
                                    for (int k = 0; k < 3; ++k) { dbN[i][nb + 1][k] = dbv[k]; }
                                    gsN[i][nb + 1] = T(cP[i]) * (ybN[i][nb + 1][1] / T(1E10)) + T(cT[i]) * ybN[i][nb + 1][2]
                                                     + T(cTT[i]) * ybN[i][nb + 1][2] * ybN[i][nb + 1][2] + T(c0[i]);
                                }
                                m[i + 1] = mb0[i] + sN[i][nn[i]] * hc[i];
                                for (int k = 0; k < 3; ++k) { y[i + 1][k] = +ybN[i][nn[i]][k]; }
                                for (int k = 0; k < 3; ++k) { dy[i + 1][k] = +dbN[i][nn[i]][k]; }
                                cn[i + 1] = 1;
                                rt[i + 1] = eos_density(y[i + 1][1].v, y[i + 1][2].v, rtD[i][nd[i]].v, npD[i][nd[i]]);
                            } else {
                                m[i + 1] = +mD[i][nd[i]];
                                for (int k = 0; k < 3; ++k) { y[i + 1][k] = +yD[i][nd[i]][k]; }
                                for (int k = 0; k < 3; ++k) { dy[i + 1][k] = +dyD[i][nd[i]][k]; }
                                cn[i + 1] = cnD[i][nd[i]];
                                rt[i + 1] = +rtD[i][nd[i]];
                            }
                        } else {
                            m[i + 1] = +mD[i][nd[i]];
                            for (int k = 0; k < 3; ++k) { y[i + 1][k] = +yD[i][nd[i]][k]; }
                            for (int k = 0; k < 3; ++k) { dy[i + 1][k] = +dyD[i][nd[i]][k]; }
                            cn[i + 1] = cnD[i][nd[i]];
                            rt[i + 1] = +rtD[i][nd[i]];
                        }
                        ph[i + 1] = npD[i][nd[i]];
                        h[i + 1] = T(hD[i][nd[i]]);
                        pM[i + 1] = gMD[i][nd[i]].v;
                        pP[i + 1] = gyD[i][nd[i]][1].v;
                        pT[i + 1] = gyD[i][nd[i]][2].v;
                    }
                } else {
                    m[i + 1] = +te[i];
                    for (int k = 0; k < 3; ++k) { y[i + 1][k] = +ye[i][k]; }
                    for (int k = 0; k < 3; ++k) { dy[i + 1][k] = +de[i][k]; }
                    cn[i + 1] = 1;
                    rt[i + 1] = +rtA[i];
                    ph[i + 1] = ph[i];
                    h[i + 1] = T(hne[i]);
                    pM[i + 1] = gM[i].v;
                    pP[i + 1] = gy[i][1].v;
                    pT[i + 1] = gy[i][2].v;
                }
            }
        } else {
            brt[i] = (ste[i] == badfunc && h[i].v / T(ME) > T(1E-13));
            if (brt[i]) {
                h[i + 1] = T(h[i].v / T(2));
                cn[i + 1] = 0;
                m[i + 1] = +m[i];
                for (int k = 0; k < 3; ++k) { y[i + 1][k] = +y[i][k]; }
                for (int k = 0; k < 3; ++k) { dy[i + 1][k] = +dy[i][k]; }
                rt[i + 1] = +rt[i];
                gx[i + 1] = +gxe[i];
                gM[i + 1] = +gM[i];
                for (int k = 0; k < 3; ++k) { gy[i + 1][k] = +gy[i][k]; }
                gr[i + 1] = +gr[i];
                ph[i + 1] = ph[i];
                pM[i + 1] = pM[i];
                pP[i + 1] = pP[i];
                pT[i + 1] = pT[i];
            }
        }
        fl[i] = bok[i] ? (bnf[i] || (bpc[i] && fD[i])) : !brt[i];
        bng[i] = (bok[i] && !fl[i]);
        if (bng[i]) {
            if (bdir) { gM[i + 1] = +m[i + 1]; } else { gM[i + 1] = Mtot - m[i + 1]; }
            for (int k = 0; k < 3; ++k) { gy[i + 1][k] = +y[i + 1][k]; }
            gr[i + 1] = +rt[i + 1];
            gx[i + 1] = +rt[i + 1];
        }
        if (fl[i]) { n = i + 1; break; }
    }
    const bool failed = (n > 0 && fl[n - 1]);
    if (failed) {
        for (int k = 0; k < 4; ++k) { out[k] = T(NAN); }
        for (int k = 0; k < 4; ++k) { ctl[k] = T(NAN); }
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
        if (bng[i]) {
            adj(gx[i + 1]) = +rt[i + 1];
            adj(gr[i + 1]) = +rt[i + 1];
            for (int k = 2; k >= 0; --k) { adj(gy[i + 1][k]) = +y[i + 1][k]; }
            if (bdir) { adj(gM[i + 1]) = +m[i + 1]; } else { adj(gM[i + 1]) = Mtot - m[i + 1]; }
        }
        if (bok[i]) {
            if (!bnf[i]) {
                if (bpc[i]) {
                    if (!fD[i]) {
                        adj(h[i + 1]) = T(hD[i][nd[i]]);
                        if (bcr[i]) {
                            if (bbr[i]) {
                                eos_density_adj(y[i + 1][1], y[i + 1][2], rtD[i][nd[i]], npD[i][nd[i]], rt[i + 1]);
                                for (int k = 2; k >= 0; --k) { adj(dy[i + 1][k]) = +dbN[i][nn[i]][k]; }
                                for (int k = 2; k >= 0; --k) { adj(y[i + 1][k]) = +ybN[i][nn[i]][k]; }
                                adj(m[i + 1]) = mb0[i] + sN[i][nn[i]] * hc[i];
                                for (int nb = nn[i] - 1; nb >= 0; --nb) {
                                    adj(gsN[i][nb + 1]) = T(cP[i]) * (ybN[i][nb + 1][1] / T(1E10)) + T(cT[i]) * ybN[i][nb + 1][2]
                                                          + T(cTT[i]) * ybN[i][nb + 1][2] * ybN[i][nb + 1][2] + T(c0[i]);
                                    rkf45_step_adj(mb0[i], hsN[i][nb + 1], gyD[i][nd[i]], kb[i], Mtot, gbN[i][nb], dir, ph[i],
                                                   ybN[i][nb + 1], ebN[i][nb + 1], dbN[i][nb + 1], gbN[i][nb + 1]);
                                    adj(hsN[i][nb + 1]) = sN[i][nb + 1] * hc[i];
                                    adj(sN[i][nb + 1]) = aad::min(aad::max(sN[i][nb] - gsN[i][nb] / slN[i][nb], T(0)), T(1));
                                    adj(slN[i][nb]) = hc[i] * (T(cP[i]) * (dbN[i][nb][1] / T(1E10))
                                                               + (T(cT[i]) + T(2 * cTT[i]) * ybN[i][nb][2]) * dbN[i][nb][2]);
                                }
                                adj(gsN[i][0]) = T(cP[i]) * (ybN[i][0][1] / T(1E10)) + T(cT[i]) * ybN[i][0][2]
                                                 + T(cTT[i]) * ybN[i][0][2] * ybN[i][0][2] + T(c0[i]);
                                rkf45_step_adj(mb0[i], hsN[i][0], gyD[i][nd[i]], kb[i], Mtot, gb2[i], dir, ph[i], ybN[i][0],
                                               ebN[i][0], dbN[i][0], gbN[i][0]);
                                adj(hsN[i][0]) = sN[i][0] * hc[i];
                                adj(sN[i][0]) = gg0[i] / (gg0[i] - gg1[i]);
                            } else {
                                adj(rt[i + 1]) = +rtD[i][nd[i]];
                                for (int k = 2; k >= 0; --k) { adj(dy[i + 1][k]) = +dyD[i][nd[i]][k]; }
                                for (int k = 2; k >= 0; --k) { adj(y[i + 1][k]) = +yD[i][nd[i]][k]; }
                                adj(m[i + 1]) = +mD[i][nd[i]];
                            }
                            adj(gg1[i]) = T(cP[i]) * (yc[i][1] / T(1E10)) + T(cT[i]) * yc[i][2] + T(cTT[i]) * yc[i][2] * yc[i][2]
                                          + T(c0[i]);
                            rkf45_step_adj(mb0[i], hc[i], gyD[i][nd[i]], kb[i], Mtot, gb1[i], dir, ph[i], yc[i], ec[i], dc[i],
                                           gb2[i]);
                            if (brb[i]) { adj(gb1[i]) = +rb[i]; } else { adj(gb1[i]) = +gb0[i]; }
                            hydro_rhs_adj(mb0[i], gyD[i][nd[i]], Mtot, gb0[i], dir, ph[i], kb[i], rb[i]);
                            adj(gb0[i]) = +grD[i][nd[i]];
                            adj(gg0[i]) = T(cP[i]) * (gyD[i][nd[i]][1] / T(1E10)) + T(cT[i]) * gyD[i][nd[i]][2]
                                          + T(cTT[i]) * gyD[i][nd[i]][2] * gyD[i][nd[i]][2] + T(c0[i]);
                            adj(hc[i]) = mD[i][nd[i]] - mb0[i];
                            if (bdir) { adj(mb0[i]) = +gMD[i][nd[i]]; } else { adj(mb0[i]) = Mtot - gMD[i][nd[i]]; }
                        } else {
                            adj(rt[i + 1]) = +rtD[i][nd[i]];
                            for (int k = 2; k >= 0; --k) { adj(dy[i + 1][k]) = +dyD[i][nd[i]][k]; }
                            for (int k = 2; k >= 0; --k) { adj(y[i + 1][k]) = +yD[i][nd[i]][k]; }
                            adj(m[i + 1]) = +mD[i][nd[i]];
                        }
                    }
                    if (bbk[i]) {
                        for (int j = nd[i] - 1; j >= 0; --j) {
                            if (!bsm[i][j]) {
                                if (acc[i][j]) {
                                    if (!bnD[i][j]) {
                                        eos_density_adj(yD[i][j + 1][1], yD[i][j + 1][2], rtD[i][j], npD[i][j + 1],
                                                        rtD[i][j + 1]);
                                    }
                                } else {
                                    adj(rtD[i][j + 1]) = +rtD[i][j];
                                }
                                if (bb1[i][j]) {
                                    for (int k = 2; k >= 0; --k) { adj(yD[i][j + 1][k]) = +yR[i][j][k]; }
                                    adj(mD[i][j + 1]) = +mR[i][j];
                                    for (int k = 2; k >= 0; --k) { adj(dyD[i][j + 1][k]) = +dyD[i][j][k]; }
                                    adj(gxD[i][j + 1]) = +gx3[i][j];
                                } else {
                                    if (acc[i][j]) {
                                        for (int k = 2; k >= 0; --k) { adj(yD[i][j + 1][k]) = +y1F[i][j][k]; }
                                        adj(mD[i][j + 1]) = mR[i][j] + T(hD[i][j + 1]);
                                    } else {
                                        for (int k = 2; k >= 0; --k) { adj(yD[i][j + 1][k]) = +yR[i][j][k]; }
                                        adj(mD[i][j + 1]) = +mR[i][j];
                                    }
                                    rkf45_step_adj(mR[i][j], hf[i][j], yR[i][j], k1F[i][j], Mtot, gx3[i][j], dir, ph[i],
                                                   y1F[i][j], eF[i][j], dyD[i][j + 1], gxD[i][j + 1]);
                                    adj(hf[i][j]) = T(hD[i][j + 1]);
                                }
                                if (brf[i][j]) { adj(gx3[i][j]) = +rF[i][j]; } else { adj(gx3[i][j]) = +gxR[i][j]; }
                                hydro_rhs_adj(mR[i][j], yR[i][j], Mtot, gxR[i][j], dir, ph[i], k1F[i][j], rF[i][j]);
                            }
                            if (brs[i][j]) {
                                adj(grD[i][j + 1]) = +grD[i][j];
                                for (int k = 2; k >= 0; --k) { adj(gyD[i][j + 1][k]) = +gyD[i][j][k]; }
                                adj(gMD[i][j + 1]) = +gMD[i][j];
                                if (bdir) { adj(mR[i][j]) = +gMD[i][j]; } else { adj(mR[i][j]) = Mtot - gMD[i][j]; }
                                for (int k = 2; k >= 0; --k) { adj(yR[i][j][k]) = +gyD[i][j][k]; }
                                adj(gxR[i][j]) = +grD[i][j];
                            } else {
                                adj(mR[i][j]) = +mD[i][j];
                                for (int k = 2; k >= 0; --k) { adj(yR[i][j][k]) = +yD[i][j][k]; }
                                adj(gxR[i][j]) = +gxD[i][j];
                                adj(grD[i][j + 1]) = +rtD[i][j];
                                for (int k = 2; k >= 0; --k) { adj(gyD[i][j + 1][k]) = +yD[i][j][k]; }
                                if (bdir) { adj(gMD[i][j + 1]) = +mD[i][j]; } else { adj(gMD[i][j + 1]) = Mtot - mD[i][j]; }
                            }
                        }
                    }
                    for (int k = 2; k >= 0; --k) { adj(dyD[i][0][k]) = +de[i][k]; }
                    adj(rtD[i][0]) = +rtA[i];
                    adj(grD[i][0]) = +gr[i];
                    for (int k = 2; k >= 0; --k) { adj(gyD[i][0][k]) = +gy[i][k]; }
                    adj(gMD[i][0]) = +gM[i];
                    adj(gxD[i][0]) = +gxe[i];
                    for (int k = 2; k >= 0; --k) { adj(yD[i][0][k]) = +ye[i][k]; }
                    adj(mD[i][0]) = +te[i];
                } else {
                    adj(h[i + 1]) = T(hne[i]);
                    adj(rt[i + 1]) = +rtA[i];
                    for (int k = 2; k >= 0; --k) { adj(dy[i + 1][k]) = +de[i][k]; }
                    for (int k = 2; k >= 0; --k) { adj(y[i + 1][k]) = +ye[i][k]; }
                    adj(m[i + 1]) = +te[i];
                }
                eos_density_adj(ye[i][1], ye[i][2], rt[i], npA[i], rtA[i]);
            }
        } else {
            if (brt[i]) {
                adj(gr[i + 1]) = +gr[i];
                for (int k = 2; k >= 0; --k) { adj(gy[i + 1][k]) = +gy[i][k]; }
                adj(gM[i + 1]) = +gM[i];
                adj(gx[i + 1]) = +gxe[i];
                adj(rt[i + 1]) = +rt[i];
                for (int k = 2; k >= 0; --k) { adj(dy[i + 1][k]) = +dy[i][k]; }
                for (int k = 2; k >= 0; --k) { adj(y[i + 1][k]) = +y[i][k]; }
                adj(m[i + 1]) = +m[i];
                adj(h[i + 1]) = T(h[i].v / T(2));
            }
        }
        evolve_step_adj(m[i], y[i], h[i], m_end, dy[i], reu[i], gx[i], Mtot, ode_tol, dir, ph[i], ye[i], de[i], te[i],
                        hne[i], ste[i], gxe[i]);
    }
    for (int k = 2; k >= 0; --k) { adj(dy[0][k]) = T(0); }
    adj(gr[0]) = +rho0;
    for (int k = 2; k >= 0; --k) { adj(gy[0][k]) = +y0[k]; }
    if (bdir) { adj(gM[0]) = +m0; } else { adj(gM[0]) = Mtot - m0; }
    adj(gx[0]) = +rho0;
    adj(rt[0]) = +rho0;
    adj(h[0]) = +h0;
    for (int k = 2; k >= 0; --k) { adj(y[0][k]) = +y0[k]; }
    adj(m[0]) = +m0;
}
