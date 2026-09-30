// src/adjoint/integrate_layer_adj.hpp — adjoint of src/forward/tierC/integrate_layer.hpp::integrate_layer (derived via
// derive-adjoint). Host only (AAD_HOST, registry profile = "host"): the pass loop and the phase-boundary halving loop
// have no cap (R5 host-only form, std::deque storage, executed counts recorded in n and nI[i]); the boundary Newton
// solve is a bounded loop (cap nb_max = 8, count recorded in nN[i], per-pass fixed arrays). m0, y0[0..2], h0, rho0,
// m_end and Mtot are differentiated inputs (y0 a pure-input array, never assigned); P_stop, ode_tol, dir, layer and
// phase0 keep their forward type and position (R7). out[0..3] are pure output slots (§4), each written once on each
// exit; ctl[0..3] is the non-differentiated output (§4, R7): plain T, set from .v, no reverse statement. pM/pP/pT (the
// grid point before the last) only feed ctl, so they are plain T (R7); phase, count and status are control integers.
// SSA key (statement numbers used on the TBR line); [i] pass i, [i][k] inner (halving) iteration k of pass i:
//  1 m[0] = +m0     2 y[0][j] = +y0[j]     3 h[0] = +h0     4 rh[0] = +rho0     5 gx[0] = +rho0
//  6 bd: gM[0] = +m0 | Mtot - m0     7 gy[0][j] = +y0[j]     8 gr[0] = +rho0     9 dy[0][j] = T(0)
// 10 gxE[i] = evolve_step(m[i], y[i], h[i], m_end, dy[i], reuse, gx[i], Mtot, ...; yE[i], dE[i], tE[i], hnE[i], stE[i])
// 11 okA: mI[i][0] = +tE[i]; hA[i] = T(hnE[i]); yI[i][0][j] = +yE[i][j], dyI[i][0][j] = +dE[i][j]; merge copies
//    gxI[i][0] = +gxE[i], gMI[i][0] = +gM[i], gyI[i][0][j] = +gy[i][j], grI[i][0] = +gr[i]
// 12 !okA, rt: h[i+1] = T(h[i].v / T(2)); merge copies m, y, rh, gM, gy, gr, dy [i+1] = +[i], gx[i+1] = +gxE[i]
// 13 okA, !fpA: rhI[i][0] = eos_density(yI[i][0][1], yI[i][0][2], rh[i], npI[i][0])
// 14 pc, bg: hK[i][0] = T(dmv[i])
// 15 inner loop k: a hb: hK[i][k+1] = hK[i][k] / T(2) | +hK[i][k]; b rs: gxB = +grI, yB[j] = +gyI[j], mB = bd ? +gMI :
//    Mtot - gMI, merge gMI/gyI/grI[k+1] = +[k] | gMI[k+1] = bd ? +mI : Mtot - mI, gyI[k+1][j] = +yI[j], grI[k+1] = +rhI,
//    merge gxB = +gxI, yB[j] = +yI[j], mB = +mI; c !fh: t0I = +mB; rF = hydro_rhs(t0I, yB, Mtot, gxB; k1F); fr: gxC =
//    +rF | +gxB; bf1: merge gxI[k+1] = +gxC, dyI[k+1][j] = +dyI[k][j], mI[k+1] = +mB, yI[k+1][j] = +yB[j] | gxI[k+1] =
//    rkf45_step(t0I, hK[k+1], yB, k1F, Mtot, gxC; y1F, eF, d1F), dyI[k+1][j] = +d1F[j], bf2 or rj: merge mI[k+1] = +mB,
//    yI[k+1][j] = +yB[j] | mI[k+1] = t0I + hK[k+1], yI[k+1][j] = +y1F[j]; d so, !fp2: rhI[k+1] = eos_density(yI[k+1][1],
//    yI[k+1][2], rhI[k], npI[k+1]) | !so: rhI[k+1] = +rhI[k]
// 16 cr: bd: mb0 = +gMI[nI] | Mtot - gMI[nI]; hc = mI[nI] - mb0; g0 = g(gyI[nI]); gb0 = +grI[nI]; rb = hydro_rhs(mb0,
//    gyI[nI], Mtot, gb0; kb); fb: gb1 = +rb | +gb0; gb2 = rkf45_step(mb0, hc, gyI[nI], kb, Mtot, gb1; ye, ee, de); g1 = g(ye)
// 17 br: sN[0] = g0 / (g0 - g1); sh[0] = sN[0] * hc; gbN[0] = rkf45_step(mb0, sh[0], gyI[nI], kb, Mtot, gb2; yb[0], eb[0],
//    db[0]); gs[0] = g(yb[0]); Newton nb: slope[nb], sN[nb+1] = min(max(sN[nb] - gs[nb] / slope[nb], 0), 1), sh[nb+1],
//    gbN[nb+1] = rkf45_step(..., gbN[nb]; yb[nb+1], eb[nb+1], db[nb+1]), gs[nb+1]; m[i+1] = mb0 + sN[nN] * hc;
//    y[i+1][j] = +yb[nN][j], dy[i+1][j] = +db[nN][j]; rh[i+1] = eos_density(y[i+1][1], y[i+1][2], rhI[nI], npI[nI])
// 18 !(pc && cr && br): merge m[i+1] = +mI[nI], y[i+1][j] = +yI[nI][j], dy[i+1][j] = +dyI[nI][j], rh[i+1] = +rhI[nI]
// 19 pc && bg: h[i+1] = +hK[i][nI] | +hA[i]
// 20 grid point: bd: gM[i+1] = +m[i+1] | Mtot - m[i+1]; gy[i+1][j] = +y[i+1][j]; gr[i+1] = +rh[i+1]; gx[i+1] = +rh[i+1]
// 21 failed: out[j] = T(NAN) | out[0] = +m[n], out[1 + j] = +y[n][j]
// The forward's variables are renamed per program point: the "merge" statements are the SSA join copies (R8 value
// copies) of a variable a path leaves unchanged. The mid-body exits (failure: break; retry: continue) are recorded bools
// (okA, rt, fpA, fh, so/fp2 and their fl/flI summaries) with the exit tests at the end of the body; the while test runs
// at the top of each pass on .v (no mirror). A ternary on dir over ad<T> operands is the recorded branch bd (R4).
// Composite calls (§4): evolve_step / hydro_rhs / rkf45_step / eos_density on values in the forward sweep with plain-T
// value views for their array arguments (evolve_step_adj precedent), their _adj on the ad<T> objects at the mirrored
// positions; rkf45_hnew and magrathea_find_phase run on values only (step control and phase choice are not
// differentiated), so retried and halved step lengths are T(...) constants whose reverse statements push nothing.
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
    // TBR: m[i], y[i][j], h[i], rh[i], gx[i], gM[i], gy[i][j], gr[i], dy[i][j] (stmts 1-9, 12, 17-20) stored per pass (std::deque, R5); ph[i], cnt[i] control integers stored per pass (R7); pM[i], pP[i], pT[i] plain-T per pass (R7), forward sweep only; gxE[i], yE[i][j], dE[i][j], tE[i] (stmt 10) stored per pass, recomputed identically by evolve_step_adj; hnE[i], stE[i] (stmt 10) plain-T / int per pass (R7), rewritten identically by evolve_step_adj; okA[i], rt[i], fpA[i], pc[i], bg[i], cr[i], fb[i], br[i] recorded per pass (R4); fl[i] recorded pass exit (R5); hA[i] (stmt 11) stored per pass; mI[i][k], yI[i][k][j], dyI[i][k][j], gxI[i][k], gMI[i][k], gyI[i][k][j], grI[i][k], rhI[i][k], hK[i][k] (stmts 11, 13-15) stored per pass and inner iteration (std::deque, R5), rhI[i][k] recomputed identically by eos_density_adj, gxI[i][k + 1] by rkf45_step_adj; npI[i][k], stI[i][k], cntI[i][k] control integers per inner iteration (R7); pMI[i][k], pPI[i][k], pTI[i][k] plain-T per inner iteration (R7), forward sweep only; dmv[i] (stmt 14) plain-T per pass (R7); hb[i][k], rs[i][k], fh[i][k], fr[i][k], bf1[i][k], bf2[i][k], rj[i][k], so[i][k], fp2[i][k] recorded per inner iteration (R4); gxB[i][k], yB[i][k][j], mB[i][k], t0I[i][k], rF[i][k], k1F[i][k][j], gxC[i][k], y1F[i][k][j], d1F[i][k][j] (stmt 15) stored per inner iteration, rF/k1F recomputed identically by hydro_rhs_adj, y1F/d1F by rkf45_step_adj; eF[i][k][j] (stmt 15) plain-T per inner iteration (R7), rewritten identically by rkf45_step_adj; nI[i], flI[i] recorded inner count and exit (R5); cP[i], cT[i], cTT[i], c0[i] (stmt 16) plain double per pass (R7); mb0[i], hc[i], g0[i], gb0[i], rb[i], kb[i][j], gb1[i], gb2[i], ye[i][j], de[i][j], g1[i] (stmt 16) stored per pass, rb/kb recomputed identically by hydro_rhs_adj, gb2/ye/de by rkf45_step_adj; ee[i][j] (stmt 16) plain-T per pass (R7), rewritten identically by rkf45_step_adj; sN[i][nb], sh[i][nb], gbN[i][nb], gs[i][nb], yb[i][nb][j], db[i][nb][j], slope[i][nb] (stmt 17) stored per Newton iteration (bounded, cap nb_max, R5), gbN/yb/db recomputed identically by rkf45_step_adj; eb[i][nb][j] (stmt 17) plain-T per Newton iteration (R7), rewritten identically by rkf45_step_adj; nN[i] recorded Newton count (R5); rh[i + 1] (stmt 17) recomputed identically by eos_density_adj; value views of the composite calls plain-T (R7), forward sweep only; n recorded (R5); no external state updated, no snapshot
    // ARGS: m0 private; y0 private; h0 private; rho0 private; m_end private; Mtot private; out private
    // ---- forward sweep ----
    constexpr double ME = 5.9722E27;
    constexpr int ok = 0;
    constexpr int failure = 1;
    constexpr int badfunc = 2;
    constexpr int nb_max = 8;
    constexpr double g_rel = 1e-13;
    const T hmax = T(ME) * ode_tol;
    const bool bd = (dir > 0);
    std::deque<aad::ad<T>> m(1), h(1), rh(1), gx(1), gM(1), gr(1);
    std::deque<aad::ad<T>[3]> y(1), gy(1), dy(1);
    std::deque<T> pM(1), pP(1), pT(1);
    std::deque<int> ph(1), cnt(1);
    std::deque<aad::ad<T>> gxE, tE, hA;
    std::deque<aad::ad<T>[3]> yE, dE;
    std::deque<T> hnE, dmv;
    std::deque<int> stE, nI, nN;
    std::deque<bool> okA, rt, fpA, pc, bg, flI, cr, fb, br, fl;
    std::deque<double> cP, cT, cTT, c0;
    std::deque<aad::ad<T>> mb0, hc, g0, gb0, rb, gb1, gb2, g1;
    std::deque<aad::ad<T>[3]> kb, ye, de;
    std::deque<T[3]> ee;
    std::deque<aad::ad<T>[nb_max + 1]> sN, sh, gbN, gs;
    std::deque<aad::ad<T>[nb_max]> slope;
    std::deque<aad::ad<T>[nb_max + 1][3]> yb, db;
    std::deque<T[nb_max + 1][3]> eb;
    std::deque<std::deque<aad::ad<T>>> mI, gxI, gMI, grI, rhI, hK;
    std::deque<std::deque<aad::ad<T>[3]>> yI, gyI, dyI;
    std::deque<std::deque<T>> pMI, pPI, pTI;
    std::deque<std::deque<int>> stI, npI, cntI;
    std::deque<std::deque<bool>> hb, rs, fh, fr, bf1, bf2, rj, so, fp2;
    std::deque<std::deque<aad::ad<T>>> gxB, mB, t0I, rF, gxC;
    std::deque<std::deque<aad::ad<T>[3]>> yB, k1F, y1F, d1F;
    std::deque<std::deque<T[3]>> eF;
    int n = 0;
    m[0] = +m0;
    for (int j = 0; j < 3; ++j) { y[0][j] = +y0[j]; }
    h[0] = +h0;
    rh[0] = +rho0;
    gx[0] = +rho0;
    ph[0] = phase0;
    if (bd) { gM[0] = +m0; } else { gM[0] = Mtot - m0; }
    for (int j = 0; j < 3; ++j) { gy[0][j] = +y0[j]; }
    gr[0] = +rho0;
    pM[0] = gM[0].v;
    pP[0] = y0[1].v;
    pT[0] = y0[2].v;
    cnt[0] = 0;
    for (int j = 0; j < 3; ++j) { dy[0][j] = T(0); }
    for (int i = 0; ; ++i) {
        const bool go = (m[i].v < m_end.v && (bd ? (y[i][1].v > P_stop) : (y[i][1].v < P_stop)));
        if (!go) { n = i; break; }
        m.emplace_back();  h.emplace_back();  rh.emplace_back();  gx.emplace_back();  gM.emplace_back();
        gr.emplace_back();  y.emplace_back();  gy.emplace_back();  dy.emplace_back();  pM.emplace_back();
        pP.emplace_back();  pT.emplace_back();  ph.emplace_back();  cnt.emplace_back();
        gxE.emplace_back();  tE.emplace_back();  hA.emplace_back();  yE.emplace_back();  dE.emplace_back();
        hnE.emplace_back();  dmv.emplace_back();  stE.emplace_back();  nI.emplace_back();  nN.emplace_back();
        okA.emplace_back();  rt.emplace_back();  fpA.emplace_back();  pc.emplace_back();  bg.emplace_back();
        flI.emplace_back();  cr.emplace_back();  fb.emplace_back();  br.emplace_back();  fl.emplace_back();
        cP.emplace_back();  cT.emplace_back();  cTT.emplace_back();  c0.emplace_back();
        mb0.emplace_back();  hc.emplace_back();  g0.emplace_back();  gb0.emplace_back();  rb.emplace_back();
        gb1.emplace_back();  gb2.emplace_back();  g1.emplace_back();  kb.emplace_back();  ye.emplace_back();
        de.emplace_back();  ee.emplace_back();  sN.emplace_back();  sh.emplace_back();  gbN.emplace_back();
        gs.emplace_back();  slope.emplace_back();  yb.emplace_back();  db.emplace_back();  eb.emplace_back();
        mI.emplace_back(1);  gxI.emplace_back(1);  gMI.emplace_back(1);  grI.emplace_back(1);  rhI.emplace_back(1);
        hK.emplace_back(1);  yI.emplace_back(1);  gyI.emplace_back(1);  dyI.emplace_back(1);  pMI.emplace_back(1);
        pPI.emplace_back(1);  pTI.emplace_back(1);  stI.emplace_back(1);  npI.emplace_back(1);  cntI.emplace_back(1);
        hb.emplace_back();  rs.emplace_back();  fh.emplace_back();  fr.emplace_back();  bf1.emplace_back();
        bf2.emplace_back();  rj.emplace_back();  so.emplace_back();  fp2.emplace_back();  gxB.emplace_back();
        mB.emplace_back();  t0I.emplace_back();  rF.emplace_back();  gxC.emplace_back();  yB.emplace_back();
        k1F.emplace_back();  y1F.emplace_back();  d1F.emplace_back();  eF.emplace_back();
        {
            T yv[3];
            T dv[3];
            T y1v[3];
            T d1v[3];
            T tnv;
            for (int j = 0; j < 3; ++j) { yv[j] = y[i][j].v; }
            for (int j = 0; j < 3; ++j) { dv[j] = dy[i][j].v; }
            gxE[i] = evolve_step(m[i].v, yv, h[i].v, m_end.v, dv, (cnt[i] > 0) ? 1 : 0, gx[i].v, Mtot.v, ode_tol, dir,
                                 ph[i], y1v, d1v, tnv, hnE[i], stE[i]);
            for (int j = 0; j < 3; ++j) { yE[i][j] = y1v[j]; }
            for (int j = 0; j < 3; ++j) { dE[i][j] = d1v[j]; }
            tE[i] = tnv;
        }
        okA[i] = (stE[i] == ok);
        if (okA[i]) {
            mI[i][0] = +tE[i];
            hA[i] = T(hnE[i]);
            for (int j = 0; j < 3; ++j) {
                yI[i][0][j] = +yE[i][j];
                dyI[i][0][j] = +dE[i][j];
            }
            cntI[i][0] = 1;
            gxI[i][0] = +gxE[i];
            gMI[i][0] = +gM[i];
            for (int j = 0; j < 3; ++j) { gyI[i][0][j] = +gy[i][j]; }
            grI[i][0] = +gr[i];
            pMI[i][0] = pM[i];
            pPI[i][0] = pP[i];
            pTI[i][0] = pT[i];
            stI[i][0] = ok;
        } else {
            rt[i] = (stE[i] == badfunc && h[i].v / T(ME) > T(1E-13));
            if (rt[i]) {
                h[i + 1] = T(h[i].v / T(2));
                cnt[i + 1] = 0;
                m[i + 1] = +m[i];
                for (int j = 0; j < 3; ++j) { y[i + 1][j] = +y[i][j]; }
                rh[i + 1] = +rh[i];
                gx[i + 1] = +gxE[i];
                ph[i + 1] = ph[i];
                gM[i + 1] = +gM[i];
                for (int j = 0; j < 3; ++j) { gy[i + 1][j] = +gy[i][j]; }
                gr[i + 1] = +gr[i];
                pM[i + 1] = pM[i];
                pP[i + 1] = pP[i];
                pT[i + 1] = pT[i];
                for (int j = 0; j < 3; ++j) { dy[i + 1][j] = +dy[i][j]; }
            }
        }
        if (okA[i]) {
            npI[i][0] = magrathea_find_phase(layer, yI[i][0][1].v, yI[i][0][2].v);
            fpA[i] = (npI[i][0] < 0);
            if (!fpA[i]) {
                rhI[i][0] = eos_density(yI[i][0][1].v, yI[i][0][2].v, rh[i].v, npI[i][0]);
                pc[i] = (npI[i][0] != ph[i]);
                nI[i] = 0;
                flI[i] = false;
                if (pc[i]) {
                    dmv[i] = bd ? mI[i][0].v - gMI[i][0].v : gMI[i][0].v - Mtot.v + mI[i][0].v;
                    bg[i] = (dmv[i] > hmax);
                    if (bg[i]) {
                        hK[i][0] = T(dmv[i]);
                        for (int k = 0; ; ++k) {
                            mI[i].emplace_back();  gxI[i].emplace_back();  gMI[i].emplace_back();
                            grI[i].emplace_back();  rhI[i].emplace_back();  hK[i].emplace_back();
                            yI[i].emplace_back();  gyI[i].emplace_back();  dyI[i].emplace_back();
                            pMI[i].emplace_back();  pPI[i].emplace_back();  pTI[i].emplace_back();
                            stI[i].emplace_back();  npI[i].emplace_back();  cntI[i].emplace_back();
                            hb[i].emplace_back();  rs[i].emplace_back();  fh[i].emplace_back();  fr[i].emplace_back();
                            bf1[i].emplace_back();  bf2[i].emplace_back();  rj[i].emplace_back();  so[i].emplace_back();
                            fp2[i].emplace_back();  gxB[i].emplace_back();  mB[i].emplace_back();  t0I[i].emplace_back();
                            rF[i].emplace_back();  gxC[i].emplace_back();  yB[i].emplace_back();  k1F[i].emplace_back();
                            y1F[i].emplace_back();  d1F[i].emplace_back();  eF[i].emplace_back();
                            hb[i][k] = (hK[i][k].v > hmax || stI[i][k] == failure);
                            if (hb[i][k]) { hK[i][k + 1] = hK[i][k] / T(2); } else { hK[i][k + 1] = +hK[i][k]; }
                            rs[i][k] = (npI[i][k] != ph[i] || stI[i][k] == failure);
                            if (rs[i][k]) {
                                gxB[i][k] = +grI[i][k];
                                for (int j = 0; j < 3; ++j) { yB[i][k][j] = +gyI[i][k][j]; }
                                if (bd) { mB[i][k] = +gMI[i][k]; } else { mB[i][k] = Mtot - gMI[i][k]; }
                                gMI[i][k + 1] = +gMI[i][k];
                                for (int j = 0; j < 3; ++j) { gyI[i][k + 1][j] = +gyI[i][k][j]; }
                                grI[i][k + 1] = +grI[i][k];
                                pMI[i][k + 1] = pMI[i][k];
                                pPI[i][k + 1] = pPI[i][k];
                                pTI[i][k + 1] = pTI[i][k];
                            } else {
                                pMI[i][k + 1] = gMI[i][k].v;
                                pPI[i][k + 1] = gyI[i][k][1].v;
                                pTI[i][k + 1] = gyI[i][k][2].v;
                                if (bd) { gMI[i][k + 1] = +mI[i][k]; } else { gMI[i][k + 1] = Mtot - mI[i][k]; }
                                for (int j = 0; j < 3; ++j) { gyI[i][k + 1][j] = +yI[i][k][j]; }
                                grI[i][k + 1] = +rhI[i][k];
                                gxB[i][k] = +gxI[i][k];
                                for (int j = 0; j < 3; ++j) { yB[i][k][j] = +yI[i][k][j]; }
                                mB[i][k] = +mI[i][k];
                            }
                            const int cntB = rs[i][k] ? 0 : cntI[i][k];
                            fh[i][k] = (hK[i][k + 1].v < hmax / T(10));
                            if (!fh[i][k]) {
                                t0I[i][k] = +mB[i][k];
                                {
                                    T yv[3];
                                    T k1v[3];
                                    for (int j = 0; j < 3; ++j) { yv[j] = yB[i][k][j].v; }
                                    rF[i][k] = hydro_rhs(t0I[i][k].v, yv, Mtot.v, gxB[i][k].v, dir, ph[i], k1v);
                                    for (int j = 0; j < 3; ++j) { k1F[i][k][j] = k1v[j]; }
                                }
                                fr[i][k] = magrathea_finite(rF[i][k].v);
                                if (fr[i][k]) { gxC[i][k] = +rF[i][k]; } else { gxC[i][k] = +gxB[i][k]; }
                                bf1[i][k] = !(magrathea_finite(rF[i][k].v) && magrathea_finite(k1F[i][k][0].v)
                                              && magrathea_finite(k1F[i][k][1].v)
                                              && (dir > 0 || magrathea_finite(k1F[i][k][2].v)));
                                if (bf1[i][k]) {
                                    stI[i][k + 1] = badfunc;
                                    gxI[i][k + 1] = +gxC[i][k];
                                    for (int j = 0; j < 3; ++j) { dyI[i][k + 1][j] = +dyI[i][k][j]; }
                                    mI[i][k + 1] = +mB[i][k];
                                    for (int j = 0; j < 3; ++j) { yI[i][k + 1][j] = +yB[i][k][j]; }
                                    cntI[i][k + 1] = cntB;
                                } else {
                                    {
                                        T yv[3];
                                        T k1v[3];
                                        T y1v[3];
                                        T d1v[3];
                                        for (int j = 0; j < 3; ++j) { yv[j] = yB[i][k][j].v; }
                                        for (int j = 0; j < 3; ++j) { k1v[j] = k1F[i][k][j].v; }
                                        gxI[i][k + 1] = rkf45_step(t0I[i][k].v, hK[i][k + 1].v, yv, k1v, Mtot.v, gxC[i][k].v,
                                                                   dir, ph[i], y1v, eF[i][k], d1v);
                                        for (int j = 0; j < 3; ++j) { y1F[i][k][j] = y1v[j]; }
                                        for (int j = 0; j < 3; ++j) { d1F[i][k][j] = d1v[j]; }
                                    }
                                    for (int j = 0; j < 3; ++j) { dyI[i][k + 1][j] = +d1F[i][k][j]; }
                                    bf2[i][k] = !(magrathea_finite(y1F[i][k][0].v) && magrathea_finite(y1F[i][k][1].v)
                                                  && magrathea_finite(y1F[i][k][2].v) && magrathea_finite(d1F[i][k][0].v)
                                                  && magrathea_finite(d1F[i][k][1].v)
                                                  && (dir > 0 || magrathea_finite(d1F[i][k][2].v)));
                                    if (bf2[i][k]) {
                                        stI[i][k + 1] = badfunc;
                                        mI[i][k + 1] = +mB[i][k];
                                        for (int j = 0; j < 3; ++j) { yI[i][k + 1][j] = +yB[i][k][j]; }
                                        cntI[i][k + 1] = cntB;
                                    } else {
                                        const T yv[3] = {y1F[i][k][0].v, y1F[i][k][1].v, y1F[i][k][2].v};
                                        rj[i][k] = (rkf45_hnew(hK[i][k + 1].v, yv, eF[i][k], ode_tol) < hK[i][k + 1].v);
                                        if (rj[i][k]) {
                                            stI[i][k + 1] = failure;
                                            mI[i][k + 1] = +mB[i][k];
                                            for (int j = 0; j < 3; ++j) { yI[i][k + 1][j] = +yB[i][k][j]; }
                                            cntI[i][k + 1] = cntB;
                                        } else {
                                            stI[i][k + 1] = ok;
                                            cntI[i][k + 1] = cntB + 1;
                                            mI[i][k + 1] = t0I[i][k] + hK[i][k + 1];
                                            for (int j = 0; j < 3; ++j) { yI[i][k + 1][j] = +y1F[i][k][j]; }
                                        }
                                    }
                                }
                                so[i][k] = (stI[i][k + 1] == ok);
                                if (so[i][k]) {
                                    npI[i][k + 1] = magrathea_find_phase(layer, yI[i][k + 1][1].v, yI[i][k + 1][2].v);
                                    fp2[i][k] = (npI[i][k + 1] < 0);
                                    if (!fp2[i][k]) {
                                        rhI[i][k + 1] = eos_density(yI[i][k + 1][1].v, yI[i][k + 1][2].v, rhI[i][k].v,
                                                                    npI[i][k + 1]);
                                    }
                                } else {
                                    npI[i][k + 1] = npI[i][k];
                                    rhI[i][k + 1] = +rhI[i][k];
                                }
                            }
                            const bool failk = (fh[i][k] || (so[i][k] && fp2[i][k]));
                            if (failk || !(hK[i][k + 1].v > hmax)) { nI[i] = k + 1; flI[i] = failk; break; }
                        }
                    }
                    if (!flI[i]) {
                        cr[i] = (stI[i][nI[i]] == ok && npI[i][nI[i]] != ph[i]);
                        if (cr[i]) {
                            const int q = (ph[i] > npI[i][nI[i]]) ? ph[i] : npI[i][nI[i]];
                            if (layer == 0) {
                                const bool line1 = (T(12.8) * (gyI[i][nI[i]][1].v / T(1E10)) + T(2424)
                                                    >= T(13.7) * (gyI[i][nI[i]][1].v / T(1E10)) + T(2328));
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
                            if (bd) { mb0[i] = +gMI[i][nI[i]]; } else { mb0[i] = Mtot - gMI[i][nI[i]]; }
                            hc[i] = mI[i][nI[i]] - mb0[i];
                            g0[i] = T(cP[i]) * (gyI[i][nI[i]][1] / T(1E10)) + T(cT[i]) * gyI[i][nI[i]][2]
                                    + T(cTT[i]) * gyI[i][nI[i]][2] * gyI[i][nI[i]][2] + T(c0[i]);
                            gb0[i] = +grI[i][nI[i]];
                            {
                                T gyv[3];
                                T kbv[3];
                                for (int j = 0; j < 3; ++j) { gyv[j] = gyI[i][nI[i]][j].v; }
                                rb[i] = hydro_rhs(mb0[i].v, gyv, Mtot.v, gb0[i].v, dir, ph[i], kbv);
                                for (int j = 0; j < 3; ++j) { kb[i][j] = kbv[j]; }
                            }
                            fb[i] = magrathea_finite(rb[i].v);
                            if (fb[i]) { gb1[i] = +rb[i]; } else { gb1[i] = +gb0[i]; }
                            {
                                T gyv[3];
                                T kbv[3];
                                T yev[3];
                                T dev[3];
                                for (int j = 0; j < 3; ++j) { gyv[j] = gyI[i][nI[i]][j].v; }
                                for (int j = 0; j < 3; ++j) { kbv[j] = kb[i][j].v; }
                                gb2[i] = rkf45_step(mb0[i].v, hc[i].v, gyv, kbv, Mtot.v, gb1[i].v, dir, ph[i], yev, ee[i], dev);
                                for (int j = 0; j < 3; ++j) { ye[i][j] = yev[j]; }
                                for (int j = 0; j < 3; ++j) { de[i][j] = dev[j]; }
                            }
                            g1[i] = T(cP[i]) * (ye[i][1] / T(1E10)) + T(cT[i]) * ye[i][2] + T(cTT[i]) * ye[i][2] * ye[i][2]
                                    + T(c0[i]);
                            br[i] = (magrathea_finite(g1[i].v)
                                     && ((g0[i].v < T(0) && g1[i].v > T(0)) || (g0[i].v > T(0) && g1[i].v < T(0))));
                            if (br[i]) {
                                sN[i][0] = g0[i] / (g0[i] - g1[i]);
                                sh[i][0] = sN[i][0] * hc[i];
                                {
                                    T gyv[3];
                                    T kbv[3];
                                    T ybv[3];
                                    T dbv[3];
                                    for (int j = 0; j < 3; ++j) { gyv[j] = gyI[i][nI[i]][j].v; }
                                    for (int j = 0; j < 3; ++j) { kbv[j] = kb[i][j].v; }
                                    gbN[i][0] = rkf45_step(mb0[i].v, sh[i][0].v, gyv, kbv, Mtot.v, gb2[i].v, dir, ph[i], ybv,
                                                           eb[i][0], dbv);
                                    for (int j = 0; j < 3; ++j) { yb[i][0][j] = ybv[j]; }
                                    for (int j = 0; j < 3; ++j) { db[i][0][j] = dbv[j]; }
                                }
                                gs[i][0] = T(cP[i]) * (yb[i][0][1] / T(1E10)) + T(cT[i]) * yb[i][0][2]
                                           + T(cTT[i]) * yb[i][0][2] * yb[i][0][2] + T(c0[i]);
                                nN[i] = nb_max;
                                for (int nb = 0; nb < nb_max; ++nb) {
                                    const T size = aad::abs(T(cP[i]) * (yb[i][nb][1].v / T(1E10)))
                                                   + aad::abs(T(cT[i]) * yb[i][nb][2].v)
                                                   + aad::abs(T(cTT[i]) * yb[i][nb][2].v * yb[i][nb][2].v)
                                                   + aad::abs(T(c0[i]));
                                    if (!(aad::abs(gs[i][nb].v) > T(g_rel) * size)) { nN[i] = nb; break; }
                                    slope[i][nb] = hc[i] * (T(cP[i]) * (db[i][nb][1] / T(1E10))
                                                            + (T(cT[i]) + T(2 * cTT[i]) * yb[i][nb][2]) * db[i][nb][2]);
                                    sN[i][nb + 1] = aad::min(aad::max(sN[i][nb] - gs[i][nb] / slope[i][nb], T(0)), T(1));
                                    sh[i][nb + 1] = sN[i][nb + 1] * hc[i];
                                    {
                                        T gyv[3];
                                        T kbv[3];
                                        T ybv[3];
                                        T dbv[3];
                                        for (int j = 0; j < 3; ++j) { gyv[j] = gyI[i][nI[i]][j].v; }
                                        for (int j = 0; j < 3; ++j) { kbv[j] = kb[i][j].v; }
                                        gbN[i][nb + 1] = rkf45_step(mb0[i].v, sh[i][nb + 1].v, gyv, kbv, Mtot.v, gbN[i][nb].v,
                                                                    dir, ph[i], ybv, eb[i][nb + 1], dbv);
                                        for (int j = 0; j < 3; ++j) { yb[i][nb + 1][j] = ybv[j]; }
                                        for (int j = 0; j < 3; ++j) { db[i][nb + 1][j] = dbv[j]; }
                                    }
                                    gs[i][nb + 1] = T(cP[i]) * (yb[i][nb + 1][1] / T(1E10)) + T(cT[i]) * yb[i][nb + 1][2]
                                                    + T(cTT[i]) * yb[i][nb + 1][2] * yb[i][nb + 1][2] + T(c0[i]);
                                }
                                m[i + 1] = mb0[i] + sN[i][nN[i]] * hc[i];
                                for (int j = 0; j < 3; ++j) {
                                    y[i + 1][j] = +yb[i][nN[i]][j];
                                    dy[i + 1][j] = +db[i][nN[i]][j];
                                }
                                cnt[i + 1] = 1;
                                rh[i + 1] = eos_density(y[i + 1][1].v, y[i + 1][2].v, rhI[i][nI[i]].v, npI[i][nI[i]]);
                            }
                        }
                    }
                }
                if (!flI[i]) {
                    ph[i + 1] = pc[i] ? npI[i][nI[i]] : ph[i];
                    if (!(pc[i] && cr[i] && br[i])) {
                        m[i + 1] = +mI[i][nI[i]];
                        for (int j = 0; j < 3; ++j) {
                            y[i + 1][j] = +yI[i][nI[i]][j];
                            dy[i + 1][j] = +dyI[i][nI[i]][j];
                        }
                        cnt[i + 1] = cntI[i][nI[i]];
                        rh[i + 1] = +rhI[i][nI[i]];
                    }
                    if (pc[i] && bg[i]) { h[i + 1] = +hK[i][nI[i]]; } else { h[i + 1] = +hA[i]; }
                    pM[i + 1] = gMI[i][nI[i]].v;
                    pP[i + 1] = gyI[i][nI[i]][1].v;
                    pT[i + 1] = gyI[i][nI[i]][2].v;
                    if (bd) { gM[i + 1] = +m[i + 1]; } else { gM[i + 1] = Mtot - m[i + 1]; }
                    for (int j = 0; j < 3; ++j) { gy[i + 1][j] = +y[i + 1][j]; }
                    gr[i + 1] = +rh[i + 1];
                    gx[i + 1] = +rh[i + 1];
                }
            }
        }
        fl[i] = ((!okA[i] && !rt[i]) || (okA[i] && (fpA[i] || flI[i])));
        if (fl[i]) { n = i + 1; break; }
    }
    const bool failed = (n > 0 && fl[n - 1]);
    if (failed) {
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
    if (failed) {
        for (int j = 3; j >= 0; --j) { adj(out[j]) = T(NAN); }
    } else {
        adj(out[3]) = +y[n][2];
        adj(out[2]) = +y[n][1];
        adj(out[1]) = +y[n][0];
        adj(out[0]) = +m[n];
    }
    for (int i = n - 1; i >= 0; --i) {
        if (okA[i]) {
            if (!fpA[i]) {
                if (!flI[i]) {
                    adj(gx[i + 1]) = +rh[i + 1];
                    adj(gr[i + 1]) = +rh[i + 1];
                    for (int j = 2; j >= 0; --j) { adj(gy[i + 1][j]) = +y[i + 1][j]; }
                    if (bd) { adj(gM[i + 1]) = +m[i + 1]; } else { adj(gM[i + 1]) = Mtot - m[i + 1]; }
                    if (pc[i] && bg[i]) { adj(h[i + 1]) = +hK[i][nI[i]]; } else { adj(h[i + 1]) = +hA[i]; }
                    if (!(pc[i] && cr[i] && br[i])) {
                        adj(rh[i + 1]) = +rhI[i][nI[i]];
                        for (int j = 2; j >= 0; --j) {
                            adj(dy[i + 1][j]) = +dyI[i][nI[i]][j];
                            adj(y[i + 1][j]) = +yI[i][nI[i]][j];
                        }
                        adj(m[i + 1]) = +mI[i][nI[i]];
                    }
                }
                if (pc[i]) {
                    if (!flI[i]) {
                        if (cr[i]) {
                            if (br[i]) {
                                eos_density_adj(y[i + 1][1], y[i + 1][2], rhI[i][nI[i]], npI[i][nI[i]], rh[i + 1]);
                                for (int j = 2; j >= 0; --j) {
                                    adj(dy[i + 1][j]) = +db[i][nN[i]][j];
                                    adj(y[i + 1][j]) = +yb[i][nN[i]][j];
                                }
                                adj(m[i + 1]) = mb0[i] + sN[i][nN[i]] * hc[i];
                                for (int nb = nN[i] - 1; nb >= 0; --nb) {
                                    adj(gs[i][nb + 1]) = T(cP[i]) * (yb[i][nb + 1][1] / T(1E10)) + T(cT[i]) * yb[i][nb + 1][2]
                                                         + T(cTT[i]) * yb[i][nb + 1][2] * yb[i][nb + 1][2] + T(c0[i]);
                                    rkf45_step_adj(mb0[i], sh[i][nb + 1], gyI[i][nI[i]], kb[i], Mtot, gbN[i][nb], dir, ph[i],
                                                   yb[i][nb + 1], eb[i][nb + 1], db[i][nb + 1], gbN[i][nb + 1]);
                                    adj(sh[i][nb + 1]) = sN[i][nb + 1] * hc[i];
                                    adj(sN[i][nb + 1]) = aad::min(aad::max(sN[i][nb] - gs[i][nb] / slope[i][nb], T(0)), T(1));
                                    adj(slope[i][nb]) = hc[i] * (T(cP[i]) * (db[i][nb][1] / T(1E10))
                                                                 + (T(cT[i]) + T(2 * cTT[i]) * yb[i][nb][2]) * db[i][nb][2]);
                                }
                                adj(gs[i][0]) = T(cP[i]) * (yb[i][0][1] / T(1E10)) + T(cT[i]) * yb[i][0][2]
                                                + T(cTT[i]) * yb[i][0][2] * yb[i][0][2] + T(c0[i]);
                                rkf45_step_adj(mb0[i], sh[i][0], gyI[i][nI[i]], kb[i], Mtot, gb2[i], dir, ph[i], yb[i][0],
                                               eb[i][0], db[i][0], gbN[i][0]);
                                adj(sh[i][0]) = sN[i][0] * hc[i];
                                adj(sN[i][0]) = g0[i] / (g0[i] - g1[i]);
                            }
                            adj(g1[i]) = T(cP[i]) * (ye[i][1] / T(1E10)) + T(cT[i]) * ye[i][2]
                                         + T(cTT[i]) * ye[i][2] * ye[i][2] + T(c0[i]);
                            rkf45_step_adj(mb0[i], hc[i], gyI[i][nI[i]], kb[i], Mtot, gb1[i], dir, ph[i], ye[i], ee[i], de[i],
                                           gb2[i]);
                            if (fb[i]) { adj(gb1[i]) = +rb[i]; } else { adj(gb1[i]) = +gb0[i]; }
                            hydro_rhs_adj(mb0[i], gyI[i][nI[i]], Mtot, gb0[i], dir, ph[i], kb[i], rb[i]);
                            adj(gb0[i]) = +grI[i][nI[i]];
                            adj(g0[i]) = T(cP[i]) * (gyI[i][nI[i]][1] / T(1E10)) + T(cT[i]) * gyI[i][nI[i]][2]
                                         + T(cTT[i]) * gyI[i][nI[i]][2] * gyI[i][nI[i]][2] + T(c0[i]);
                            adj(hc[i]) = mI[i][nI[i]] - mb0[i];
                            if (bd) { adj(mb0[i]) = +gMI[i][nI[i]]; } else { adj(mb0[i]) = Mtot - gMI[i][nI[i]]; }
                        }
                    }
                    if (bg[i]) {
                        for (int k = nI[i] - 1; k >= 0; --k) {
                            if (!fh[i][k]) {
                                if (so[i][k]) {
                                    if (!fp2[i][k]) {
                                        eos_density_adj(yI[i][k + 1][1], yI[i][k + 1][2], rhI[i][k], npI[i][k + 1],
                                                        rhI[i][k + 1]);
                                    }
                                } else {
                                    adj(rhI[i][k + 1]) = +rhI[i][k];
                                }
                                if (bf1[i][k]) {
                                    for (int j = 2; j >= 0; --j) { adj(yI[i][k + 1][j]) = +yB[i][k][j]; }
                                    adj(mI[i][k + 1]) = +mB[i][k];
                                    for (int j = 2; j >= 0; --j) { adj(dyI[i][k + 1][j]) = +dyI[i][k][j]; }
                                    adj(gxI[i][k + 1]) = +gxC[i][k];
                                } else {
                                    if (bf2[i][k]) {
                                        for (int j = 2; j >= 0; --j) { adj(yI[i][k + 1][j]) = +yB[i][k][j]; }
                                        adj(mI[i][k + 1]) = +mB[i][k];
                                    } else {
                                        if (rj[i][k]) {
                                            for (int j = 2; j >= 0; --j) { adj(yI[i][k + 1][j]) = +yB[i][k][j]; }
                                            adj(mI[i][k + 1]) = +mB[i][k];
                                        } else {
                                            for (int j = 2; j >= 0; --j) { adj(yI[i][k + 1][j]) = +y1F[i][k][j]; }
                                            adj(mI[i][k + 1]) = t0I[i][k] + hK[i][k + 1];
                                        }
                                    }
                                    for (int j = 2; j >= 0; --j) { adj(dyI[i][k + 1][j]) = +d1F[i][k][j]; }
                                    rkf45_step_adj(t0I[i][k], hK[i][k + 1], yB[i][k], k1F[i][k], Mtot, gxC[i][k], dir, ph[i],
                                                   y1F[i][k], eF[i][k], d1F[i][k], gxI[i][k + 1]);
                                }
                                if (fr[i][k]) { adj(gxC[i][k]) = +rF[i][k]; } else { adj(gxC[i][k]) = +gxB[i][k]; }
                                hydro_rhs_adj(t0I[i][k], yB[i][k], Mtot, gxB[i][k], dir, ph[i], k1F[i][k], rF[i][k]);
                                adj(t0I[i][k]) = +mB[i][k];
                            }
                            if (rs[i][k]) {
                                adj(grI[i][k + 1]) = +grI[i][k];
                                for (int j = 2; j >= 0; --j) { adj(gyI[i][k + 1][j]) = +gyI[i][k][j]; }
                                adj(gMI[i][k + 1]) = +gMI[i][k];
                                if (bd) { adj(mB[i][k]) = +gMI[i][k]; } else { adj(mB[i][k]) = Mtot - gMI[i][k]; }
                                for (int j = 2; j >= 0; --j) { adj(yB[i][k][j]) = +gyI[i][k][j]; }
                                adj(gxB[i][k]) = +grI[i][k];
                            } else {
                                adj(mB[i][k]) = +mI[i][k];
                                for (int j = 2; j >= 0; --j) { adj(yB[i][k][j]) = +yI[i][k][j]; }
                                adj(gxB[i][k]) = +gxI[i][k];
                                adj(grI[i][k + 1]) = +rhI[i][k];
                                for (int j = 2; j >= 0; --j) { adj(gyI[i][k + 1][j]) = +yI[i][k][j]; }
                                if (bd) { adj(gMI[i][k + 1]) = +mI[i][k]; } else { adj(gMI[i][k + 1]) = Mtot - mI[i][k]; }
                            }
                            if (hb[i][k]) { adj(hK[i][k + 1]) = hK[i][k] / T(2); } else { adj(hK[i][k + 1]) = +hK[i][k]; }
                        }
                        adj(hK[i][0]) = T(dmv[i]);
                    }
                }
                eos_density_adj(yI[i][0][1], yI[i][0][2], rh[i], npI[i][0], rhI[i][0]);
            }
        }
        if (okA[i]) {
            adj(grI[i][0]) = +gr[i];
            for (int j = 2; j >= 0; --j) { adj(gyI[i][0][j]) = +gy[i][j]; }
            adj(gMI[i][0]) = +gM[i];
            adj(gxI[i][0]) = +gxE[i];
            for (int j = 2; j >= 0; --j) {
                adj(dyI[i][0][j]) = +dE[i][j];
                adj(yI[i][0][j]) = +yE[i][j];
            }
            adj(hA[i]) = T(hnE[i]);
            adj(mI[i][0]) = +tE[i];
        } else {
            if (rt[i]) {
                for (int j = 2; j >= 0; --j) { adj(dy[i + 1][j]) = +dy[i][j]; }
                adj(gr[i + 1]) = +gr[i];
                for (int j = 2; j >= 0; --j) { adj(gy[i + 1][j]) = +gy[i][j]; }
                adj(gM[i + 1]) = +gM[i];
                adj(gx[i + 1]) = +gxE[i];
                adj(rh[i + 1]) = +rh[i];
                for (int j = 2; j >= 0; --j) { adj(y[i + 1][j]) = +y[i][j]; }
                adj(m[i + 1]) = +m[i];
                adj(h[i + 1]) = T(h[i].v / T(2));
            }
        }
        evolve_step_adj(m[i], y[i], h[i], m_end, dy[i], (cnt[i] > 0) ? 1 : 0, gx[i], Mtot, ode_tol, dir, ph[i], yE[i], dE[i],
                        tE[i], hnE[i], stE[i], gxE[i]);
    }
    for (int j = 2; j >= 0; --j) { adj(dy[0][j]) = T(0); }
    adj(gr[0]) = +rho0;
    for (int j = 2; j >= 0; --j) { adj(gy[0][j]) = +y0[j]; }
    if (bd) { adj(gM[0]) = +m0; } else { adj(gM[0]) = Mtot - m0; }
    adj(gx[0]) = +rho0;
    adj(rh[0]) = +rho0;
    adj(h[0]) = +h0;
    for (int j = 2; j >= 0; --j) { adj(y[0][j]) = +y0[j]; }
    adj(m[0]) = +m0;
}
