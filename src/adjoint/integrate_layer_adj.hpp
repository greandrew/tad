// src/adjoint/integrate_layer_adj.hpp — adjoint of src/forward/tierC/integrate_layer.hpp::integrate_layer (derived via
// derive-adjoint). Host only (AAD_HOST, registry profile = "host"): the layer loop and the phase-boundary halving loop have
// no cap, so their per-pass state lives in std::deque storage (R5 host-only form; the halving loop, nested in pass i, in a
// deque per pass indexed [i][k]) with the executed counts recorded in n and nh[i]; the boundary solve's Newton loop is
// bounded (cap nb_max, count recorded in nn[i]) and stored per pass in arrays of nb_max + 1. m0, y0[0..2], h0, rho0, m_end
// and Mtot are differentiated; P_stop, ode_tol, dir, layer and phase0 are R7 and keep their forward type and position; out
// is an array of pure output slots (DESIGN §4), written once after the loop; ctl is the non-differentiated output (§4,
// R7): T (&ctl)[4], assigned from .v, no reverse statement. The forward's integration state (m, y, dydt, h, rhot, gx, the
// grid point gM/gy/grho) is the SSA state m[i], y[i], dy[i], hs[i], rh[i], gx[i], gM[i], gy[i], gr[i] at the start of
// pass i; the halving loop's state is w*[i][k], entered by value copies of the accepted step (w*[i][0]), and the state of
// pass i + 1 is joined by value copies (+x) from the crossing step or from w*[i][nh[i]] (nh[i] = 0 without halving), or
// from pass i itself after a retried non-finite step. The step lengths are not differentiated after h0 (forward doc): the
// ad<T> locals hs[i + 1] and hk[i][k] hold constants because evolve_step_adj and rkf45_step_adj take the step as ad<T>&
// (evolve_step_adj precedent hs[i + 1] = hn[i]). Every composite call runs on values in the forward sweep (value views
// *_v, rkf45_step_adj precedent) with its outputs assigned from them, and its _adj at the mirrored position. The phase
// ids, counters, statuses, the previous grid point pM/pP/pT, the halving step wh, dm, the boundary coefficients and the
// Newton test's size are R7 values from .v. Mid-body exits (failures) are recorded flags (fl[i], hf[i][k], pf[i][k])
// tested at the end of the body; on failure every output is the constant NaN, so the reverse sweep carries zero seeds.
// The forward's overwrites of g0, g1, gs and slope in the Dunaeva case are a linear local (g0a, g1a, gsa, sla) and a
// join under the recorded du[i]; the Newton loop's exit test on the new state closes its body (the forward's size and
// slope of the state it stops at are dead and not computed).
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
                                  aad::ad<T>& m_end, aad::ad<T>& Mtot, T P_stop, T ode_tol, int dir, int layer, int phase0,
                                  aad::ad<T> (&out)[4], T (&ctl)[4]) {
    // TBR: ME, ok, failure, badfunc, nb_max, g_rel, ta, tb, tc, td, te R7 constexpr constants; hmax R7 from ode_tol; io recorded once from dir (R4); m[i], y[i][j], hs[i], rh[i], gx[i], gM[i], gy[i][j], gr[i], dy[i][j] (layer-loop state at the start of pass i) stored per pass (std::deque, R5); ph[i], cnt[i], reuse[i] R7 control integers stored per pass; pM[i], pP[i], pT[i] R7 values from .v stored per pass; y_v, dy_v, y1_v, d1_v, tn_v, ay_v, kk_v, fy_v, fd_v, yv, gy_v, kb_v, ye_v, de_v, yb_v, db_v R7 value views, read in the forward sweep only; gxe[i], y1[i][j], d1[i][j], tn[i] (evolve_step outputs) stored per pass (R5); hn[i], st[i] R7 values stored per pass; okE[i], rt[i], nf[i], pc[i], hv[i], hfl[i], cr[i], fb[i], du[i], br[i], fl[i] recorded per pass from .v (R4, R5); np[i] R7 control integer recorded per pass; dm R7 from .v, read in the forward sweep only; wm[i][k], wy[i][k][j], wd[i][k][j], wg[i][k], wr[i][k], wgM[i][k], wgy[i][k][j], wgr[i][k] (halving-loop state) stored per halving pass (nested std::deque, R5); wh[i][k], wst[i][k], wnp[i][k], wc[i][k], wpM[i][k], wpP[i][k], wpT[i][k] R7 values stored per halving pass; am[i][k], ay[i][k][j], ag[i][k], hk[i][k], rr[i][k], kk[i][k][j], bg[i][k], fg[i][k], fy[i][k][j], fdd[i][k][j] stored per halving pass (R5); fe[i][k][j] R7 values stored per halving pass; rs[i][k], hf[i][k], fr[i][k], okr[i][k], fin[i][k], acc[i][k], pf[i][k] recorded per halving pass from .v (R4, R5); nh[i] recorded per pass (R5); cP[i], cT[i], cTT[i], c0[i] R7 boundary coefficients stored per pass; mb0[i], hc[i], g0a[i], pb0[i], g0[i], gb0[i], rb[i], kb[i][j], gb1[i], gb2[i], ye[i][j], de[i][j], g1a[i], pb1[i], g1[i], mx[i], rx[i] (crossing step) stored per pass (R5); ee[i][j] R7 values stored per pass; s[i][k], sh[i][k], gbn[i][k], yb[i][k][j], db[i][k][j], gsa[i][k], pbs[i][k], gs[i][k], sla[i][k], pbt[i][k], dTt[i][k], sl[i][k] stored per Newton iteration (R5, cap nb_max); eb[i][k][j] R7 values stored per Newton iteration; size R7 from .v, read in the forward sweep only; nn[i] recorded per pass (R5); n recorded (R5); failed recorded once from fl[n - 1] (R4)
    // ARGS: m0 private; y0 private; h0 private; rho0 private; m_end private; Mtot private; out private
    // ---- forward sweep ----
    constexpr double ME = 5.9722E27;
    constexpr int ok = 0;
    constexpr int failure = 1;
    constexpr int badfunc = 2;
    constexpr int nb_max = 8;
    constexpr double g_rel = 1e-13;
    constexpr double ta = -47.8507, tb = 0, tc = -389.006, td = 0.9932, te = 28.8539;
    const T hmax = T(ME) * ode_tol;
    const bool io = (dir > 0);
    // layer-loop state at the start of pass i
    std::deque<aad::ad<T>> m(1);
    std::deque<aad::ad<T>[3]> y(1);
    std::deque<aad::ad<T>> hs(1);
    std::deque<aad::ad<T>> rh(1);
    std::deque<aad::ad<T>> gx(1);
    std::deque<int> ph(1);
    std::deque<aad::ad<T>> gM(1);
    std::deque<aad::ad<T>[3]> gy(1);
    std::deque<aad::ad<T>> gr(1);
    std::deque<T> pM(1), pP(1), pT(1);
    std::deque<int> cnt(1);
    std::deque<aad::ad<T>[3]> dy(1);
    // pass i: the adaptive step and the recorded decisions
    std::deque<int> reuse, st, np, nh, nn;
    std::deque<aad::ad<T>> gxe, tn;
    std::deque<aad::ad<T>[3]> y1, d1;
    std::deque<T> hn;
    std::deque<bool> okE, rt, nf, pc, hv, hfl, cr, fb, du, br, fl;
    // pass i: the halving loop, halving pass k
    std::deque<std::deque<aad::ad<T>>> wm, wg, wr, wgM, wgr, am, ag, hk, rr, bg, fg;
    std::deque<std::deque<aad::ad<T>[3]>> wy, wd, wgy, ay, kk, fy, fdd;
    std::deque<std::deque<T>> wh, wpM, wpP, wpT;
    std::deque<std::deque<T[3]>> fe;
    std::deque<std::deque<int>> wst, wnp, wc;
    std::deque<std::deque<bool>> rs, hf, fr, okr, fin, acc, pf;
    // pass i: the crossing step and its Newton iterations
    std::deque<T> cP, cT, cTT, c0;
    std::deque<aad::ad<T>> mb0, hc, g0a, pb0, g0, gb0, rb, gb1, gb2, g1a, pb1, g1, mx, rx;
    std::deque<aad::ad<T>[3]> kb, ye, de;
    std::deque<T[3]> ee;
    std::deque<aad::ad<T>[nb_max + 1]> s, sh, gbn, gsa, pbs, gs;
    std::deque<aad::ad<T>[nb_max]> sla, pbt, dTt, sl;
    std::deque<aad::ad<T>[nb_max + 1][3]> yb, db;
    std::deque<T[nb_max + 1][3]> eb;
    m[0] = +m0;
    for (int j = 0; j < 3; ++j) { y[0][j] = +y0[j]; }
    hs[0] = +h0;
    rh[0] = +rho0;
    gx[0] = +rho0;
    ph[0] = phase0;
    if (io) { gM[0] = +m0; } else { gM[0] = Mtot - m0; }
    for (int j = 0; j < 3; ++j) { gy[0][j] = +y0[j]; }
    gr[0] = +rho0;
    pM[0] = gM[0].v;
    pP[0] = y0[1].v;
    pT[0] = y0[2].v;
    cnt[0] = 0;
    for (int j = 0; j < 3; ++j) { dy[0][j] = T(0); }
    int n = 0;
    for (int i = 0; ; ++i) {
        if (!(m[i].v < m_end.v && (io ? y[i][1].v > P_stop : y[i][1].v < P_stop))) { n = i; break; }
        m.emplace_back();  y.emplace_back();  hs.emplace_back();  rh.emplace_back();  gx.emplace_back();  ph.emplace_back();
        gM.emplace_back();  gy.emplace_back();  gr.emplace_back();  pM.emplace_back();  pP.emplace_back();  pT.emplace_back();
        cnt.emplace_back();  dy.emplace_back();
        reuse.emplace_back();  st.emplace_back();  np.emplace_back();  nh.emplace_back();  nn.emplace_back();
        gxe.emplace_back();  tn.emplace_back();  y1.emplace_back();  d1.emplace_back();  hn.emplace_back();
        okE.emplace_back();  rt.emplace_back();  nf.emplace_back();  pc.emplace_back();  hv.emplace_back();
        hfl.emplace_back();  cr.emplace_back();  fb.emplace_back();  du.emplace_back();  br.emplace_back();  fl.emplace_back();
        wm.emplace_back();  wg.emplace_back();  wr.emplace_back();  wgM.emplace_back();  wgr.emplace_back();  am.emplace_back();
        ag.emplace_back();  hk.emplace_back();  rr.emplace_back();  bg.emplace_back();  fg.emplace_back();  wy.emplace_back();
        wd.emplace_back();  wgy.emplace_back();  ay.emplace_back();  kk.emplace_back();  fy.emplace_back();  fdd.emplace_back();
        wh.emplace_back();  wpM.emplace_back();  wpP.emplace_back();  wpT.emplace_back();  fe.emplace_back();
        wst.emplace_back();  wnp.emplace_back();  wc.emplace_back();
        rs.emplace_back();  hf.emplace_back();  fr.emplace_back();  okr.emplace_back();  fin.emplace_back();  acc.emplace_back();
        pf.emplace_back();
        cP.emplace_back();  cT.emplace_back();  cTT.emplace_back();  c0.emplace_back();
        mb0.emplace_back();  hc.emplace_back();  g0a.emplace_back();  pb0.emplace_back();  g0.emplace_back();  gb0.emplace_back();
        rb.emplace_back();  gb1.emplace_back();  gb2.emplace_back();  g1a.emplace_back();  pb1.emplace_back();  g1.emplace_back();
        mx.emplace_back();  rx.emplace_back();  kb.emplace_back();  ye.emplace_back();  de.emplace_back();  ee.emplace_back();
        s.emplace_back();  sh.emplace_back();  gbn.emplace_back();  gsa.emplace_back();  pbs.emplace_back();  gs.emplace_back();
        sla.emplace_back();  pbt.emplace_back();  dTt.emplace_back();  sl.emplace_back();  yb.emplace_back();  db.emplace_back();
        eb.emplace_back();
        reuse[i] = (cnt[i] > 0) ? 1 : 0;
        T y_v[3];
        T dy_v[3];
        for (int j = 0; j < 3; ++j) { y_v[j] = y[i][j].v; dy_v[j] = dy[i][j].v; }
        T y1_v[3];
        T d1_v[3];
        T tn_v = T(0);
        gxe[i] = evolve_step(m[i].v, y_v, hs[i].v, m_end.v, dy_v, reuse[i], gx[i].v, Mtot.v, ode_tol, dir, ph[i], y1_v, d1_v,
                             tn_v, hn[i], st[i]);
        for (int j = 0; j < 3; ++j) { y1[i][j] = y1_v[j]; d1[i][j] = d1_v[j]; }
        tn[i] = tn_v;
        okE[i] = (st[i] == ok);
        rt[i] = !okE[i] && st[i] == badfunc && hs[i].v / T(ME) > T(1E-13);
        if (okE[i]) {
            wm[i].emplace_back();  wy[i].emplace_back();  wd[i].emplace_back();  wg[i].emplace_back();  wr[i].emplace_back();
            wgM[i].emplace_back();  wgy[i].emplace_back();  wgr[i].emplace_back();  wh[i].emplace_back();  wst[i].emplace_back();
            wnp[i].emplace_back();  wc[i].emplace_back();  wpM[i].emplace_back();  wpP[i].emplace_back();  wpT[i].emplace_back();
            wm[i][0] = +tn[i];
            for (int j = 0; j < 3; ++j) { wy[i][0][j] = +y1[i][j]; wd[i][0][j] = +d1[i][j]; }
            wg[i][0] = +gxe[i];
            wgM[i][0] = +gM[i];
            for (int j = 0; j < 3; ++j) { wgy[i][0][j] = +gy[i][j]; }
            wgr[i][0] = +gr[i];
            wst[i][0] = ok;
            wc[i][0] = 1;
            wpM[i][0] = pM[i];
            wpP[i][0] = pP[i];
            wpT[i][0] = pT[i];
            np[i] = magrathea_find_phase(layer, wy[i][0][1].v, wy[i][0][2].v);
            wnp[i][0] = np[i];
            nf[i] = (np[i] < 0);
            if (!nf[i]) {
                wr[i][0] = eos_density(wy[i][0][1].v, wy[i][0][2].v, rh[i].v, np[i]);
                pc[i] = (np[i] != ph[i]);
                const T dm = io ? wm[i][0].v - gM[i].v : gM[i].v - Mtot.v + wm[i][0].v;
                hv[i] = pc[i] && dm > hmax;
                wh[i][0] = hv[i] ? dm : hn[i];
                if (hv[i]) {
                    for (int k = 0; ; ++k) {
                        wm[i].emplace_back();  wy[i].emplace_back();  wd[i].emplace_back();  wg[i].emplace_back();
                        wr[i].emplace_back();  wgM[i].emplace_back();  wgy[i].emplace_back();  wgr[i].emplace_back();
                        wh[i].emplace_back();  wst[i].emplace_back();  wnp[i].emplace_back();  wc[i].emplace_back();
                        wpM[i].emplace_back();  wpP[i].emplace_back();  wpT[i].emplace_back();
                        am[i].emplace_back();  ay[i].emplace_back();  ag[i].emplace_back();  hk[i].emplace_back();
                        rr[i].emplace_back();  kk[i].emplace_back();  bg[i].emplace_back();  fg[i].emplace_back();
                        fy[i].emplace_back();  fdd[i].emplace_back();  fe[i].emplace_back();
                        rs[i].emplace_back();  hf[i].emplace_back();  fr[i].emplace_back();  okr[i].emplace_back();
                        fin[i].emplace_back();  acc[i].emplace_back();  pf[i].emplace_back();
                        wh[i][k + 1] = (wh[i][k] > hmax || wst[i][k] == failure) ? wh[i][k] / T(2) : wh[i][k];
                        rs[i][k] = (wnp[i][k] != ph[i] || wst[i][k] == failure);
                        if (rs[i][k]) {
                            ag[i][k] = +wgr[i][k];
                            for (int j = 0; j < 3; ++j) { ay[i][k][j] = +wgy[i][k][j]; }
                            if (io) { am[i][k] = +wgM[i][k]; } else { am[i][k] = Mtot - wgM[i][k]; }
                            wgM[i][k + 1] = +wgM[i][k];
                            for (int j = 0; j < 3; ++j) { wgy[i][k + 1][j] = +wgy[i][k][j]; }
                            wgr[i][k + 1] = +wgr[i][k];
                            wpM[i][k + 1] = wpM[i][k];
                            wpP[i][k + 1] = wpP[i][k];
                            wpT[i][k + 1] = wpT[i][k];
                        } else {
                            wpM[i][k + 1] = wgM[i][k].v;
                            wpP[i][k + 1] = wgy[i][k][1].v;
                            wpT[i][k + 1] = wgy[i][k][2].v;
                            if (io) { wgM[i][k + 1] = +wm[i][k]; } else { wgM[i][k + 1] = Mtot - wm[i][k]; }
                            for (int j = 0; j < 3; ++j) { wgy[i][k + 1][j] = +wy[i][k][j]; }
                            wgr[i][k + 1] = +wr[i][k];
                            ag[i][k] = +wg[i][k];
                            for (int j = 0; j < 3; ++j) { ay[i][k][j] = +wy[i][k][j]; }
                            am[i][k] = +wm[i][k];
                        }
                        hf[i][k] = (wh[i][k + 1] < hmax / T(10));
                        if (hf[i][k]) {
                            fr[i][k] = false;
                            okr[i][k] = false;
                            fin[i][k] = false;
                            acc[i][k] = false;
                            pf[i][k] = false;
                        } else {
                            hk[i][k] = wh[i][k + 1];
                            T ay_v[3];
                            for (int j = 0; j < 3; ++j) { ay_v[j] = ay[i][k][j].v; }
                            T kk_v[3];
                            rr[i][k] = hydro_rhs(am[i][k].v, ay_v, Mtot.v, ag[i][k].v, dir, ph[i], kk_v);
                            for (int j = 0; j < 3; ++j) { kk[i][k][j] = kk_v[j]; }
                            fr[i][k] = magrathea_finite(rr[i][k].v);
                            if (fr[i][k]) { bg[i][k] = +rr[i][k]; } else { bg[i][k] = +ag[i][k]; }
                            okr[i][k] = fr[i][k] && magrathea_finite(kk[i][k][0].v) && magrathea_finite(kk[i][k][1].v)
                                        && (dir > 0 || magrathea_finite(kk[i][k][2].v));
                            if (okr[i][k]) {
                                T fy_v[3];
                                T fd_v[3];
                                fg[i][k] = rkf45_step(am[i][k].v, hk[i][k].v, ay_v, kk_v, Mtot.v, bg[i][k].v, dir, ph[i], fy_v,
                                                      fe[i][k], fd_v);
                                for (int j = 0; j < 3; ++j) { fy[i][k][j] = fy_v[j]; fdd[i][k][j] = fd_v[j]; }
                                fin[i][k] = magrathea_finite(fy[i][k][0].v) && magrathea_finite(fy[i][k][1].v)
                                            && magrathea_finite(fy[i][k][2].v) && magrathea_finite(fdd[i][k][0].v)
                                            && magrathea_finite(fdd[i][k][1].v) && (dir > 0 || magrathea_finite(fdd[i][k][2].v));
                                const T yv[3] = {fy[i][k][0].v, fy[i][k][1].v, fy[i][k][2].v};
                                acc[i][k] = fin[i][k] && !(rkf45_hnew(wh[i][k + 1], yv, fe[i][k], ode_tol) < wh[i][k + 1]);
                            } else {
                                fin[i][k] = false;
                                acc[i][k] = false;
                            }
                            wst[i][k + 1] = (!okr[i][k] || !fin[i][k]) ? badfunc : (acc[i][k] ? ok : failure);
                            if (okr[i][k]) {
                                wg[i][k + 1] = +fg[i][k];
                                for (int j = 0; j < 3; ++j) { wd[i][k + 1][j] = +fdd[i][k][j]; }
                            } else {
                                wg[i][k + 1] = +bg[i][k];
                                for (int j = 0; j < 3; ++j) { wd[i][k + 1][j] = +wd[i][k][j]; }
                            }
                            if (acc[i][k]) {
                                wc[i][k + 1] = (rs[i][k] ? 0 : wc[i][k]) + 1;
                                wm[i][k + 1] = am[i][k] + hk[i][k];
                                for (int j = 0; j < 3; ++j) { wy[i][k + 1][j] = +fy[i][k][j]; }
                                wnp[i][k + 1] = magrathea_find_phase(layer, wy[i][k + 1][1].v, wy[i][k + 1][2].v);
                                pf[i][k] = (wnp[i][k + 1] < 0);
                                if (!pf[i][k]) {
                                    wr[i][k + 1] = eos_density(wy[i][k + 1][1].v, wy[i][k + 1][2].v, wr[i][k].v, wnp[i][k + 1]);
                                }
                            } else {
                                wc[i][k + 1] = rs[i][k] ? 0 : wc[i][k];
                                wm[i][k + 1] = +am[i][k];
                                for (int j = 0; j < 3; ++j) { wy[i][k + 1][j] = +ay[i][k][j]; }
                                wnp[i][k + 1] = wnp[i][k];
                                pf[i][k] = false;
                                wr[i][k + 1] = +wr[i][k];
                            }
                        }
                        if (hf[i][k] || pf[i][k] || !(wh[i][k + 1] > hmax)) {
                            nh[i] = k + 1;
                            hfl[i] = hf[i][k] || pf[i][k];
                            break;
                        }
                    }
                } else {
                    nh[i] = 0;
                    hfl[i] = false;
                }
                if (!hfl[i]) {
                    const int q = nh[i];
                    cr[i] = pc[i] && wst[i][q] == ok && wnp[i][q] != ph[i];
                    if (cr[i]) {
                        const int qp = (ph[i] > wnp[i][q]) ? ph[i] : wnp[i][q];
                        if (layer == 2) {
                            if (qp == 8) {
                                cP[i] = T(1);  cT[i] = T(0);  cTT[i] = T(0);  c0[i] = T(-0.208566);  du[i] = false;
                            } else if (qp == 9) {
                                cP[i] = T(1);  cT[i] = T(0);  cTT[i] = T(0);  c0[i] = T(-0.6324);  du[i] = false;
                            } else if (qp == 10) {
                                if (wgy[i][q][1].v / T(1E10) < T(2.216)) {
                                    cP[i] = T(1);  cT[i] = T(0);  cTT[i] = T(0);  c0[i] = T(0);  du[i] = true;
                                } else {
                                    cP[i] = T(1);  cT[i] = T(0);  cTT[i] = T(0);  c0[i] = T(-2.216);  du[i] = false;
                                }
                            } else {
                                cP[i] = T(1);  cT[i] = T(0);  cTT[i] = T(0);  c0[i] = T(-30.9);  du[i] = false;
                            }
                        } else if (layer == 0) {
                            const bool line1 = T(12.8) * (wgy[i][q][1].v / T(1E10)) + T(2424)
                                               >= T(13.7) * (wgy[i][q][1].v / T(1E10)) + T(2328);
                            cP[i] = line1 ? T(-12.8) : T(-13.7);  cT[i] = T(1);  cTT[i] = T(0);  c0[i] = line1 ? T(-2424) : T(-2328);
                            du[i] = false;
                        } else if (qp == 6) {
                            cP[i] = T(1);  cT[i] = T(-7E-3);  cTT[i] = T(0);  c0[i] = T(-112.5);  du[i] = false;
                        } else if (qp == 5) {
                            cP[i] = T(1);  cT[i] = T(2.12E-4);  cTT[i] = T(3.49E-7);  c0[i] = T(-24.3);  du[i] = false;
                        } else if (qp == 4) {
                            cP[i] = T(1);  cT[i] = T(-6.05E-3);  cTT[i] = T(0);  c0[i] = T(-8.69);  du[i] = false;
                        } else {
                            cP[i] = T(1);  cT[i] = T(-2.76E-3);  cTT[i] = T(0);  c0[i] = T(-9.45);  du[i] = false;
                        }
                        if (io) { mb0[i] = +wgM[i][q]; } else { mb0[i] = Mtot - wgM[i][q]; }
                        hc[i] = wm[i][q] - mb0[i];
                        g0a[i] = cP[i] * (wgy[i][q][1] / T(1E10)) + cT[i] * wgy[i][q][2] + cTT[i] * wgy[i][q][2] * wgy[i][q][2] + c0[i];
                        if (du[i]) {
                            pb0[i] = wgy[i][q][1] / T(1E10) * T(1E4);
                            g0[i] = wgy[i][q][2] - (T(ta) + T(tb) * pb0[i] + T(tc) * aad::log(pb0[i]) + T(td) / pb0[i]
                                                    + T(te) * aad::sqrt(pb0[i]));
                        } else {
                            g0[i] = +g0a[i];
                        }
                        gb0[i] = +wgr[i][q];
                        T gy_v[3];
                        for (int j = 0; j < 3; ++j) { gy_v[j] = wgy[i][q][j].v; }
                        T kb_v[3];
                        rb[i] = hydro_rhs(mb0[i].v, gy_v, Mtot.v, gb0[i].v, dir, ph[i], kb_v);
                        for (int j = 0; j < 3; ++j) { kb[i][j] = kb_v[j]; }
                        fb[i] = magrathea_finite(rb[i].v);
                        if (fb[i]) { gb1[i] = +rb[i]; } else { gb1[i] = +gb0[i]; }
                        T ye_v[3];
                        T de_v[3];
                        gb2[i] = rkf45_step(mb0[i].v, hc[i].v, gy_v, kb_v, Mtot.v, gb1[i].v, dir, ph[i], ye_v, ee[i], de_v);
                        for (int j = 0; j < 3; ++j) { ye[i][j] = ye_v[j]; de[i][j] = de_v[j]; }
                        g1a[i] = cP[i] * (ye[i][1] / T(1E10)) + cT[i] * ye[i][2] + cTT[i] * ye[i][2] * ye[i][2] + c0[i];
                        if (du[i]) {
                            pb1[i] = ye[i][1] / T(1E10) * T(1E4);
                            g1[i] = ye[i][2] - (T(ta) + T(tb) * pb1[i] + T(tc) * aad::log(pb1[i]) + T(td) / pb1[i]
                                                + T(te) * aad::sqrt(pb1[i]));
                        } else {
                            g1[i] = +g1a[i];
                        }
                        br[i] = magrathea_finite(g1[i].v)
                                && ((g0[i].v < T(0) && g1[i].v > T(0)) || (g0[i].v > T(0) && g1[i].v < T(0)));
                        if (br[i]) {
                            s[i][0] = g0[i] / (g0[i] - g1[i]);
                            sh[i][0] = s[i][0] * hc[i];
                            T yb_v[3];
                            T db_v[3];
                            gbn[i][0] = rkf45_step(mb0[i].v, sh[i][0].v, gy_v, kb_v, Mtot.v, gb2[i].v, dir, ph[i], yb_v, eb[i][0],
                                                   db_v);
                            for (int j = 0; j < 3; ++j) { yb[i][0][j] = yb_v[j]; db[i][0][j] = db_v[j]; }
                            gsa[i][0] = cP[i] * (yb[i][0][1] / T(1E10)) + cT[i] * yb[i][0][2] + cTT[i] * yb[i][0][2] * yb[i][0][2]
                                        + c0[i];
                            if (du[i]) {
                                pbs[i][0] = yb[i][0][1] / T(1E10) * T(1E4);
                                gs[i][0] = yb[i][0][2] - (T(ta) + T(tb) * pbs[i][0] + T(tc) * aad::log(pbs[i][0])
                                                          + T(td) / pbs[i][0] + T(te) * aad::sqrt(pbs[i][0]));
                            } else {
                                gs[i][0] = +gsa[i][0];
                            }
                            nn[i] = nb_max;
                            for (int k = 0; k < nb_max; ++k) {
                                sla[i][k] = hc[i] * (cP[i] * (db[i][k][1] / T(1E10)) + (cT[i] + T(2) * cTT[i] * yb[i][k][2]) * db[i][k][2]);
                                if (du[i]) {
                                    pbt[i][k] = yb[i][k][1] / T(1E10) * T(1E4);
                                    dTt[i][k] = T(tb) + T(tc) / pbt[i][k] - T(td) / (pbt[i][k] * pbt[i][k])
                                                + T(te) / (T(2) * aad::sqrt(pbt[i][k]));
                                    sl[i][k] = hc[i] * (-dTt[i][k] * T(1E-6) * db[i][k][1] + db[i][k][2]);
                                } else {
                                    sl[i][k] = +sla[i][k];
                                }
                                s[i][k + 1] = aad::min(aad::max(s[i][k] - gs[i][k] / sl[i][k], T(-1)), T(2));
                                sh[i][k + 1] = s[i][k + 1] * hc[i];
                                T ybn_v[3];
                                T dbn_v[3];
                                gbn[i][k + 1] = rkf45_step(mb0[i].v, sh[i][k + 1].v, gy_v, kb_v, Mtot.v, gbn[i][k].v, dir, ph[i],
                                                           ybn_v, eb[i][k + 1], dbn_v);
                                for (int j = 0; j < 3; ++j) { yb[i][k + 1][j] = ybn_v[j]; db[i][k + 1][j] = dbn_v[j]; }
                                gsa[i][k + 1] = cP[i] * (yb[i][k + 1][1] / T(1E10)) + cT[i] * yb[i][k + 1][2]
                                                + cTT[i] * yb[i][k + 1][2] * yb[i][k + 1][2] + c0[i];
                                if (du[i]) {
                                    pbs[i][k + 1] = yb[i][k + 1][1] / T(1E10) * T(1E4);
                                    gs[i][k + 1] = yb[i][k + 1][2] - (T(ta) + T(tb) * pbs[i][k + 1] + T(tc) * aad::log(pbs[i][k + 1])
                                                                      + T(td) / pbs[i][k + 1] + T(te) * aad::sqrt(pbs[i][k + 1]));
                                } else {
                                    gs[i][k + 1] = +gsa[i][k + 1];
                                }
                                T size;
                                if (du[i]) {
                                    const T pb = yb[i][k + 1][1].v / T(1E10) * T(1E4);
                                    size = aad::abs(yb[i][k + 1][2].v) + aad::abs(T(ta)) + aad::abs(T(tb) * pb)
                                           + aad::abs(T(tc) * aad::log(pb)) + aad::abs(T(td) / pb) + aad::abs(T(te) * aad::sqrt(pb));
                                } else {
                                    size = aad::abs(cP[i] * (yb[i][k + 1][1].v / T(1E10))) + aad::abs(cT[i] * yb[i][k + 1][2].v)
                                           + aad::abs(cTT[i] * yb[i][k + 1][2].v * yb[i][k + 1][2].v) + aad::abs(c0[i]);
                                }
                                if (!(aad::abs(gs[i][k + 1].v) > T(g_rel) * size)) { nn[i] = k + 1; break; }
                            }
                            mx[i] = mb0[i] + s[i][nn[i]] * hc[i];
                            rx[i] = eos_density(yb[i][nn[i]][1].v, yb[i][nn[i]][2].v, wr[i][q].v, wnp[i][q]);
                        }
                    } else {
                        br[i] = false;
                    }
                    if (cr[i] && br[i]) {
                        m[i + 1] = +mx[i];
                        for (int j = 0; j < 3; ++j) { y[i + 1][j] = +yb[i][nn[i]][j]; dy[i + 1][j] = +db[i][nn[i]][j]; }
                        rh[i + 1] = +rx[i];
                        cnt[i + 1] = 1;
                    } else {
                        m[i + 1] = +wm[i][q];
                        for (int j = 0; j < 3; ++j) { y[i + 1][j] = +wy[i][q][j]; dy[i + 1][j] = +wd[i][q][j]; }
                        rh[i + 1] = +wr[i][q];
                        cnt[i + 1] = wc[i][q];
                    }
                    hs[i + 1] = wh[i][q];
                    ph[i + 1] = wnp[i][q];
                    pM[i + 1] = wgM[i][q].v;
                    pP[i + 1] = wgy[i][q][1].v;
                    pT[i + 1] = wgy[i][q][2].v;
                    if (io) { gM[i + 1] = +m[i + 1]; } else { gM[i + 1] = Mtot - m[i + 1]; }
                    for (int j = 0; j < 3; ++j) { gy[i + 1][j] = +y[i + 1][j]; }
                    gr[i + 1] = +rh[i + 1];
                    gx[i + 1] = +rh[i + 1];
                }
            }
        } else if (rt[i]) {
            m[i + 1] = +m[i];
            for (int j = 0; j < 3; ++j) { y[i + 1][j] = +y[i][j]; dy[i + 1][j] = +dy[i][j]; }
            hs[i + 1] = hs[i].v / T(2);
            cnt[i + 1] = 0;
            gx[i + 1] = +gxe[i];
            rh[i + 1] = +rh[i];
            ph[i + 1] = ph[i];
            gM[i + 1] = +gM[i];
            for (int j = 0; j < 3; ++j) { gy[i + 1][j] = +gy[i][j]; }
            gr[i + 1] = +gr[i];
            pM[i + 1] = pM[i];
            pP[i + 1] = pP[i];
            pT[i + 1] = pT[i];
        }
        fl[i] = okE[i] ? (nf[i] || hfl[i]) : !rt[i];
        if (fl[i]) { n = i + 1; break; }
    }
    const bool failed = (n > 0 && fl[n - 1]);
    if (failed) {
        for (int j = 0; j < 4; ++j) { out[j] = T(NAN); ctl[j] = T(NAN); }
    } else {
        out[0] = +m[n];
        out[1] = +y[n][0];
        out[2] = +y[n][1];
        out[3] = +y[n][2];
        ctl[0] = hs[n].v;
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
        if (okE[i]) {
            if (!nf[i]) {
                if (!hfl[i]) {
                    const int q = nh[i];
                    adj(gx[i + 1]) = +rh[i + 1];
                    adj(gr[i + 1]) = +rh[i + 1];
                    for (int j = 2; j >= 0; --j) { adj(gy[i + 1][j]) = +y[i + 1][j]; }
                    if (io) { adj(gM[i + 1]) = +m[i + 1]; } else { adj(gM[i + 1]) = Mtot - m[i + 1]; }
                    adj(hs[i + 1]) = wh[i][q];
                    if (cr[i] && br[i]) {
                        adj(rh[i + 1]) = +rx[i];
                        for (int j = 2; j >= 0; --j) { adj(dy[i + 1][j]) = +db[i][nn[i]][j]; adj(y[i + 1][j]) = +yb[i][nn[i]][j]; }
                        adj(m[i + 1]) = +mx[i];
                    } else {
                        adj(rh[i + 1]) = +wr[i][q];
                        for (int j = 2; j >= 0; --j) { adj(dy[i + 1][j]) = +wd[i][q][j]; adj(y[i + 1][j]) = +wy[i][q][j]; }
                        adj(m[i + 1]) = +wm[i][q];
                    }
                    if (cr[i]) {
                        if (br[i]) {
                            eos_density_adj(yb[i][nn[i]][1], yb[i][nn[i]][2], wr[i][q], wnp[i][q], rx[i]);
                            adj(mx[i]) = mb0[i] + s[i][nn[i]] * hc[i];
                            for (int k = nn[i] - 1; k >= 0; --k) {
                                if (du[i]) {
                                    adj(gs[i][k + 1]) = yb[i][k + 1][2] - (T(ta) + T(tb) * pbs[i][k + 1] + T(tc) * aad::log(pbs[i][k + 1])
                                                                           + T(td) / pbs[i][k + 1] + T(te) * aad::sqrt(pbs[i][k + 1]));
                                    adj(pbs[i][k + 1]) = yb[i][k + 1][1] / T(1E10) * T(1E4);
                                } else {
                                    adj(gs[i][k + 1]) = +gsa[i][k + 1];
                                }
                                adj(gsa[i][k + 1]) = cP[i] * (yb[i][k + 1][1] / T(1E10)) + cT[i] * yb[i][k + 1][2]
                                                     + cTT[i] * yb[i][k + 1][2] * yb[i][k + 1][2] + c0[i];
                                rkf45_step_adj(mb0[i], sh[i][k + 1], wgy[i][q], kb[i], Mtot, gbn[i][k], dir, ph[i], yb[i][k + 1],
                                               eb[i][k + 1], db[i][k + 1], gbn[i][k + 1]);
                                adj(sh[i][k + 1]) = s[i][k + 1] * hc[i];
                                adj(s[i][k + 1]) = aad::min(aad::max(s[i][k] - gs[i][k] / sl[i][k], T(-1)), T(2));
                                if (du[i]) {
                                    adj(sl[i][k]) = hc[i] * (-dTt[i][k] * T(1E-6) * db[i][k][1] + db[i][k][2]);
                                    adj(dTt[i][k]) = T(tb) + T(tc) / pbt[i][k] - T(td) / (pbt[i][k] * pbt[i][k])
                                                     + T(te) / (T(2) * aad::sqrt(pbt[i][k]));
                                    adj(pbt[i][k]) = yb[i][k][1] / T(1E10) * T(1E4);
                                } else {
                                    adj(sl[i][k]) = +sla[i][k];
                                }
                                adj(sla[i][k]) = hc[i] * (cP[i] * (db[i][k][1] / T(1E10)) + (cT[i] + T(2) * cTT[i] * yb[i][k][2]) * db[i][k][2]);
                            }
                            if (du[i]) {
                                adj(gs[i][0]) = yb[i][0][2] - (T(ta) + T(tb) * pbs[i][0] + T(tc) * aad::log(pbs[i][0])
                                                               + T(td) / pbs[i][0] + T(te) * aad::sqrt(pbs[i][0]));
                                adj(pbs[i][0]) = yb[i][0][1] / T(1E10) * T(1E4);
                            } else {
                                adj(gs[i][0]) = +gsa[i][0];
                            }
                            adj(gsa[i][0]) = cP[i] * (yb[i][0][1] / T(1E10)) + cT[i] * yb[i][0][2] + cTT[i] * yb[i][0][2] * yb[i][0][2]
                                             + c0[i];
                            rkf45_step_adj(mb0[i], sh[i][0], wgy[i][q], kb[i], Mtot, gb2[i], dir, ph[i], yb[i][0], eb[i][0], db[i][0],
                                           gbn[i][0]);
                            adj(sh[i][0]) = s[i][0] * hc[i];
                            adj(s[i][0]) = g0[i] / (g0[i] - g1[i]);
                        }
                        if (du[i]) {
                            adj(g1[i]) = ye[i][2] - (T(ta) + T(tb) * pb1[i] + T(tc) * aad::log(pb1[i]) + T(td) / pb1[i]
                                                     + T(te) * aad::sqrt(pb1[i]));
                            adj(pb1[i]) = ye[i][1] / T(1E10) * T(1E4);
                        } else {
                            adj(g1[i]) = +g1a[i];
                        }
                        adj(g1a[i]) = cP[i] * (ye[i][1] / T(1E10)) + cT[i] * ye[i][2] + cTT[i] * ye[i][2] * ye[i][2] + c0[i];
                        rkf45_step_adj(mb0[i], hc[i], wgy[i][q], kb[i], Mtot, gb1[i], dir, ph[i], ye[i], ee[i], de[i], gb2[i]);
                        if (fb[i]) { adj(gb1[i]) = +rb[i]; } else { adj(gb1[i]) = +gb0[i]; }
                        hydro_rhs_adj(mb0[i], wgy[i][q], Mtot, gb0[i], dir, ph[i], kb[i], rb[i]);
                        adj(gb0[i]) = +wgr[i][q];
                        if (du[i]) {
                            adj(g0[i]) = wgy[i][q][2] - (T(ta) + T(tb) * pb0[i] + T(tc) * aad::log(pb0[i]) + T(td) / pb0[i]
                                                         + T(te) * aad::sqrt(pb0[i]));
                            adj(pb0[i]) = wgy[i][q][1] / T(1E10) * T(1E4);
                        } else {
                            adj(g0[i]) = +g0a[i];
                        }
                        adj(g0a[i]) = cP[i] * (wgy[i][q][1] / T(1E10)) + cT[i] * wgy[i][q][2] + cTT[i] * wgy[i][q][2] * wgy[i][q][2]
                                      + c0[i];
                        adj(hc[i]) = wm[i][q] - mb0[i];
                        if (io) { adj(mb0[i]) = +wgM[i][q]; } else { adj(mb0[i]) = Mtot - wgM[i][q]; }
                    }
                }
                if (hv[i]) {
                    for (int k = nh[i] - 1; k >= 0; --k) {
                        if (!hf[i][k]) {
                            if (acc[i][k]) {
                                if (!pf[i][k]) {
                                    eos_density_adj(wy[i][k + 1][1], wy[i][k + 1][2], wr[i][k], wnp[i][k + 1], wr[i][k + 1]);
                                }
                                for (int j = 2; j >= 0; --j) { adj(wy[i][k + 1][j]) = +fy[i][k][j]; }
                                adj(wm[i][k + 1]) = am[i][k] + hk[i][k];
                            } else {
                                adj(wr[i][k + 1]) = +wr[i][k];
                                for (int j = 2; j >= 0; --j) { adj(wy[i][k + 1][j]) = +ay[i][k][j]; }
                                adj(wm[i][k + 1]) = +am[i][k];
                            }
                            if (okr[i][k]) {
                                for (int j = 2; j >= 0; --j) { adj(wd[i][k + 1][j]) = +fdd[i][k][j]; }
                                adj(wg[i][k + 1]) = +fg[i][k];
                            } else {
                                for (int j = 2; j >= 0; --j) { adj(wd[i][k + 1][j]) = +wd[i][k][j]; }
                                adj(wg[i][k + 1]) = +bg[i][k];
                            }
                            if (okr[i][k]) {
                                rkf45_step_adj(am[i][k], hk[i][k], ay[i][k], kk[i][k], Mtot, bg[i][k], dir, ph[i], fy[i][k], fe[i][k],
                                               fdd[i][k], fg[i][k]);
                            }
                            if (fr[i][k]) { adj(bg[i][k]) = +rr[i][k]; } else { adj(bg[i][k]) = +ag[i][k]; }
                            hydro_rhs_adj(am[i][k], ay[i][k], Mtot, ag[i][k], dir, ph[i], kk[i][k], rr[i][k]);
                            adj(hk[i][k]) = wh[i][k + 1];
                        }
                        if (rs[i][k]) {
                            adj(wgr[i][k + 1]) = +wgr[i][k];
                            for (int j = 2; j >= 0; --j) { adj(wgy[i][k + 1][j]) = +wgy[i][k][j]; }
                            adj(wgM[i][k + 1]) = +wgM[i][k];
                            if (io) { adj(am[i][k]) = +wgM[i][k]; } else { adj(am[i][k]) = Mtot - wgM[i][k]; }
                            for (int j = 2; j >= 0; --j) { adj(ay[i][k][j]) = +wgy[i][k][j]; }
                            adj(ag[i][k]) = +wgr[i][k];
                        } else {
                            adj(am[i][k]) = +wm[i][k];
                            for (int j = 2; j >= 0; --j) { adj(ay[i][k][j]) = +wy[i][k][j]; }
                            adj(ag[i][k]) = +wg[i][k];
                            adj(wgr[i][k + 1]) = +wr[i][k];
                            for (int j = 2; j >= 0; --j) { adj(wgy[i][k + 1][j]) = +wy[i][k][j]; }
                            if (io) { adj(wgM[i][k + 1]) = +wm[i][k]; } else { adj(wgM[i][k + 1]) = Mtot - wm[i][k]; }
                        }
                    }
                }
                eos_density_adj(wy[i][0][1], wy[i][0][2], rh[i], np[i], wr[i][0]);
            }
            adj(wgr[i][0]) = +gr[i];
            for (int j = 2; j >= 0; --j) { adj(wgy[i][0][j]) = +gy[i][j]; }
            adj(wgM[i][0]) = +gM[i];
            adj(wg[i][0]) = +gxe[i];
            for (int j = 2; j >= 0; --j) { adj(wd[i][0][j]) = +d1[i][j]; adj(wy[i][0][j]) = +y1[i][j]; }
            adj(wm[i][0]) = +tn[i];
        } else if (rt[i]) {
            adj(gr[i + 1]) = +gr[i];
            for (int j = 2; j >= 0; --j) { adj(gy[i + 1][j]) = +gy[i][j]; }
            adj(gM[i + 1]) = +gM[i];
            adj(rh[i + 1]) = +rh[i];
            adj(gx[i + 1]) = +gxe[i];
            adj(hs[i + 1]) = hs[i].v / T(2);
            for (int j = 2; j >= 0; --j) { adj(dy[i + 1][j]) = +dy[i][j]; adj(y[i + 1][j]) = +y[i][j]; }
            adj(m[i + 1]) = +m[i];
        }
        evolve_step_adj(m[i], y[i], hs[i], m_end, dy[i], reuse[i], gx[i], Mtot, ode_tol, dir, ph[i], y1[i], d1[i], tn[i],
                        hn[i], st[i], gxe[i]);
    }
    for (int j = 2; j >= 0; --j) { adj(dy[0][j]) = T(0); }
    adj(gr[0]) = +rho0;
    for (int j = 2; j >= 0; --j) { adj(gy[0][j]) = +y0[j]; }
    if (io) { adj(gM[0]) = +m0; } else { adj(gM[0]) = Mtot - m0; }
    adj(gx[0]) = +rho0;
    adj(rh[0]) = +rho0;
    adj(hs[0]) = +h0;
    for (int j = 2; j >= 0; --j) { adj(y[0][j]) = +y0[j]; }
    adj(m[0]) = +m0;
}
