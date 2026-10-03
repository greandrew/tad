// src/adjoint/integrate_layer_adj.hpp — adjoint of src/forward/tierC/integrate_layer.hpp::integrate_layer (derived via
// derive-adjoint). Host only (AAD_HOST, registry profile = "host"): the layer loop and the halving loop have no cap (R5
// host-only form, std::deque storage, executed counts recorded in n and nd[i]); the boundary solve is bounded (cap
// nb_max = 8, count recorded in nbn[i]). m0, y0[0..2], h0, rho0, m_end and Mtot are differentiated inputs (y0 a
// pure-input array, never assigned); P_stop and ode_tol (R7, plain T), dir, layer and phase0 (control integers) keep their
// position. out[0..3] are pure output slots written once per path; ctl[0..3] is the non-differentiated output (§4, R7):
// plain T, set from .v as the forward sets it, no reverse statement.
// SSA. Loop-carried state at the start of layer iteration i: M[i] (m), Y[i][k] (y), H[i] (h), R[i] (rhot), GX[i] (gx),
// GM[i] (gM), GY[i][k] (gy), GR[i] (grho), D[i][k] (dydt), all ad<T>; ph[i] (phase), cn[i] (count) control integers;
// PM[i], PP[i], PT[i] (pM, pP, pT) plain T: they only feed ctl (R7). Every forward write of a state variable is a new SSA
// local; branch merges are value copies (+x, R8) into the next local. Iteration i: evolve_step on values writes its
// output slots Md[i][0] (tn), Yd[i][0][k] (y1), Dd[i][0][k] (d1) and its returned guess GXd[i][0]; the forward's copies
// m = tn, y = y1, dydt = d1 are propagated (the slots are the state after the step). acc[i] (accepted), rt[i] (halving
// retry) recorded; h after the step is hE[i] (T(hn[i]) or T(H[i].v / T(2)), constants as the forward's S(...)); the
// retry path copies the state into [i+1]. np[i] = new phase, pf[i] its failure; Rd[i][0] = eos_density (rhot).
// GMd/GYd/GRd[i][0] are entry copies of the grid point; Hd[i][0] = T(DM[i]) when the phase changed (pc[i]) with
// dm > hmax (bd[i]), else +hE[i]. Halving step j of iteration i reads the state [i][j] and writes [i][j+1]: ha (halve
// h), rs (restore: Mb/Yb/GXb from the grid point, else a new grid point GMd/GYd/GRd[i][j+1]), lo (h < hmax/10: fail),
// the fixed step (RR/K1 = hydro_rhs, fr, GXr, fk, rkf45_step -> GXd[i][j+1], Y1, Ed, D1, fy, rj, ac = accepted), e: npd
// and Rd[i][j+1] (fe: failure). df[i] records a failure in the halving loop, nd[i] its step count. The crossing step
// (cq[i]) from the last grid point [i][nd[i]]: cut constants CP/CT/CTT/C0[i] (R7, recorded per iteration), MB0, HC, G0,
// GB[i][0..11] (the guess gb: 0 = grho, 1 after the finite test fb[i], 2 after the full step, 3 after the chord step,
// nb+4 after Newton step nb), RB/KB = hydro_rhs, YE/EE/DE = the full step, G1, br[i] (bracketed); SS[i][0] chord, then
// Newton SL (slope), SS, SH (= s * hc, the step argument), YB/EB/DB, GS per iteration; size is plain T (R7, used only in
// the exit test). mF/yF/dF/rF[i] = the state before the final grid point (crossing result or copies of [i][nd[i]]); the
// grid point writes [i+1]. Composite calls (§4): evolve_step, hydro_rhs, rkf45_step and eos_density on values in the
// forward sweep with plain-T value views of their array arguments (R7, forward sweep only, no mirror; evolve_step_adj
// precedent), evolve_step_adj, hydro_rhs_adj, rkf45_step_adj and eos_density_adj on the ad<T> objects at the mirrored
// positions; magrathea_find_phase, magrathea_finite and rkf45_hnew are control on values (R7), never differentiated.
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
    // TBR: ME R7 constant; ok R7 constant; failure R7 constant; badfunc R7 constant; nb_max R7 constant; g_rel R7 constant; din recorded once (R4); hmax R7 constant; M[i] stored per iteration (R5, std::deque); Y[i][k] stored per iteration (R5, std::deque); H[i] stored per iteration (R5, std::deque); R[i] stored per iteration (R5, std::deque); GX[i] stored per iteration (R5, std::deque); GM[i] stored per iteration (R5, std::deque); GY[i][k] stored per iteration (R5, std::deque); GR[i] stored per iteration (R5, std::deque); D[i][k] stored per iteration (R5, std::deque); ph[i] control integer per iteration (R7); cn[i] control integer per iteration (R7); PM[i] plain T per iteration (R7); PP[i] plain T per iteration (R7); PT[i] plain T per iteration (R7); ru[i] control integer per iteration (R7); yE_v[k] plain-T value view (R7), forward sweep only; dE_v[k] plain-T value view (R7), forward sweep only; y1_v[k] plain-T value view (R7), forward sweep only; d1_v[k] plain-T value view (R7), forward sweep only; tn_v plain-T value view (R7), forward sweep only; Md[i][0] evolve_step output slot stored per iteration, value recomputed identically by evolve_step_adj; Yd[i][0][k] evolve_step output slot stored per iteration, value recomputed identically by evolve_step_adj; Dd[i][0][k] evolve_step output slot stored per iteration, value recomputed identically by evolve_step_adj; GXd[i][0] evolve_step output stored per iteration, value recomputed identically by evolve_step_adj; hn[i] non-differentiated per iteration (R7), rewritten identically by evolve_step_adj; st[i] control integer per iteration (R7), rewritten identically by evolve_step_adj; acc[i] recorded once per iteration (R4); rt[i] recorded once per iteration (R4); hE[i] stored per iteration (R5, std::deque); fl[i] recorded once per iteration (R4); np[i] control integer per iteration (R7); pf[i] recorded once per iteration (R4); Rd[i][0] eos_density output stored per iteration, value recomputed identically by eos_density_adj; GMd[i][0] stored per iteration (R5, std::deque); GYd[i][0][k] stored per iteration (R5, std::deque); GRd[i][0] stored per iteration (R5, std::deque); PMd[i][j] plain T per step (R7); PPd[i][j] plain T per step (R7); PTd[i][j] plain T per step (R7); sd[i][j] control integer per step (R7); npd[i][j] control integer per step (R7); cd[i][j] control integer per step (R7); pc[i] recorded once per iteration (R4); DM[i] plain T per iteration (R7); bd[i] recorded once per iteration (R4); Hd[i][j] stored per step (R5, std::deque); nd[i] recorded (R5); ha[i][j] recorded once per step (R4); rs[i][j] recorded once per step (R4); GXb[i][j] stored per step (R5, std::deque); Yb[i][j][k] stored per step (R5, std::deque); Mb[i][j] stored per step (R5, std::deque); GMd[i][j] stored per step (R5, std::deque); GYd[i][j][k] stored per step (R5, std::deque); GRd[i][j] stored per step (R5, std::deque); lo[i][j] recorded once per step (R4); df[i] recorded once per iteration (R4); yb_v[k] plain-T value view (R7), forward sweep only; k1_v[k] plain-T value view (R7), forward sweep only; RR[i][j] hydro_rhs output stored per step, value recomputed identically by hydro_rhs_adj; K1[i][j][k] hydro_rhs output slot stored per step, value recomputed identically by hydro_rhs_adj; fr[i][j] recorded once per step (R4); GXr[i][j] stored per step (R5, std::deque); fk[i][j] recorded once per step (R4); y1s_v[k] plain-T value view (R7), forward sweep only; d1s_v[k] plain-T value view (R7), forward sweep only; GXd[i][j] stored per step, rkf45_step output value recomputed identically by rkf45_step_adj; Ed[i][j][k] non-differentiated per step (R7), rewritten identically by rkf45_step_adj; Y1[i][j][k] rkf45_step output slot stored per step, value recomputed identically by rkf45_step_adj; D1[i][j][k] rkf45_step output slot stored per step, value recomputed identically by rkf45_step_adj; Dd[i][j][k] stored per step (R5, std::deque); fy[i][j] recorded once per step (R4); yv[k] plain-T value view (R7), forward sweep only; rj[i][j] recorded once per step (R4); ac[i][j] recorded once per step (R4); Md[i][j] stored per step (R5, std::deque); Yd[i][j][k] stored per step (R5, std::deque); fe[i][j] recorded once per step (R4); Rd[i][j] stored per step, eos_density output value recomputed identically by eos_density_adj; cq[i] recorded once per iteration (R4); q control integer (R7); line1 recorded once (R4); CP[i] R7 constant per iteration; CT[i] R7 constant per iteration; CTT[i] R7 constant per iteration; C0[i] R7 constant per iteration; MB0[i] stored per iteration (R5, std::deque); HC[i] stored per iteration (R5, std::deque); G0[i] stored per iteration (R5, std::deque); GB[i][l] stored per iteration (R5, std::deque), rkf45_step outputs recomputed identically by rkf45_step_adj; gy_v[k] plain-T value view (R7), forward sweep only; kb_v[k] plain-T value view (R7), forward sweep only; RB[i] hydro_rhs output stored per iteration, value recomputed identically by hydro_rhs_adj; KB[i][k] hydro_rhs output slot stored per iteration, value recomputed identically by hydro_rhs_adj; fb[i] recorded once per iteration (R4); ye_v[k] plain-T value view (R7), forward sweep only; de_v[k] plain-T value view (R7), forward sweep only; EE[i][k] non-differentiated per iteration (R7), rewritten identically by rkf45_step_adj; YE[i][k] rkf45_step output slot stored per iteration, value recomputed identically by rkf45_step_adj; DE[i][k] rkf45_step output slot stored per iteration, value recomputed identically by rkf45_step_adj; G1[i] stored per iteration (R5, std::deque); br[i] recorded once per iteration (R4); SS[i][nb] stored per Newton iteration (R5); SH[i][nb] stored per Newton iteration (R5); ybc_v[k] plain-T value view (R7), forward sweep only; dbc_v[k] plain-T value view (R7), forward sweep only; EB[i][nb][k] non-differentiated per Newton iteration (R7), rewritten identically by rkf45_step_adj; YB[i][nb][k] rkf45_step output slot stored per Newton iteration, value recomputed identically by rkf45_step_adj; DB[i][nb][k] rkf45_step output slot stored per Newton iteration, value recomputed identically by rkf45_step_adj; GS[i][nb] stored per Newton iteration (R5); nbn[i] recorded (R5); size plain T (R7), forward sweep only; SL[i][nb] stored per Newton iteration (R5); ybn_v[k] plain-T value view (R7), forward sweep only; dbn_v[k] plain-T value view (R7), forward sweep only; mF[i] stored per iteration (R5, std::deque); yF[i][k] stored per iteration (R5, std::deque); dF[i][k] stored per iteration (R5, std::deque); rF[i] stored per iteration (R5, std::deque); n recorded (R5); failed recorded once (R4)
    // ARGS: m0 private; y0 private; h0 private; rho0 private; m_end private; Mtot private; out private
    // ---- forward sweep ----
    constexpr double ME = 5.9722E27;   // Earth mass, g
    constexpr int ok = 0;              // GSL_SUCCESS
    constexpr int failure = 1;         // GSL_FAILURE
    constexpr int badfunc = 2;         // GSL_EBADFUNC
    constexpr int nb_max = 8;          // cap on the Newton iterations of the boundary solve
    constexpr double g_rel = 1e-13;    // boundary solve: |g| below this fraction of its terms' size
    // loop-carried state at iteration boundaries (n + 1 elements)
    std::deque<aad::ad<T>> M(1), H(1), R(1), GX(1), GM(1), GR(1);
    std::deque<aad::ad<T>[3]> Y(1), GY(1), D(1);
    std::deque<int> ph(1), cn(1);
    std::deque<T> PM(1), PP(1), PT(1);
    // per iteration (n elements)
    std::deque<int> ru, st, np, nd, nbn;
    std::deque<T> hn, DM, CP, CT, CTT, C0;
    std::deque<bool> acc, rt, pf, df, fl, pc, bd, cq, br, fb;
    std::deque<aad::ad<T>> hE, mF, rF, MB0, HC, G0, G1, RB;
    std::deque<aad::ad<T>[3]> yF, dF, KB, YE, DE;
    std::deque<T[3]> EE;
    std::deque<aad::ad<T>[12]> GB;
    std::deque<aad::ad<T>[9]> SS, SH, GS;
    std::deque<aad::ad<T>[8]> SL;
    std::deque<aad::ad<T>[9][3]> YB, DB;
    std::deque<T[9][3]> EB;
    // halving loop: state [i][j] (nd[i] + 1 elements per iteration) and step locals [i][j] (nd[i] elements)
    std::deque<std::deque<aad::ad<T>>> Hd, Md, GXd, GMd, GRd, Rd;
    std::deque<std::deque<aad::ad<T>[3]>> Yd, Dd, GYd;
    std::deque<std::deque<int>> sd, npd, cd;
    std::deque<std::deque<T>> PMd, PPd, PTd;
    std::deque<std::deque<aad::ad<T>>> Mb, GXb, GXr, RR;
    std::deque<std::deque<aad::ad<T>[3]>> Yb, K1, Y1, D1;
    std::deque<std::deque<T[3]>> Ed;
    std::deque<std::deque<bool>> ha, rs, lo, fr, fk, fy, rj, ac, fe;
    int n = 0;
    const bool din = (dir > 0);
    const T hmax = T(ME) * ode_tol;
    M[0] = +m0;
    for (int k = 0; k < 3; ++k) { Y[0][k] = +y0[k]; }
    H[0] = +h0;
    R[0] = +rho0;
    GX[0] = +rho0;
    ph[0] = phase0;
    if (din) { GM[0] = +m0; } else { GM[0] = Mtot - m0; }
    for (int k = 0; k < 3; ++k) { GY[0][k] = +y0[k]; }
    GR[0] = +rho0;
    PM[0] = GM[0].v;
    PP[0] = y0[1].v;
    PT[0] = y0[2].v;
    cn[0] = 0;
    for (int k = 0; k < 3; ++k) { D[0][k] = T(0); }
    for (int i = 0; ; ++i) {
        if (!(M[i].v < m_end.v && (din ? (Y[i][1].v > P_stop) : (Y[i][1].v < P_stop)))) { n = i; break; }
        M.emplace_back();  H.emplace_back();  R.emplace_back();  GX.emplace_back();  GM.emplace_back();  GR.emplace_back();
        Y.emplace_back();  GY.emplace_back();  D.emplace_back();  ph.emplace_back();  cn.emplace_back();
        PM.emplace_back();  PP.emplace_back();  PT.emplace_back();
        ru.emplace_back();  st.emplace_back();  np.emplace_back();  nd.emplace_back();  nbn.emplace_back();
        hn.emplace_back();  DM.emplace_back();  CP.emplace_back();  CT.emplace_back();  CTT.emplace_back();  C0.emplace_back();
        acc.emplace_back();  rt.emplace_back();  pf.emplace_back();  df.emplace_back();  fl.emplace_back();
        pc.emplace_back();  bd.emplace_back();  cq.emplace_back();  br.emplace_back();  fb.emplace_back();
        hE.emplace_back();  mF.emplace_back();  rF.emplace_back();  MB0.emplace_back();  HC.emplace_back();
        G0.emplace_back();  G1.emplace_back();  RB.emplace_back();
        yF.emplace_back();  dF.emplace_back();  KB.emplace_back();  YE.emplace_back();  DE.emplace_back();  EE.emplace_back();
        GB.emplace_back();  SS.emplace_back();  SH.emplace_back();  GS.emplace_back();  SL.emplace_back();
        YB.emplace_back();  DB.emplace_back();  EB.emplace_back();
        Hd.emplace_back();  Md.emplace_back();  GXd.emplace_back();  GMd.emplace_back();  GRd.emplace_back();  Rd.emplace_back();
        Yd.emplace_back();  Dd.emplace_back();  GYd.emplace_back();  sd.emplace_back();  npd.emplace_back();  cd.emplace_back();
        PMd.emplace_back();  PPd.emplace_back();  PTd.emplace_back();
        Hd[i].emplace_back();  Md[i].emplace_back();  GXd[i].emplace_back();  GMd[i].emplace_back();  GRd[i].emplace_back();
        Rd[i].emplace_back();  Yd[i].emplace_back();  Dd[i].emplace_back();  GYd[i].emplace_back();  sd[i].emplace_back();
        npd[i].emplace_back();  cd[i].emplace_back();  PMd[i].emplace_back();  PPd[i].emplace_back();  PTd[i].emplace_back();
        Mb.emplace_back();  GXb.emplace_back();  GXr.emplace_back();  RR.emplace_back();
        Yb.emplace_back();  K1.emplace_back();  Y1.emplace_back();  D1.emplace_back();  Ed.emplace_back();
        ha.emplace_back();  rs.emplace_back();  lo.emplace_back();  fr.emplace_back();  fk.emplace_back();
        fy.emplace_back();  rj.emplace_back();  ac.emplace_back();  fe.emplace_back();
        // one adaptive step
        ru[i] = (cn[i] > 0) ? 1 : 0;
        T yE_v[3];
        T dE_v[3];
        T y1_v[3];
        T d1_v[3];
        T tn_v;
        for (int k = 0; k < 3; ++k) {
            yE_v[k] = Y[i][k].v;
            dE_v[k] = D[i][k].v;
        }
        GXd[i][0] = evolve_step(M[i].v, yE_v, H[i].v, m_end.v, dE_v, ru[i], GX[i].v, Mtot.v, ode_tol, dir, ph[i], y1_v,
                                d1_v, tn_v, hn[i], st[i]);
        for (int k = 0; k < 3; ++k) {
            Yd[i][0][k] = y1_v[k];
            Dd[i][0][k] = d1_v[k];
        }
        Md[i][0] = tn_v;
        acc[i] = (st[i] == ok);
        rt[i] = (!acc[i] && st[i] == badfunc && H[i].v / T(ME) > T(1E-13));
        if (acc[i]) {
            hE[i] = T(hn[i]);
        } else if (rt[i]) {
            hE[i] = T(H[i].v / T(2));
            M[i + 1] = +M[i];
            for (int k = 0; k < 3; ++k) { Y[i + 1][k] = +Y[i][k]; }
            for (int k = 0; k < 3; ++k) { D[i + 1][k] = +D[i][k]; }
            H[i + 1] = +hE[i];
            R[i + 1] = +R[i];
            GX[i + 1] = +GXd[i][0];
            GM[i + 1] = +GM[i];
            for (int k = 0; k < 3; ++k) { GY[i + 1][k] = +GY[i][k]; }
            GR[i + 1] = +GR[i];
            ph[i + 1] = ph[i];
            cn[i + 1] = 0;
            PM[i + 1] = PM[i];
            PP[i + 1] = PP[i];
            PT[i + 1] = PT[i];
            fl[i] = false;
            continue;
        } else {
            fl[i] = true;
            n = i + 1;
            break;
        }
        np[i] = magrathea_find_phase(layer, Yd[i][0][1].v, Yd[i][0][2].v);
        pf[i] = (np[i] < 0);
        if (pf[i]) {
            fl[i] = true;
            n = i + 1;
            break;
        }
        Rd[i][0] = eos_density(Yd[i][0][1].v, Yd[i][0][2].v, R[i].v, np[i]);
        GMd[i][0] = +GM[i];
        for (int k = 0; k < 3; ++k) { GYd[i][0][k] = +GY[i][k]; }
        GRd[i][0] = +GR[i];
        PMd[i][0] = PM[i];
        PPd[i][0] = PP[i];
        PTd[i][0] = PT[i];
        sd[i][0] = ok;
        npd[i][0] = np[i];
        cd[i][0] = 1;
        // phase boundary crossed: back up and halve the step until it is at most hmax
        pc[i] = (np[i] != ph[i]);
        DM[i] = din ? (Md[i][0].v - GMd[i][0].v) : (GMd[i][0].v - Mtot.v + Md[i][0].v);
        bd[i] = (pc[i] && DM[i] > hmax);
        if (bd[i]) { Hd[i][0] = T(DM[i]); } else { Hd[i][0] = +hE[i]; }
        nd[i] = 0;
        if (bd[i]) {
            for (int j = 0; ; ++j) {
                Hd[i].emplace_back();  Md[i].emplace_back();  GXd[i].emplace_back();  GMd[i].emplace_back();
                GRd[i].emplace_back();  Rd[i].emplace_back();  Yd[i].emplace_back();  Dd[i].emplace_back();
                GYd[i].emplace_back();  sd[i].emplace_back();  npd[i].emplace_back();  cd[i].emplace_back();
                PMd[i].emplace_back();  PPd[i].emplace_back();  PTd[i].emplace_back();
                Mb[i].emplace_back();  GXb[i].emplace_back();  GXr[i].emplace_back();  RR[i].emplace_back();
                Yb[i].emplace_back();  K1[i].emplace_back();  Y1[i].emplace_back();  D1[i].emplace_back();  Ed[i].emplace_back();
                ha[i].emplace_back();  rs[i].emplace_back();  lo[i].emplace_back();  fr[i].emplace_back();  fk[i].emplace_back();
                fy[i].emplace_back();  rj[i].emplace_back();  ac[i].emplace_back();  fe[i].emplace_back();
                ha[i][j] = (Hd[i][j].v > hmax || sd[i][j] == failure);
                if (ha[i][j]) { Hd[i][j + 1] = Hd[i][j] / T(2); } else { Hd[i][j + 1] = +Hd[i][j]; }
                rs[i][j] = (npd[i][j] != ph[i] || sd[i][j] == failure);
                if (rs[i][j]) {
                    GXb[i][j] = +GRd[i][j];
                    for (int k = 0; k < 3; ++k) { Yb[i][j][k] = +GYd[i][j][k]; }
                    if (din) { Mb[i][j] = +GMd[i][j]; } else { Mb[i][j] = Mtot - GMd[i][j]; }
                    GMd[i][j + 1] = +GMd[i][j];
                    for (int k = 0; k < 3; ++k) { GYd[i][j + 1][k] = +GYd[i][j][k]; }
                    GRd[i][j + 1] = +GRd[i][j];
                    PMd[i][j + 1] = PMd[i][j];
                    PPd[i][j + 1] = PPd[i][j];
                    PTd[i][j + 1] = PTd[i][j];
                } else {
                    PMd[i][j + 1] = GMd[i][j].v;
                    PPd[i][j + 1] = GYd[i][j][1].v;
                    PTd[i][j + 1] = GYd[i][j][2].v;
                    if (din) { GMd[i][j + 1] = +Md[i][j]; } else { GMd[i][j + 1] = Mtot - Md[i][j]; }
                    for (int k = 0; k < 3; ++k) { GYd[i][j + 1][k] = +Yd[i][j][k]; }
                    GRd[i][j + 1] = +Rd[i][j];
                    Mb[i][j] = +Md[i][j];
                    for (int k = 0; k < 3; ++k) { Yb[i][j][k] = +Yd[i][j][k]; }
                    GXb[i][j] = +GXd[i][j];
                }
                lo[i][j] = (Hd[i][j + 1].v < hmax / T(10));
                if (lo[i][j]) { nd[i] = j + 1; break; }
                // evolve_apply_fixed_step(m, h) with the old phase
                T yb_v[3];
                T k1_v[3];
                for (int k = 0; k < 3; ++k) { yb_v[k] = Yb[i][j][k].v; }
                RR[i][j] = hydro_rhs(Mb[i][j].v, yb_v, Mtot.v, GXb[i][j].v, dir, ph[i], k1_v);
                for (int k = 0; k < 3; ++k) { K1[i][j][k] = k1_v[k]; }
                fr[i][j] = magrathea_finite(RR[i][j].v);
                if (fr[i][j]) { GXr[i][j] = +RR[i][j]; } else { GXr[i][j] = +GXb[i][j]; }
                fk[i][j] = (magrathea_finite(RR[i][j].v) && magrathea_finite(K1[i][j][0].v) && magrathea_finite(K1[i][j][1].v)
                            && (dir > 0 || magrathea_finite(K1[i][j][2].v)));
                if (fk[i][j]) {
                    T y1s_v[3];
                    T d1s_v[3];
                    GXd[i][j + 1] = rkf45_step(Mb[i][j].v, Hd[i][j + 1].v, yb_v, k1_v, Mtot.v, GXr[i][j].v, dir, ph[i], y1s_v,
                                               Ed[i][j], d1s_v);
                    for (int k = 0; k < 3; ++k) {
                        Y1[i][j][k] = y1s_v[k];
                        D1[i][j][k] = d1s_v[k];
                    }
                    for (int k = 0; k < 3; ++k) { Dd[i][j + 1][k] = +D1[i][j][k]; }
                    fy[i][j] = (magrathea_finite(Y1[i][j][0].v) && magrathea_finite(Y1[i][j][1].v)
                                && magrathea_finite(Y1[i][j][2].v) && magrathea_finite(D1[i][j][0].v)
                                && magrathea_finite(D1[i][j][1].v) && (dir > 0 || magrathea_finite(D1[i][j][2].v)));
                    const T yv[3] = {Y1[i][j][0].v, Y1[i][j][1].v, Y1[i][j][2].v};
                    rj[i][j] = (fy[i][j] && rkf45_hnew(Hd[i][j + 1].v, yv, Ed[i][j], ode_tol) < Hd[i][j + 1].v);
                    ac[i][j] = (fy[i][j] && !rj[i][j]);
                    sd[i][j + 1] = !fy[i][j] ? badfunc : (rj[i][j] ? failure : ok);
                } else {
                    GXd[i][j + 1] = +GXr[i][j];
                    for (int k = 0; k < 3; ++k) { Dd[i][j + 1][k] = +Dd[i][j][k]; }
                    ac[i][j] = false;
                    sd[i][j + 1] = badfunc;
                }
                if (ac[i][j]) {
                    Md[i][j + 1] = Mb[i][j] + Hd[i][j + 1];
                    for (int k = 0; k < 3; ++k) { Yd[i][j + 1][k] = +Y1[i][j][k]; }
                } else {
                    Md[i][j + 1] = +Mb[i][j];
                    for (int k = 0; k < 3; ++k) { Yd[i][j + 1][k] = +Yb[i][j][k]; }
                }
                cd[i][j + 1] = (rs[i][j] ? 0 : cd[i][j]) + (ac[i][j] ? 1 : 0);
                if (ac[i][j]) {
                    npd[i][j + 1] = magrathea_find_phase(layer, Yd[i][j + 1][1].v, Yd[i][j + 1][2].v);
                    fe[i][j] = (npd[i][j + 1] < 0);
                    if (fe[i][j]) { nd[i] = j + 1; break; }
                    Rd[i][j + 1] = eos_density(Yd[i][j + 1][1].v, Yd[i][j + 1][2].v, Rd[i][j].v, npd[i][j + 1]);
                } else {
                    npd[i][j + 1] = npd[i][j];
                    fe[i][j] = false;
                    Rd[i][j + 1] = +Rd[i][j];
                }
                if (!(Hd[i][j + 1].v > hmax)) { nd[i] = j + 1; break; }
            }
            df[i] = (lo[i][nd[i] - 1] || fe[i][nd[i] - 1]);
        } else {
            df[i] = false;
        }
        if (df[i]) {
            fl[i] = true;
            n = i + 1;
            break;
        }
        // the crossing step from the last grid point: cut it at the phase boundary
        cq[i] = (pc[i] && sd[i][nd[i]] == ok && npd[i][nd[i]] != ph[i]);
        if (cq[i]) {
            const int q = (ph[i] > npd[i][nd[i]]) ? ph[i] : npd[i][nd[i]];
            if (layer == 0) {
                const bool line1 = (T(12.8) * (GYd[i][nd[i]][1].v / T(1E10)) + T(2424)
                                    >= T(13.7) * (GYd[i][nd[i]][1].v / T(1E10)) + T(2328));
                CP[i] = line1 ? T(-12.8) : T(-13.7);
                CT[i] = T(1);
                CTT[i] = T(0);
                C0[i] = line1 ? T(-2424) : T(-2328);
            } else if (q == 6) {
                CP[i] = T(1);
                CT[i] = T(-7E-3);
                CTT[i] = T(0);
                C0[i] = T(-112.5);
            } else if (q == 5) {
                CP[i] = T(1);
                CT[i] = T(2.12E-4);
                CTT[i] = T(3.49E-7);
                C0[i] = T(-24.3);
            } else if (q == 4) {
                CP[i] = T(1);
                CT[i] = T(-6.05E-3);
                CTT[i] = T(0);
                C0[i] = T(-8.69);
            } else {
                CP[i] = T(1);
                CT[i] = T(-2.76E-3);
                CTT[i] = T(0);
                C0[i] = T(-9.45);
            }
            if (din) { MB0[i] = +GMd[i][nd[i]]; } else { MB0[i] = Mtot - GMd[i][nd[i]]; }
            HC[i] = Md[i][nd[i]] - MB0[i];
            G0[i] = CP[i] * (GYd[i][nd[i]][1] / T(1E10)) + CT[i] * GYd[i][nd[i]][2]
                    + CTT[i] * GYd[i][nd[i]][2] * GYd[i][nd[i]][2] + C0[i];
            GB[i][0] = +GRd[i][nd[i]];
            T gy_v[3];
            T kb_v[3];
            for (int k = 0; k < 3; ++k) { gy_v[k] = GYd[i][nd[i]][k].v; }
            RB[i] = hydro_rhs(MB0[i].v, gy_v, Mtot.v, GB[i][0].v, dir, ph[i], kb_v);
            for (int k = 0; k < 3; ++k) { KB[i][k] = kb_v[k]; }
            fb[i] = magrathea_finite(RB[i].v);
            if (fb[i]) { GB[i][1] = +RB[i]; } else { GB[i][1] = +GB[i][0]; }
            T ye_v[3];
            T de_v[3];
            GB[i][2] = rkf45_step(MB0[i].v, HC[i].v, gy_v, kb_v, Mtot.v, GB[i][1].v, dir, ph[i], ye_v, EE[i], de_v);
            for (int k = 0; k < 3; ++k) {
                YE[i][k] = ye_v[k];
                DE[i][k] = de_v[k];
            }
            G1[i] = CP[i] * (YE[i][1] / T(1E10)) + CT[i] * YE[i][2] + CTT[i] * YE[i][2] * YE[i][2] + C0[i];
            br[i] = (magrathea_finite(G1[i].v)
                     && ((G0[i].v < T(0) && G1[i].v > T(0)) || (G0[i].v > T(0) && G1[i].v < T(0))));
            if (br[i]) {
                SS[i][0] = G0[i] / (G0[i] - G1[i]);
                SH[i][0] = SS[i][0] * HC[i];
                T ybc_v[3];
                T dbc_v[3];
                GB[i][3] = rkf45_step(MB0[i].v, SH[i][0].v, gy_v, kb_v, Mtot.v, GB[i][2].v, dir, ph[i], ybc_v, EB[i][0], dbc_v);
                for (int k = 0; k < 3; ++k) {
                    YB[i][0][k] = ybc_v[k];
                    DB[i][0][k] = dbc_v[k];
                }
                GS[i][0] = CP[i] * (YB[i][0][1] / T(1E10)) + CT[i] * YB[i][0][2] + CTT[i] * YB[i][0][2] * YB[i][0][2] + C0[i];
                nbn[i] = nb_max;
                for (int nb = 0; nb < nb_max; ++nb) {
                    const T size = aad::abs(CP[i] * (YB[i][nb][1].v / T(1E10))) + aad::abs(CT[i] * YB[i][nb][2].v)
                                 + aad::abs(CTT[i] * YB[i][nb][2].v * YB[i][nb][2].v) + aad::abs(C0[i]);
                    if (!(aad::abs(GS[i][nb].v) > T(g_rel) * size)) { nbn[i] = nb; break; }
                    SL[i][nb] = HC[i] * (CP[i] * (DB[i][nb][1] / T(1E10)) + (CT[i] + T(2) * CTT[i] * YB[i][nb][2]) * DB[i][nb][2]);
                    SS[i][nb + 1] = aad::min(aad::max(SS[i][nb] - GS[i][nb] / SL[i][nb], T(0)), T(1));
                    SH[i][nb + 1] = SS[i][nb + 1] * HC[i];
                    T ybn_v[3];
                    T dbn_v[3];
                    GB[i][nb + 4] = rkf45_step(MB0[i].v, SH[i][nb + 1].v, gy_v, kb_v, Mtot.v, GB[i][nb + 3].v, dir, ph[i], ybn_v,
                                               EB[i][nb + 1], dbn_v);
                    for (int k = 0; k < 3; ++k) {
                        YB[i][nb + 1][k] = ybn_v[k];
                        DB[i][nb + 1][k] = dbn_v[k];
                    }
                    GS[i][nb + 1] = CP[i] * (YB[i][nb + 1][1] / T(1E10)) + CT[i] * YB[i][nb + 1][2]
                                    + CTT[i] * YB[i][nb + 1][2] * YB[i][nb + 1][2] + C0[i];
                }
                mF[i] = MB0[i] + SS[i][nbn[i]] * HC[i];
                for (int k = 0; k < 3; ++k) {
                    yF[i][k] = +YB[i][nbn[i]][k];
                    dF[i][k] = +DB[i][nbn[i]][k];
                }
                rF[i] = eos_density(yF[i][1].v, yF[i][2].v, Rd[i][nd[i]].v, npd[i][nd[i]]);
            } else {
                mF[i] = +Md[i][nd[i]];
                for (int k = 0; k < 3; ++k) { yF[i][k] = +Yd[i][nd[i]][k]; }
                for (int k = 0; k < 3; ++k) { dF[i][k] = +Dd[i][nd[i]][k]; }
                rF[i] = +Rd[i][nd[i]];
            }
        } else {
            mF[i] = +Md[i][nd[i]];
            for (int k = 0; k < 3; ++k) { yF[i][k] = +Yd[i][nd[i]][k]; }
            for (int k = 0; k < 3; ++k) { dF[i][k] = +Dd[i][nd[i]][k]; }
            rF[i] = +Rd[i][nd[i]];
        }
        ph[i + 1] = pc[i] ? npd[i][nd[i]] : ph[i];
        cn[i + 1] = (cq[i] && br[i]) ? 1 : cd[i][nd[i]];
        // new grid point
        PM[i + 1] = GMd[i][nd[i]].v;
        PP[i + 1] = GYd[i][nd[i]][1].v;
        PT[i + 1] = GYd[i][nd[i]][2].v;
        if (din) { GM[i + 1] = +mF[i]; } else { GM[i + 1] = Mtot - mF[i]; }
        for (int k = 0; k < 3; ++k) { GY[i + 1][k] = +yF[i][k]; }
        GR[i + 1] = +rF[i];
        GX[i + 1] = +rF[i];
        M[i + 1] = +mF[i];
        for (int k = 0; k < 3; ++k) { Y[i + 1][k] = +yF[i][k]; }
        for (int k = 0; k < 3; ++k) { D[i + 1][k] = +dF[i][k]; }
        R[i + 1] = +rF[i];
        H[i + 1] = +Hd[i][nd[i]];
        fl[i] = false;
    }
    const bool failed = (n > 0 && fl[n - 1]);
    if (failed) {
        for (int k = 0; k < 4; ++k) {
            out[k] = T(NAN);
            ctl[k] = T(NAN);
        }
    } else {
        out[0] = +M[n];
        out[1] = +Y[n][0];
        out[2] = +Y[n][1];
        out[3] = +Y[n][2];
        ctl[0] = H[n].v;
        ctl[1] = PM[n];
        ctl[2] = PP[n];
        ctl[3] = PT[n];
    }
    // ---- reverse sweep ----
    if (failed) {
        for (int k = 3; k >= 0; --k) { adj(out[k]) = T(NAN); }
    } else {
        adj(out[3]) = +Y[n][2];
        adj(out[2]) = +Y[n][1];
        adj(out[1]) = +Y[n][0];
        adj(out[0]) = +M[n];
    }
    for (int i = n - 1; i >= 0; --i) {
        if (acc[i]) {
            if (!pf[i]) {
                if (!df[i]) {
                    adj(H[i + 1]) = +Hd[i][nd[i]];
                    adj(R[i + 1]) = +rF[i];
                    for (int k = 2; k >= 0; --k) { adj(D[i + 1][k]) = +dF[i][k]; }
                    for (int k = 2; k >= 0; --k) { adj(Y[i + 1][k]) = +yF[i][k]; }
                    adj(M[i + 1]) = +mF[i];
                    adj(GX[i + 1]) = +rF[i];
                    adj(GR[i + 1]) = +rF[i];
                    for (int k = 2; k >= 0; --k) { adj(GY[i + 1][k]) = +yF[i][k]; }
                    if (din) { adj(GM[i + 1]) = +mF[i]; } else { adj(GM[i + 1]) = Mtot - mF[i]; }
                    if (cq[i]) {
                        if (br[i]) {
                            eos_density_adj(yF[i][1], yF[i][2], Rd[i][nd[i]], npd[i][nd[i]], rF[i]);
                            for (int k = 2; k >= 0; --k) {
                                adj(dF[i][k]) = +DB[i][nbn[i]][k];
                                adj(yF[i][k]) = +YB[i][nbn[i]][k];
                            }
                            adj(mF[i]) = MB0[i] + SS[i][nbn[i]] * HC[i];
                            for (int nb = nbn[i] - 1; nb >= 0; --nb) {
                                adj(GS[i][nb + 1]) = CP[i] * (YB[i][nb + 1][1] / T(1E10)) + CT[i] * YB[i][nb + 1][2]
                                                     + CTT[i] * YB[i][nb + 1][2] * YB[i][nb + 1][2] + C0[i];
                                rkf45_step_adj(MB0[i], SH[i][nb + 1], GYd[i][nd[i]], KB[i], Mtot, GB[i][nb + 3], dir, ph[i],
                                               YB[i][nb + 1], EB[i][nb + 1], DB[i][nb + 1], GB[i][nb + 4]);
                                adj(SH[i][nb + 1]) = SS[i][nb + 1] * HC[i];
                                adj(SS[i][nb + 1]) = aad::min(aad::max(SS[i][nb] - GS[i][nb] / SL[i][nb], T(0)), T(1));
                                adj(SL[i][nb]) = HC[i] * (CP[i] * (DB[i][nb][1] / T(1E10)) + (CT[i] + T(2) * CTT[i] * YB[i][nb][2]) * DB[i][nb][2]);
                            }
                            adj(GS[i][0]) = CP[i] * (YB[i][0][1] / T(1E10)) + CT[i] * YB[i][0][2] + CTT[i] * YB[i][0][2] * YB[i][0][2] + C0[i];
                            rkf45_step_adj(MB0[i], SH[i][0], GYd[i][nd[i]], KB[i], Mtot, GB[i][2], dir, ph[i], YB[i][0], EB[i][0],
                                           DB[i][0], GB[i][3]);
                            adj(SH[i][0]) = SS[i][0] * HC[i];
                            adj(SS[i][0]) = G0[i] / (G0[i] - G1[i]);
                        } else {
                            adj(rF[i]) = +Rd[i][nd[i]];
                            for (int k = 2; k >= 0; --k) { adj(dF[i][k]) = +Dd[i][nd[i]][k]; }
                            for (int k = 2; k >= 0; --k) { adj(yF[i][k]) = +Yd[i][nd[i]][k]; }
                            adj(mF[i]) = +Md[i][nd[i]];
                        }
                        adj(G1[i]) = CP[i] * (YE[i][1] / T(1E10)) + CT[i] * YE[i][2] + CTT[i] * YE[i][2] * YE[i][2] + C0[i];
                        rkf45_step_adj(MB0[i], HC[i], GYd[i][nd[i]], KB[i], Mtot, GB[i][1], dir, ph[i], YE[i], EE[i], DE[i],
                                       GB[i][2]);
                        if (fb[i]) { adj(GB[i][1]) = +RB[i]; } else { adj(GB[i][1]) = +GB[i][0]; }
                        hydro_rhs_adj(MB0[i], GYd[i][nd[i]], Mtot, GB[i][0], dir, ph[i], KB[i], RB[i]);
                        adj(GB[i][0]) = +GRd[i][nd[i]];
                        adj(G0[i]) = CP[i] * (GYd[i][nd[i]][1] / T(1E10)) + CT[i] * GYd[i][nd[i]][2]
                                     + CTT[i] * GYd[i][nd[i]][2] * GYd[i][nd[i]][2] + C0[i];
                        adj(HC[i]) = Md[i][nd[i]] - MB0[i];
                        if (din) { adj(MB0[i]) = +GMd[i][nd[i]]; } else { adj(MB0[i]) = Mtot - GMd[i][nd[i]]; }
                    } else {
                        adj(rF[i]) = +Rd[i][nd[i]];
                        for (int k = 2; k >= 0; --k) { adj(dF[i][k]) = +Dd[i][nd[i]][k]; }
                        for (int k = 2; k >= 0; --k) { adj(yF[i][k]) = +Yd[i][nd[i]][k]; }
                        adj(mF[i]) = +Md[i][nd[i]];
                    }
                }
                if (bd[i]) {
                    for (int j = nd[i] - 1; j >= 0; --j) {
                        if (!lo[i][j]) {
                            if (ac[i][j]) {
                                if (!fe[i][j]) {
                                    eos_density_adj(Yd[i][j + 1][1], Yd[i][j + 1][2], Rd[i][j], npd[i][j + 1], Rd[i][j + 1]);
                                }
                            } else {
                                adj(Rd[i][j + 1]) = +Rd[i][j];
                            }
                            if (ac[i][j]) {
                                for (int k = 2; k >= 0; --k) { adj(Yd[i][j + 1][k]) = +Y1[i][j][k]; }
                                adj(Md[i][j + 1]) = Mb[i][j] + Hd[i][j + 1];
                            } else {
                                for (int k = 2; k >= 0; --k) { adj(Yd[i][j + 1][k]) = +Yb[i][j][k]; }
                                adj(Md[i][j + 1]) = +Mb[i][j];
                            }
                            if (fk[i][j]) {
                                for (int k = 2; k >= 0; --k) { adj(Dd[i][j + 1][k]) = +D1[i][j][k]; }
                                rkf45_step_adj(Mb[i][j], Hd[i][j + 1], Yb[i][j], K1[i][j], Mtot, GXr[i][j], dir, ph[i], Y1[i][j],
                                               Ed[i][j], D1[i][j], GXd[i][j + 1]);
                            } else {
                                for (int k = 2; k >= 0; --k) { adj(Dd[i][j + 1][k]) = +Dd[i][j][k]; }
                                adj(GXd[i][j + 1]) = +GXr[i][j];
                            }
                            if (fr[i][j]) { adj(GXr[i][j]) = +RR[i][j]; } else { adj(GXr[i][j]) = +GXb[i][j]; }
                            hydro_rhs_adj(Mb[i][j], Yb[i][j], Mtot, GXb[i][j], dir, ph[i], K1[i][j], RR[i][j]);
                        }
                        if (rs[i][j]) {
                            adj(GRd[i][j + 1]) = +GRd[i][j];
                            for (int k = 2; k >= 0; --k) { adj(GYd[i][j + 1][k]) = +GYd[i][j][k]; }
                            adj(GMd[i][j + 1]) = +GMd[i][j];
                            if (din) { adj(Mb[i][j]) = +GMd[i][j]; } else { adj(Mb[i][j]) = Mtot - GMd[i][j]; }
                            for (int k = 2; k >= 0; --k) { adj(Yb[i][j][k]) = +GYd[i][j][k]; }
                            adj(GXb[i][j]) = +GRd[i][j];
                        } else {
                            adj(GXb[i][j]) = +GXd[i][j];
                            for (int k = 2; k >= 0; --k) { adj(Yb[i][j][k]) = +Yd[i][j][k]; }
                            adj(Mb[i][j]) = +Md[i][j];
                            adj(GRd[i][j + 1]) = +Rd[i][j];
                            for (int k = 2; k >= 0; --k) { adj(GYd[i][j + 1][k]) = +Yd[i][j][k]; }
                            if (din) { adj(GMd[i][j + 1]) = +Md[i][j]; } else { adj(GMd[i][j + 1]) = Mtot - Md[i][j]; }
                        }
                        if (ha[i][j]) { adj(Hd[i][j + 1]) = Hd[i][j] / T(2); } else { adj(Hd[i][j + 1]) = +Hd[i][j]; }
                    }
                }
                if (bd[i]) { adj(Hd[i][0]) = T(DM[i]); } else { adj(Hd[i][0]) = +hE[i]; }
                adj(GRd[i][0]) = +GR[i];
                for (int k = 2; k >= 0; --k) { adj(GYd[i][0][k]) = +GY[i][k]; }
                adj(GMd[i][0]) = +GM[i];
                eos_density_adj(Yd[i][0][1], Yd[i][0][2], R[i], np[i], Rd[i][0]);
            }
            adj(hE[i]) = T(hn[i]);
        } else if (rt[i]) {
            adj(GR[i + 1]) = +GR[i];
            for (int k = 2; k >= 0; --k) { adj(GY[i + 1][k]) = +GY[i][k]; }
            adj(GM[i + 1]) = +GM[i];
            adj(GX[i + 1]) = +GXd[i][0];
            adj(R[i + 1]) = +R[i];
            adj(H[i + 1]) = +hE[i];
            for (int k = 2; k >= 0; --k) { adj(D[i + 1][k]) = +D[i][k]; }
            for (int k = 2; k >= 0; --k) { adj(Y[i + 1][k]) = +Y[i][k]; }
            adj(M[i + 1]) = +M[i];
            adj(hE[i]) = T(H[i].v / T(2));
        }
        evolve_step_adj(M[i], Y[i], H[i], m_end, D[i], ru[i], GX[i], Mtot, ode_tol, dir, ph[i], Yd[i][0], Dd[i][0], Md[i][0],
                        hn[i], st[i], GXd[i][0]);
    }
    for (int k = 2; k >= 0; --k) { adj(D[0][k]) = T(0); }
    adj(GR[0]) = +rho0;
    for (int k = 2; k >= 0; --k) { adj(GY[0][k]) = +y0[k]; }
    if (din) { adj(GM[0]) = +m0; } else { adj(GM[0]) = Mtot - m0; }
    adj(GX[0]) = +rho0;
    adj(R[0]) = +rho0;
    adj(H[0]) = +h0;
    for (int k = 2; k >= 0; --k) { adj(Y[0][k]) = +y0[k]; }
    adj(M[0]) = +m0;
}
