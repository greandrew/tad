// src/adjoint/integrate_layer_adj.hpp — adjoint of src/forward/tierC/integrate_layer.hpp::integrate_layer (derived via
// derive-adjoint). Host only (AAD_HOST, registry profile = "host"): the layer loop and the phase-change halving loop have no
// cap (R5 host-only form, std::deque storage, executed counts recorded); the boundary Newton loop is bounded (cap nb_max,
// count NN[i] recorded). m0, y0[0..2], h0, rho0, m_end and Mtot are differentiated inputs (y0 a pure-input array, never
// assigned); P_stop, ode_tol, dir, layer, phase0 keep their forward type and position (R7). out[0..3] are pure output slots
// (§4), each written once; ctl[0..3] are non-differentiated outputs (§4, R7): plain T, set from .v, no reverse statement.
// SSA key (the forward's integration state m, y, h, gx, rhot, dydt, gM, gy, grho, pM/pP/pT, phase, count):
//  main loop, iteration i (state at its start: M, Y, H, GX, RHOT, DY, GM, GY, GRHO [ad], PM, PP, PT [T], PH, CNT [int],
//    deques indexed 0..n): RU reuse flag; EG/EY/ED/ET = evolve_step (EHN, EST its plain outputs); okA accepted, bc badfunc
//    retry with half the step (copies into i+1), fB no phase; RB = eos_density; chg, bdo (dm > hmax, dm a plain value);
//    C-state after the halving loop (MC, YC, RHOTC, DYC, GMC, GYC, GRHOC [ad], NPC, STC, CNTC [int], HC [T]); crossing
//    (okD): cP, cT, cTT, c0 [double], Xmb, Xhc, Xg0, Xgb0, Xrb/Xkb, Xgb1, Xgb2/Xye/Xde (Xee plain), Xg1, br; Newton
//    (br): Ns, Nsh, Ngb/Nyb/Ndb (Neb plain), Ngs per iterate, Nsl per step, NN recorded; then M, Y, DY, RHOT, CNT [i+1]
//    (phi: the boundary point if br, else the C-state copies) and the grid point GM, GY, GRHO, GX, H, PM, PP, PT, PH [i+1].
//  halving loop (bdo[i]), global slots p = QB[i] .. QB[i] + NJ[i]: slot state Dm, Dy, Dgx, Drh, Ddy, DgM, Dgy, Dgr [ad],
//    Dh [T], Dnp, Dst, Dcnt [int]; per iteration p (input slot p, output slot p + 1): Drs restore (Rgx, Ry, Rm from the
//    grid point) or advance (grid point from the state); Dfa step below hmax/10 (failure exit); fixed step: Fr/Fk1 =
//    hydro_rhs, Ffin, Fgx1, Fb1 (badfunc at the start derivative) | Fhf = T(h), Dgx[p+1]/Fy1/Ddy[p+1] = rkf45_step (Fe
//    plain), Fb2, Frej, Facc; Facc: Dnp[p+1], Dfb no phase (failure exit), Drh[p+1] = eos_density.
// The forward's dead plain stores (pM/pP/pT inside the halving loop, overwritten by the grid update that always follows)
// are omitted; t0 = m in the fixed step is the SSA local Rm[p] itself. Composite calls (§4): evolve_step, hydro_rhs,
// rkf45_step, eos_density on values in the forward sweep with plain-T value views for their array arguments (precedent
// evolve_step_adj), their _adj on the ad<T> objects at the mirrored positions; rkf45_hnew and magrathea_find_phase on
// values only. The step control is not differentiated: every step length after h0 is a constant T(...).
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
    // TBR: hmax plain T (R7); bd recorded once (R4); M[i], Y[i][k], H[i], GX[i], RHOT[i], DY[i][k], GM[i], GY[i][k], GRHO[i] stored per iteration (R5); PM[i], PP[i], PT[i] plain-T per-iteration storage (R7); PH[i], CNT[i], RU[i], NPB[i], EST[i] control integers per iteration (R7); EG[i], EY[i][k], ED[i][k], ET[i] stored per iteration (R5); EHN[i] plain-T per-iteration storage (R7); okA[i], bc[i], fB[i], chg[i], bdo[i], fC[i], okD[i], br[i] recorded per iteration (R4); RB[i] stored per iteration (R5); MC[i], YC[i][k], RHOTC[i], DYC[i][k], GMC[i], GYC[i][k], GRHOC[i] stored per iteration (R5); NPC[i], STC[i], CNTC[i], HC[i] plain per-iteration storage (R7); QB[i], NJ[i] recorded (R5); Dm[p], Dy[p][k], Dgx[p], Drh[p], Ddy[p][k], DgM[p], Dgy[p][k], Dgr[p] stored per slot (R5); Dh[p], Dnp[p], Dst[p], Dcnt[p] plain per-slot storage (R7); Rm[p], Ry[p][k], Rgx[p], Fr[p], Fk1[p][k], Fgx1[p], Fhf[p], Fy1[p][k] stored per iteration (R5); Fe[p][k] plain-T per-iteration storage (R7); Drs[p], Dfa[p], Ffin[p], Fb1[p], Fb2[p], Frej[p], Facc[p], Dfb[p] recorded per iteration (R4); cP[i], cT[i], cTT[i], c0[i] plain per-iteration storage (R7); Xmb[i], Xhc[i], Xg0[i], Xgb0[i], Xrb[i], Xkb[i][k], Xgb1[i], Xgb2[i], Xye[i][k], Xde[i][k], Xg1[i] stored per iteration (R5); Xee[i][k] plain-T per-iteration storage (R7); Xfin[i] recorded per iteration (R4); Ns[i][nb], Nsh[i][nb], Ngb[i][nb], Nyb[i][nb][k], Ndb[i][nb][k], Ngs[i][nb], Nsl[i][nb] stored per Newton iterate (R5); Neb[i][nb][k] plain-T per-iterate storage (R7); NN[i] recorded (R5); n recorded (R5); failed recorded once (R4)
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
    std::deque<aad::ad<T>> M(1);
    std::deque<aad::ad<T>[3]> Y(1);
    std::deque<aad::ad<T>> H(1);
    std::deque<aad::ad<T>> GX(1);
    std::deque<aad::ad<T>> RHOT(1);
    std::deque<aad::ad<T>[3]> DY(1);
    std::deque<aad::ad<T>> GM(1);
    std::deque<aad::ad<T>[3]> GY(1);
    std::deque<aad::ad<T>> GRHO(1);
    std::deque<T> PM(1);
    std::deque<T> PP(1);
    std::deque<T> PT(1);
    std::deque<int> PH(1);
    std::deque<int> CNT(1);
    std::deque<int> RU;
    std::deque<aad::ad<T>> EG;
    std::deque<aad::ad<T>[3]> EY;
    std::deque<aad::ad<T>[3]> ED;
    std::deque<aad::ad<T>> ET;
    std::deque<T> EHN;
    std::deque<int> EST;
    std::deque<bool> okA;
    std::deque<bool> bc;
    std::deque<int> NPB;
    std::deque<bool> fB;
    std::deque<aad::ad<T>> RB;
    std::deque<bool> chg;
    std::deque<bool> bdo;
    std::deque<int> QB;
    std::deque<int> NJ;
    std::deque<bool> fC;
    std::deque<aad::ad<T>> MC;
    std::deque<aad::ad<T>[3]> YC;
    std::deque<aad::ad<T>> RHOTC;
    std::deque<aad::ad<T>[3]> DYC;
    std::deque<aad::ad<T>> GMC;
    std::deque<aad::ad<T>[3]> GYC;
    std::deque<aad::ad<T>> GRHOC;
    std::deque<int> NPC;
    std::deque<int> STC;
    std::deque<int> CNTC;
    std::deque<T> HC;
    std::deque<bool> okD;
    std::deque<double> cP;
    std::deque<double> cT;
    std::deque<double> cTT;
    std::deque<double> c0;
    std::deque<aad::ad<T>> Xmb;
    std::deque<aad::ad<T>> Xhc;
    std::deque<aad::ad<T>> Xg0;
    std::deque<aad::ad<T>> Xgb0;
    std::deque<aad::ad<T>> Xrb;
    std::deque<aad::ad<T>[3]> Xkb;
    std::deque<bool> Xfin;
    std::deque<aad::ad<T>> Xgb1;
    std::deque<aad::ad<T>> Xgb2;
    std::deque<aad::ad<T>[3]> Xye;
    std::deque<T[3]> Xee;
    std::deque<aad::ad<T>[3]> Xde;
    std::deque<aad::ad<T>> Xg1;
    std::deque<bool> br;
    std::deque<aad::ad<T>[nb_max + 1]> Ns;
    std::deque<aad::ad<T>[nb_max + 1]> Nsh;
    std::deque<aad::ad<T>[nb_max + 1]> Ngb;
    std::deque<aad::ad<T>[nb_max + 1][3]> Nyb;
    std::deque<T[nb_max + 1][3]> Neb;
    std::deque<aad::ad<T>[nb_max + 1][3]> Ndb;
    std::deque<aad::ad<T>[nb_max + 1]> Ngs;
    std::deque<aad::ad<T>[nb_max]> Nsl;
    std::deque<int> NN;
    std::deque<aad::ad<T>> Dm;
    std::deque<aad::ad<T>[3]> Dy;
    std::deque<aad::ad<T>> Dgx;
    std::deque<aad::ad<T>> Drh;
    std::deque<aad::ad<T>[3]> Ddy;
    std::deque<aad::ad<T>> DgM;
    std::deque<aad::ad<T>[3]> Dgy;
    std::deque<aad::ad<T>> Dgr;
    std::deque<T> Dh;
    std::deque<int> Dnp;
    std::deque<int> Dst;
    std::deque<int> Dcnt;
    std::deque<bool> Drs;
    std::deque<aad::ad<T>> Rgx;
    std::deque<aad::ad<T>[3]> Ry;
    std::deque<aad::ad<T>> Rm;
    std::deque<bool> Dfa;
    std::deque<aad::ad<T>> Fr;
    std::deque<aad::ad<T>[3]> Fk1;
    std::deque<bool> Ffin;
    std::deque<aad::ad<T>> Fgx1;
    std::deque<bool> Fb1;
    std::deque<aad::ad<T>> Fhf;
    std::deque<aad::ad<T>[3]> Fy1;
    std::deque<T[3]> Fe;
    std::deque<bool> Fb2;
    std::deque<bool> Frej;
    std::deque<bool> Facc;
    std::deque<bool> Dfb;
    int n = 0;
    M[0] = +m0;
    for (int k = 0; k < 3; ++k) { Y[0][k] = +y0[k]; }
    H[0] = +h0;
    RHOT[0] = +rho0;
    GX[0] = +rho0;
    PH[0] = phase0;
    if (bd) { GM[0] = +m0; } else { GM[0] = Mtot - m0; }
    for (int k = 0; k < 3; ++k) { GY[0][k] = +y0[k]; }
    GRHO[0] = +rho0;
    PM[0] = GM[0].v;
    PP[0] = y0[1].v;
    PT[0] = y0[2].v;
    CNT[0] = 0;
    for (int k = 0; k < 3; ++k) { DY[0][k] = T(0); }
    for (int i = 0; ; ++i) {
        if (!(M[i].v < m_end.v && (bd ? (Y[i][1].v > P_stop) : (Y[i][1].v < P_stop)))) { n = i; break; }
        M.emplace_back();  Y.emplace_back();  H.emplace_back();  GX.emplace_back();  RHOT.emplace_back();
        DY.emplace_back();  GM.emplace_back();  GY.emplace_back();  GRHO.emplace_back();  PM.emplace_back();
        PP.emplace_back();  PT.emplace_back();  PH.emplace_back();  CNT.emplace_back();
        RU.emplace_back();  EG.emplace_back();  EY.emplace_back();  ED.emplace_back();  ET.emplace_back();
        EHN.emplace_back();  EST.emplace_back();  okA.emplace_back();  bc.emplace_back();  NPB.emplace_back();
        fB.emplace_back();  RB.emplace_back();  chg.emplace_back();  bdo.emplace_back();  QB.emplace_back();
        NJ.emplace_back();  fC.emplace_back();  MC.emplace_back();  YC.emplace_back();  RHOTC.emplace_back();
        DYC.emplace_back();  GMC.emplace_back();  GYC.emplace_back();  GRHOC.emplace_back();  NPC.emplace_back();
        STC.emplace_back();  CNTC.emplace_back();  HC.emplace_back();  okD.emplace_back();  cP.emplace_back();
        cT.emplace_back();  cTT.emplace_back();  c0.emplace_back();  Xmb.emplace_back();  Xhc.emplace_back();
        Xg0.emplace_back();  Xgb0.emplace_back();  Xrb.emplace_back();  Xkb.emplace_back();  Xfin.emplace_back();
        Xgb1.emplace_back();  Xgb2.emplace_back();  Xye.emplace_back();  Xee.emplace_back();  Xde.emplace_back();
        Xg1.emplace_back();  br.emplace_back();  Ns.emplace_back();  Nsh.emplace_back();  Ngb.emplace_back();
        Nyb.emplace_back();  Neb.emplace_back();  Ndb.emplace_back();  Ngs.emplace_back();  Nsl.emplace_back();
        NN.emplace_back();
        RU[i] = (CNT[i] > 0) ? 1 : 0;
        T y_v[3];
        T dy_v[3];
        T ey_v[3];
        T ed_v[3];
        T et_v;
        for (int k = 0; k < 3; ++k) { y_v[k] = Y[i][k].v; }
        for (int k = 0; k < 3; ++k) { dy_v[k] = DY[i][k].v; }
        EG[i] = evolve_step(M[i].v, y_v, H[i].v, m_end.v, dy_v, RU[i], GX[i].v, Mtot.v, ode_tol, dir, PH[i], ey_v, ed_v,
                            et_v, EHN[i], EST[i]);
        for (int k = 0; k < 3; ++k) { EY[i][k] = ey_v[k]; }
        for (int k = 0; k < 3; ++k) { ED[i][k] = ed_v[k]; }
        ET[i] = et_v;
        okA[i] = (EST[i] == ok);
        bc[i] = (!okA[i] && EST[i] == badfunc && H[i].v / T(ME) > T(1E-13));
        if (okA[i]) {
            NPB[i] = magrathea_find_phase(layer, EY[i][1].v, EY[i][2].v);
            fB[i] = (NPB[i] < 0);
        } else {
            fB[i] = false;
        }
        if ((!okA[i] && !bc[i]) || fB[i]) { n = i + 1; break; }
        if (okA[i]) {
            RB[i] = eos_density(EY[i][1].v, EY[i][2].v, RHOT[i].v, NPB[i]);
            chg[i] = (NPB[i] != PH[i]);
            const T dmv = bd ? ET[i].v - GM[i].v : GM[i].v - Mtot.v + ET[i].v;
            bdo[i] = (chg[i] && dmv > hmax);
            if (bdo[i]) {
                QB[i] = int(Dm.size());
                const int q = QB[i];
                Dm.emplace_back();  Dy.emplace_back();  Dgx.emplace_back();  Drh.emplace_back();  Ddy.emplace_back();
                DgM.emplace_back();  Dgy.emplace_back();  Dgr.emplace_back();  Dh.emplace_back();  Dnp.emplace_back();
                Dst.emplace_back();  Dcnt.emplace_back();  Drs.emplace_back();  Rgx.emplace_back();  Ry.emplace_back();
                Rm.emplace_back();  Dfa.emplace_back();  Fr.emplace_back();  Fk1.emplace_back();  Ffin.emplace_back();
                Fgx1.emplace_back();  Fb1.emplace_back();  Fhf.emplace_back();  Fy1.emplace_back();  Fe.emplace_back();
                Fb2.emplace_back();  Frej.emplace_back();  Facc.emplace_back();  Dfb.emplace_back();
                Dm[q] = +ET[i];
                for (int k = 0; k < 3; ++k) { Dy[q][k] = +EY[i][k]; }
                Dgx[q] = +EG[i];
                Drh[q] = +RB[i];
                for (int k = 0; k < 3; ++k) { Ddy[q][k] = +ED[i][k]; }
                DgM[q] = +GM[i];
                for (int k = 0; k < 3; ++k) { Dgy[q][k] = +GY[i][k]; }
                Dgr[q] = +GRHO[i];
                Dh[q] = dmv;
                Dnp[q] = NPB[i];
                Dst[q] = ok;
                Dcnt[q] = 1;
                for (int j = 0; ; ++j) {
                    const int p = q + j;
                    Dm.emplace_back();  Dy.emplace_back();  Dgx.emplace_back();  Drh.emplace_back();  Ddy.emplace_back();
                    DgM.emplace_back();  Dgy.emplace_back();  Dgr.emplace_back();  Dh.emplace_back();  Dnp.emplace_back();
                    Dst.emplace_back();  Dcnt.emplace_back();  Drs.emplace_back();  Rgx.emplace_back();  Ry.emplace_back();
                    Rm.emplace_back();  Dfa.emplace_back();  Fr.emplace_back();  Fk1.emplace_back();  Ffin.emplace_back();
                    Fgx1.emplace_back();  Fb1.emplace_back();  Fhf.emplace_back();  Fy1.emplace_back();  Fe.emplace_back();
                    Fb2.emplace_back();  Frej.emplace_back();  Facc.emplace_back();  Dfb.emplace_back();
                    Dh[p + 1] = (Dh[p] > hmax || Dst[p] == failure) ? Dh[p] / T(2) : Dh[p];
                    Drs[p] = (Dnp[p] != PH[i] || Dst[p] == failure);
                    if (Drs[p]) {
                        Rgx[p] = +Dgr[p];
                        for (int k = 0; k < 3; ++k) { Ry[p][k] = +Dgy[p][k]; }
                        if (bd) { Rm[p] = +DgM[p]; } else { Rm[p] = Mtot - DgM[p]; }
                        DgM[p + 1] = +DgM[p];
                        for (int k = 0; k < 3; ++k) { Dgy[p + 1][k] = +Dgy[p][k]; }
                        Dgr[p + 1] = +Dgr[p];
                    } else {
                        if (bd) { DgM[p + 1] = +Dm[p]; } else { DgM[p + 1] = Mtot - Dm[p]; }
                        for (int k = 0; k < 3; ++k) { Dgy[p + 1][k] = +Dy[p][k]; }
                        Dgr[p + 1] = +Drh[p];
                        Rgx[p] = +Dgx[p];
                        for (int k = 0; k < 3; ++k) { Ry[p][k] = +Dy[p][k]; }
                        Rm[p] = +Dm[p];
                    }
                    Dfa[p] = (Dh[p + 1] < hmax / T(10));
                    if (Dfa[p]) { NJ[i] = j + 1; break; }
                    T ry_v[3];
                    T k1_v[3];
                    for (int k = 0; k < 3; ++k) { ry_v[k] = Ry[p][k].v; }
                    Fr[p] = hydro_rhs(Rm[p].v, ry_v, Mtot.v, Rgx[p].v, dir, PH[i], k1_v);
                    for (int k = 0; k < 3; ++k) { Fk1[p][k] = k1_v[k]; }
                    Ffin[p] = magrathea_finite(Fr[p].v);
                    if (Ffin[p]) { Fgx1[p] = +Fr[p]; } else { Fgx1[p] = +Rgx[p]; }
                    Fb1[p] = !(magrathea_finite(Fr[p].v) && magrathea_finite(Fk1[p][0].v) && magrathea_finite(Fk1[p][1].v)
                               && (dir > 0 || magrathea_finite(Fk1[p][2].v)));
                    if (Fb1[p]) {
                        Dgx[p + 1] = +Fgx1[p];
                        for (int k = 0; k < 3; ++k) { Ddy[p + 1][k] = +Ddy[p][k]; }
                        Dm[p + 1] = +Rm[p];
                        for (int k = 0; k < 3; ++k) { Dy[p + 1][k] = +Ry[p][k]; }
                        Facc[p] = false;
                        Dst[p + 1] = badfunc;
                    } else {
                        Fhf[p] = T(Dh[p + 1]);
                        T y1_v[3];
                        T d1_v[3];
                        Dgx[p + 1] = rkf45_step(Rm[p].v, Fhf[p].v, ry_v, k1_v, Mtot.v, Fgx1[p].v, dir, PH[i], y1_v, Fe[p],
                                                d1_v);
                        for (int k = 0; k < 3; ++k) { Fy1[p][k] = y1_v[k]; }
                        for (int k = 0; k < 3; ++k) { Ddy[p + 1][k] = d1_v[k]; }
                        Fb2[p] = !(magrathea_finite(Fy1[p][0].v) && magrathea_finite(Fy1[p][1].v)
                                   && magrathea_finite(Fy1[p][2].v) && magrathea_finite(Ddy[p + 1][0].v)
                                   && magrathea_finite(Ddy[p + 1][1].v) && (dir > 0 || magrathea_finite(Ddy[p + 1][2].v)));
                        const T yv[3] = {Fy1[p][0].v, Fy1[p][1].v, Fy1[p][2].v};
                        Frej[p] = (!Fb2[p] && rkf45_hnew(Dh[p + 1], yv, Fe[p], ode_tol) < Dh[p + 1]);
                        Facc[p] = (!Fb2[p] && !Frej[p]);
                        if (Facc[p]) {
                            Dm[p + 1] = Rm[p] + Fhf[p];
                            for (int k = 0; k < 3; ++k) { Dy[p + 1][k] = +Fy1[p][k]; }
                        } else {
                            Dm[p + 1] = +Rm[p];
                            for (int k = 0; k < 3; ++k) { Dy[p + 1][k] = +Ry[p][k]; }
                        }
                        Dst[p + 1] = Fb2[p] ? badfunc : (Frej[p] ? failure : ok);
                    }
                    Dcnt[p + 1] = (Drs[p] ? 0 : Dcnt[p]) + (Facc[p] ? 1 : 0);
                    if (Facc[p]) {
                        Dnp[p + 1] = magrathea_find_phase(layer, Dy[p + 1][1].v, Dy[p + 1][2].v);
                        Dfb[p] = (Dnp[p + 1] < 0);
                        if (Dfb[p]) { NJ[i] = j + 1; break; }
                        Drh[p + 1] = eos_density(Dy[p + 1][1].v, Dy[p + 1][2].v, Drh[p].v, Dnp[p + 1]);
                    } else {
                        Dnp[p + 1] = Dnp[p];
                        Drh[p + 1] = +Drh[p];
                    }
                    if (!(Dh[p + 1] > hmax)) { NJ[i] = j + 1; break; }
                }
            }
            fC[i] = (bdo[i] && (Dfa[QB[i] + NJ[i] - 1] || (Facc[QB[i] + NJ[i] - 1] && Dfb[QB[i] + NJ[i] - 1])));
            if (fC[i]) { n = i + 1; break; }
            if (bdo[i]) {
                const int e = QB[i] + NJ[i];
                MC[i] = +Dm[e];
                for (int k = 0; k < 3; ++k) { YC[i][k] = +Dy[e][k]; }
                RHOTC[i] = +Drh[e];
                for (int k = 0; k < 3; ++k) { DYC[i][k] = +Ddy[e][k]; }
                GMC[i] = +DgM[e];
                for (int k = 0; k < 3; ++k) { GYC[i][k] = +Dgy[e][k]; }
                GRHOC[i] = +Dgr[e];
                NPC[i] = Dnp[e];
                STC[i] = Dst[e];
                CNTC[i] = Dcnt[e];
                HC[i] = Dh[e];
            } else {
                MC[i] = +ET[i];
                for (int k = 0; k < 3; ++k) { YC[i][k] = +EY[i][k]; }
                RHOTC[i] = +RB[i];
                for (int k = 0; k < 3; ++k) { DYC[i][k] = +ED[i][k]; }
                GMC[i] = +GM[i];
                for (int k = 0; k < 3; ++k) { GYC[i][k] = +GY[i][k]; }
                GRHOC[i] = +GRHO[i];
                NPC[i] = NPB[i];
                STC[i] = ok;
                CNTC[i] = 1;
                HC[i] = EHN[i];
            }
            okD[i] = (STC[i] == ok && NPC[i] != PH[i]);
            if (okD[i]) {
                const int qq = (PH[i] > NPC[i]) ? PH[i] : NPC[i];
                if (layer == 0) {
                    const bool line1 = T(12.8) * (GYC[i][1].v / T(1E10)) + T(2424) >= T(13.7) * (GYC[i][1].v / T(1E10)) + T(2328);
                    cP[i] = line1 ? -12.8 : -13.7;
                    cT[i] = 1;
                    cTT[i] = 0;
                    c0[i] = line1 ? -2424 : -2328;
                } else if (qq == 6) {
                    cP[i] = 1;
                    cT[i] = -7E-3;
                    cTT[i] = 0;
                    c0[i] = -112.5;
                } else if (qq == 5) {
                    cP[i] = 1;
                    cT[i] = 2.12E-4;
                    cTT[i] = 3.49E-7;
                    c0[i] = -24.3;
                } else if (qq == 4) {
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
                if (bd) { Xmb[i] = +GMC[i]; } else { Xmb[i] = Mtot - GMC[i]; }
                Xhc[i] = MC[i] - Xmb[i];
                Xg0[i] = T(cP[i]) * (GYC[i][1] / T(1E10)) + T(cT[i]) * GYC[i][2] + T(cTT[i]) * GYC[i][2] * GYC[i][2] + T(c0[i]);
                Xgb0[i] = +GRHOC[i];
                T gy_v[3];
                T kb_v[3];
                T ye_v[3];
                T de_v[3];
                for (int k = 0; k < 3; ++k) { gy_v[k] = GYC[i][k].v; }
                Xrb[i] = hydro_rhs(Xmb[i].v, gy_v, Mtot.v, Xgb0[i].v, dir, PH[i], kb_v);
                for (int k = 0; k < 3; ++k) { Xkb[i][k] = kb_v[k]; }
                Xfin[i] = magrathea_finite(Xrb[i].v);
                if (Xfin[i]) { Xgb1[i] = +Xrb[i]; } else { Xgb1[i] = +Xgb0[i]; }
                Xgb2[i] = rkf45_step(Xmb[i].v, Xhc[i].v, gy_v, kb_v, Mtot.v, Xgb1[i].v, dir, PH[i], ye_v, Xee[i], de_v);
                for (int k = 0; k < 3; ++k) { Xye[i][k] = ye_v[k]; }
                for (int k = 0; k < 3; ++k) { Xde[i][k] = de_v[k]; }
                Xg1[i] = T(cP[i]) * (Xye[i][1] / T(1E10)) + T(cT[i]) * Xye[i][2] + T(cTT[i]) * Xye[i][2] * Xye[i][2] + T(c0[i]);
                br[i] = (magrathea_finite(Xg1[i].v)
                         && ((Xg0[i].v < T(0) && Xg1[i].v > T(0)) || (Xg0[i].v > T(0) && Xg1[i].v < T(0))));
                if (br[i]) {
                    T yb_v[3];
                    T db_v[3];
                    Ns[i][0] = Xg0[i] / (Xg0[i] - Xg1[i]);
                    Nsh[i][0] = Ns[i][0] * Xhc[i];
                    Ngb[i][0] = rkf45_step(Xmb[i].v, Nsh[i][0].v, gy_v, kb_v, Mtot.v, Xgb2[i].v, dir, PH[i], yb_v, Neb[i][0],
                                           db_v);
                    for (int k = 0; k < 3; ++k) { Nyb[i][0][k] = yb_v[k]; }
                    for (int k = 0; k < 3; ++k) { Ndb[i][0][k] = db_v[k]; }
                    Ngs[i][0] = T(cP[i]) * (Nyb[i][0][1] / T(1E10)) + T(cT[i]) * Nyb[i][0][2]
                              + T(cTT[i]) * Nyb[i][0][2] * Nyb[i][0][2] + T(c0[i]);
                    NN[i] = nb_max;
                    for (int nb = 0; nb < nb_max; ++nb) {
                        const T size = aad::abs(T(cP[i]) * (Nyb[i][nb][1].v / T(1E10))) + aad::abs(T(cT[i]) * Nyb[i][nb][2].v)
                                     + aad::abs(T(cTT[i]) * Nyb[i][nb][2].v * Nyb[i][nb][2].v) + aad::abs(T(c0[i]));
                        if (!(aad::abs(Ngs[i][nb].v) > T(g_rel) * size)) { NN[i] = nb; break; }
                        Nsl[i][nb] = Xhc[i] * (T(cP[i]) * (Ndb[i][nb][1] / T(1E10))
                                               + (T(cT[i]) + T(2 * cTT[i]) * Nyb[i][nb][2]) * Ndb[i][nb][2]);
                        Ns[i][nb + 1] = aad::min(aad::max(Ns[i][nb] - Ngs[i][nb] / Nsl[i][nb], T(0)), T(1));
                        Nsh[i][nb + 1] = Ns[i][nb + 1] * Xhc[i];
                        Ngb[i][nb + 1] = rkf45_step(Xmb[i].v, Nsh[i][nb + 1].v, gy_v, kb_v, Mtot.v, Ngb[i][nb].v, dir, PH[i],
                                                    yb_v, Neb[i][nb + 1], db_v);
                        for (int k = 0; k < 3; ++k) { Nyb[i][nb + 1][k] = yb_v[k]; }
                        for (int k = 0; k < 3; ++k) { Ndb[i][nb + 1][k] = db_v[k]; }
                        Ngs[i][nb + 1] = T(cP[i]) * (Nyb[i][nb + 1][1] / T(1E10)) + T(cT[i]) * Nyb[i][nb + 1][2]
                                       + T(cTT[i]) * Nyb[i][nb + 1][2] * Nyb[i][nb + 1][2] + T(c0[i]);
                    }
                    M[i + 1] = Xmb[i] + Ns[i][NN[i]] * Xhc[i];
                    for (int k = 0; k < 3; ++k) { Y[i + 1][k] = +Nyb[i][NN[i]][k]; }
                    for (int k = 0; k < 3; ++k) { DY[i + 1][k] = +Ndb[i][NN[i]][k]; }
                    CNT[i + 1] = 1;
                    RHOT[i + 1] = eos_density(Y[i + 1][1].v, Y[i + 1][2].v, RHOTC[i].v, NPC[i]);
                }
            } else {
                br[i] = false;
            }
            if (!br[i]) {
                M[i + 1] = +MC[i];
                for (int k = 0; k < 3; ++k) { Y[i + 1][k] = +YC[i][k]; }
                for (int k = 0; k < 3; ++k) { DY[i + 1][k] = +DYC[i][k]; }
                CNT[i + 1] = CNTC[i];
                RHOT[i + 1] = +RHOTC[i];
            }
            PH[i + 1] = NPC[i];
            PM[i + 1] = GMC[i].v;
            PP[i + 1] = GYC[i][1].v;
            PT[i + 1] = GYC[i][2].v;
            if (bd) { GM[i + 1] = +M[i + 1]; } else { GM[i + 1] = Mtot - M[i + 1]; }
            for (int k = 0; k < 3; ++k) { GY[i + 1][k] = +Y[i + 1][k]; }
            GRHO[i + 1] = +RHOT[i + 1];
            GX[i + 1] = +RHOT[i + 1];
            H[i + 1] = T(HC[i]);
        } else {
            M[i + 1] = +M[i];
            for (int k = 0; k < 3; ++k) { Y[i + 1][k] = +Y[i][k]; }
            H[i + 1] = T(H[i].v / T(2));
            GX[i + 1] = +EG[i];
            RHOT[i + 1] = +RHOT[i];
            for (int k = 0; k < 3; ++k) { DY[i + 1][k] = +DY[i][k]; }
            GM[i + 1] = +GM[i];
            for (int k = 0; k < 3; ++k) { GY[i + 1][k] = +GY[i][k]; }
            GRHO[i + 1] = +GRHO[i];
            PM[i + 1] = PM[i];
            PP[i + 1] = PP[i];
            PT[i + 1] = PT[i];
            PH[i + 1] = PH[i];
            CNT[i + 1] = 0;
        }
    }
    const bool failed = (n > 0 && ((!okA[n - 1] && !bc[n - 1]) || fB[n - 1] || fC[n - 1]));
    if (failed) {
        for (int k = 0; k < 4; ++k) { out[k] = T(NAN); }
        for (int k = 0; k < 4; ++k) { ctl[k] = T(NAN); }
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
        if (okA[i] && !fB[i]) {
            if (!fC[i]) {
                adj(H[i + 1]) = T(HC[i]);
                adj(GX[i + 1]) = +RHOT[i + 1];
                adj(GRHO[i + 1]) = +RHOT[i + 1];
                for (int k = 2; k >= 0; --k) { adj(GY[i + 1][k]) = +Y[i + 1][k]; }
                if (bd) { adj(GM[i + 1]) = +M[i + 1]; } else { adj(GM[i + 1]) = Mtot - M[i + 1]; }
                if (!br[i]) {
                    adj(RHOT[i + 1]) = +RHOTC[i];
                    for (int k = 2; k >= 0; --k) { adj(DY[i + 1][k]) = +DYC[i][k]; }
                    for (int k = 2; k >= 0; --k) { adj(Y[i + 1][k]) = +YC[i][k]; }
                    adj(M[i + 1]) = +MC[i];
                }
                if (okD[i]) {
                    if (br[i]) {
                        eos_density_adj(Y[i + 1][1], Y[i + 1][2], RHOTC[i], NPC[i], RHOT[i + 1]);
                        for (int k = 2; k >= 0; --k) { adj(DY[i + 1][k]) = +Ndb[i][NN[i]][k]; }
                        for (int k = 2; k >= 0; --k) { adj(Y[i + 1][k]) = +Nyb[i][NN[i]][k]; }
                        adj(M[i + 1]) = Xmb[i] + Ns[i][NN[i]] * Xhc[i];
                        for (int nb = NN[i] - 1; nb >= 0; --nb) {
                            adj(Ngs[i][nb + 1]) = T(cP[i]) * (Nyb[i][nb + 1][1] / T(1E10)) + T(cT[i]) * Nyb[i][nb + 1][2]
                                                + T(cTT[i]) * Nyb[i][nb + 1][2] * Nyb[i][nb + 1][2] + T(c0[i]);
                            rkf45_step_adj(Xmb[i], Nsh[i][nb + 1], GYC[i], Xkb[i], Mtot, Ngb[i][nb], dir, PH[i], Nyb[i][nb + 1],
                                           Neb[i][nb + 1], Ndb[i][nb + 1], Ngb[i][nb + 1]);
                            adj(Nsh[i][nb + 1]) = Ns[i][nb + 1] * Xhc[i];
                            adj(Ns[i][nb + 1]) = aad::min(aad::max(Ns[i][nb] - Ngs[i][nb] / Nsl[i][nb], T(0)), T(1));
                            adj(Nsl[i][nb]) = Xhc[i] * (T(cP[i]) * (Ndb[i][nb][1] / T(1E10))
                                                        + (T(cT[i]) + T(2 * cTT[i]) * Nyb[i][nb][2]) * Ndb[i][nb][2]);
                        }
                        adj(Ngs[i][0]) = T(cP[i]) * (Nyb[i][0][1] / T(1E10)) + T(cT[i]) * Nyb[i][0][2]
                                       + T(cTT[i]) * Nyb[i][0][2] * Nyb[i][0][2] + T(c0[i]);
                        rkf45_step_adj(Xmb[i], Nsh[i][0], GYC[i], Xkb[i], Mtot, Xgb2[i], dir, PH[i], Nyb[i][0], Neb[i][0],
                                       Ndb[i][0], Ngb[i][0]);
                        adj(Nsh[i][0]) = Ns[i][0] * Xhc[i];
                        adj(Ns[i][0]) = Xg0[i] / (Xg0[i] - Xg1[i]);
                    }
                    adj(Xg1[i]) = T(cP[i]) * (Xye[i][1] / T(1E10)) + T(cT[i]) * Xye[i][2] + T(cTT[i]) * Xye[i][2] * Xye[i][2]
                                + T(c0[i]);
                    rkf45_step_adj(Xmb[i], Xhc[i], GYC[i], Xkb[i], Mtot, Xgb1[i], dir, PH[i], Xye[i], Xee[i], Xde[i], Xgb2[i]);
                    if (Xfin[i]) { adj(Xgb1[i]) = +Xrb[i]; } else { adj(Xgb1[i]) = +Xgb0[i]; }
                    hydro_rhs_adj(Xmb[i], GYC[i], Mtot, Xgb0[i], dir, PH[i], Xkb[i], Xrb[i]);
                    adj(Xgb0[i]) = +GRHOC[i];
                    adj(Xg0[i]) = T(cP[i]) * (GYC[i][1] / T(1E10)) + T(cT[i]) * GYC[i][2] + T(cTT[i]) * GYC[i][2] * GYC[i][2]
                                + T(c0[i]);
                    adj(Xhc[i]) = MC[i] - Xmb[i];
                    if (bd) { adj(Xmb[i]) = +GMC[i]; } else { adj(Xmb[i]) = Mtot - GMC[i]; }
                }
                if (bdo[i]) {
                    const int e = QB[i] + NJ[i];
                    adj(GRHOC[i]) = +Dgr[e];
                    for (int k = 2; k >= 0; --k) { adj(GYC[i][k]) = +Dgy[e][k]; }
                    adj(GMC[i]) = +DgM[e];
                    for (int k = 2; k >= 0; --k) { adj(DYC[i][k]) = +Ddy[e][k]; }
                    adj(RHOTC[i]) = +Drh[e];
                    for (int k = 2; k >= 0; --k) { adj(YC[i][k]) = +Dy[e][k]; }
                    adj(MC[i]) = +Dm[e];
                } else {
                    adj(GRHOC[i]) = +GRHO[i];
                    for (int k = 2; k >= 0; --k) { adj(GYC[i][k]) = +GY[i][k]; }
                    adj(GMC[i]) = +GM[i];
                    for (int k = 2; k >= 0; --k) { adj(DYC[i][k]) = +ED[i][k]; }
                    adj(RHOTC[i]) = +RB[i];
                    for (int k = 2; k >= 0; --k) { adj(YC[i][k]) = +EY[i][k]; }
                    adj(MC[i]) = +ET[i];
                }
            }
            if (bdo[i]) {
                const int q = QB[i];
                for (int p = q + NJ[i] - 1; p >= q; --p) {
                    if (!Dfa[p]) {
                        if (Facc[p]) {
                            if (!Dfb[p]) { eos_density_adj(Dy[p + 1][1], Dy[p + 1][2], Drh[p], Dnp[p + 1], Drh[p + 1]); }
                        } else {
                            adj(Drh[p + 1]) = +Drh[p];
                        }
                        if (Fb1[p]) {
                            for (int k = 2; k >= 0; --k) { adj(Dy[p + 1][k]) = +Ry[p][k]; }
                            adj(Dm[p + 1]) = +Rm[p];
                            for (int k = 2; k >= 0; --k) { adj(Ddy[p + 1][k]) = +Ddy[p][k]; }
                            adj(Dgx[p + 1]) = +Fgx1[p];
                        } else {
                            if (Facc[p]) {
                                for (int k = 2; k >= 0; --k) { adj(Dy[p + 1][k]) = +Fy1[p][k]; }
                                adj(Dm[p + 1]) = Rm[p] + Fhf[p];
                            } else {
                                for (int k = 2; k >= 0; --k) { adj(Dy[p + 1][k]) = +Ry[p][k]; }
                                adj(Dm[p + 1]) = +Rm[p];
                            }
                            rkf45_step_adj(Rm[p], Fhf[p], Ry[p], Fk1[p], Mtot, Fgx1[p], dir, PH[i], Fy1[p], Fe[p], Ddy[p + 1],
                                           Dgx[p + 1]);
                            adj(Fhf[p]) = T(Dh[p + 1]);
                        }
                        if (Ffin[p]) { adj(Fgx1[p]) = +Fr[p]; } else { adj(Fgx1[p]) = +Rgx[p]; }
                        hydro_rhs_adj(Rm[p], Ry[p], Mtot, Rgx[p], dir, PH[i], Fk1[p], Fr[p]);
                    }
                    if (Drs[p]) {
                        adj(Dgr[p + 1]) = +Dgr[p];
                        for (int k = 2; k >= 0; --k) { adj(Dgy[p + 1][k]) = +Dgy[p][k]; }
                        adj(DgM[p + 1]) = +DgM[p];
                        if (bd) { adj(Rm[p]) = +DgM[p]; } else { adj(Rm[p]) = Mtot - DgM[p]; }
                        for (int k = 2; k >= 0; --k) { adj(Ry[p][k]) = +Dgy[p][k]; }
                        adj(Rgx[p]) = +Dgr[p];
                    } else {
                        adj(Rm[p]) = +Dm[p];
                        for (int k = 2; k >= 0; --k) { adj(Ry[p][k]) = +Dy[p][k]; }
                        adj(Rgx[p]) = +Dgx[p];
                        adj(Dgr[p + 1]) = +Drh[p];
                        for (int k = 2; k >= 0; --k) { adj(Dgy[p + 1][k]) = +Dy[p][k]; }
                        if (bd) { adj(DgM[p + 1]) = +Dm[p]; } else { adj(DgM[p + 1]) = Mtot - Dm[p]; }
                    }
                }
                adj(Dgr[q]) = +GRHO[i];
                for (int k = 2; k >= 0; --k) { adj(Dgy[q][k]) = +GY[i][k]; }
                adj(DgM[q]) = +GM[i];
                for (int k = 2; k >= 0; --k) { adj(Ddy[q][k]) = +ED[i][k]; }
                adj(Drh[q]) = +RB[i];
                adj(Dgx[q]) = +EG[i];
                for (int k = 2; k >= 0; --k) { adj(Dy[q][k]) = +EY[i][k]; }
                adj(Dm[q]) = +ET[i];
            }
            eos_density_adj(EY[i][1], EY[i][2], RHOT[i], NPB[i], RB[i]);
        } else if (bc[i]) {
            adj(GRHO[i + 1]) = +GRHO[i];
            for (int k = 2; k >= 0; --k) { adj(GY[i + 1][k]) = +GY[i][k]; }
            adj(GM[i + 1]) = +GM[i];
            for (int k = 2; k >= 0; --k) { adj(DY[i + 1][k]) = +DY[i][k]; }
            adj(RHOT[i + 1]) = +RHOT[i];
            adj(GX[i + 1]) = +EG[i];
            adj(H[i + 1]) = T(H[i].v / T(2));
            for (int k = 2; k >= 0; --k) { adj(Y[i + 1][k]) = +Y[i][k]; }
            adj(M[i + 1]) = +M[i];
        }
        evolve_step_adj(M[i], Y[i], H[i], m_end, DY[i], RU[i], GX[i], Mtot, ode_tol, dir, PH[i], EY[i], ED[i], ET[i], EHN[i],
                        EST[i], EG[i]);
    }
    for (int k = 2; k >= 0; --k) { adj(DY[0][k]) = T(0); }
    adj(GRHO[0]) = +rho0;
    for (int k = 2; k >= 0; --k) { adj(GY[0][k]) = +y0[k]; }
    if (bd) { adj(GM[0]) = +m0; } else { adj(GM[0]) = Mtot - m0; }
    adj(GX[0]) = +rho0;
    adj(RHOT[0]) = +rho0;
    adj(H[0]) = +h0;
    for (int k = 2; k >= 0; --k) { adj(Y[0][k]) = +y0[k]; }
    adj(M[0]) = +m0;
}
