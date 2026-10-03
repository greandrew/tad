// src/adjoint/integrate_layer_adj.hpp — adjoint of src/forward/tierC/integrate_layer.hpp::integrate_layer (derived via
// derive-adjoint). Host only (AAD_HOST, registry profile = "host"): the layer loop and the phase-boundary halving loop
// have no cap (R5 host-only form, std::deque storage, executed counts recorded); the boundary Newton loop is bounded
// (cap nb_max = 8, count recorded in KN[i]).
// m0, y0[0..2], h0, rho0, m_end and Mtot are differentiated inputs (never assigned); P_stop and ode_tol are R7 plain T,
// dir, layer and phase0 control integers, all in their forward positions. out[0..3] are pure output slots (written once
// per path); ctl[0..3] are the non-differentiated outputs (§4, R7): plain T&, set from .v, no reverse statement.
// SSA. Outer iteration i (0 … n-1) maps loop state i to i+1: M (m), Y[c] (y), H (h), RT (rhot), GX (gx), GM (gM),
// GY[c] (gy), GR (grho), DY[c] (dydt) are ad<T> per iteration; PM, PP, PT (previous grid point, R7 plain T), PH (phase)
// and CN (count) are plain per iteration. Within iteration i, the halving loop's state j (0 … ND[i]) is Md, Yd, Dd, Xd,
// Rd, GMd, GYd, GRd (ad<T>) and Sd (status), Nd (new_phase), Cd (count), PMd, PPd, PTd (plain); state 0 is the state
// after the accepted evolve_step and its eos_density. The step h is the sequence Hd[i][0] = S(hn) after evolve_step,
// Hd[i][1] = S(value(dm)) when the halving loop runs, Hd[i][j + 2] after halving-loop iteration j; its last element
// is Hd[i][HF[i]]. Every φ (a variable one arm leaves unchanged) is a value copy (+x, R8) in that arm, assigned to the
// same SSA local the other arm's forward statement assigns.
// Numbered statements (TBR references):
//  1 hmax = T(ME)·ode_tol (R7)                 2 bd = (dir > 0) (R4)
//  3 M[0] = +m0   4 Y[0][c] = +y0[c]   5 H[0] = +h0   6 RT[0] = +rho0   7 GX[0] = +rho0   8 PH[0] = phase0
//  9 GM[0] = bd ? +m0 : Mtot - m0   10 GY[0][c] = +y0[c]   11 GR[0] = +rho0   12 PM/PP/PT[0] (R7), CN[0] = 0
// 13 DY[0][c] = T(0)
// outer loop (exit on M[i].v, Y[i][1].v; n, fl recorded):
// 14 RU[i] = CN[i] > 0
// 15 Xd[i][0] = evolve_step(M[i], Y[i], H[i], m_end, DY[i], RU[i], GX[i], Mtot, …) → EY[i], ED[i], ET[i], EH[i], ES[i]
// 16 eo[i] = (ES[i] == ok)
//   eo:  17 Md[i][0] = +ET[i]; Hd[i][0] = T(EH[i]); Yd[i][0][c] = +EY[i][c]; Dd[i][0][c] = +ED[i][c]; Cd, Sd (control)
//        18 Nd[i][0] = find_phase (control); nf[i] → fail
//        19 Rd[i][0] = eos_density(Yd[i][0][1], Yd[i][0][2], RT[i], Nd[i][0])
//        20 GMd[i][0] = +GM[i]; GYd[i][0][c] = +GY[i][c]; GRd[i][0] = +GR[i]; PMd/PPd/PTd[i][0] (loop-state init)
//        21 pc[i]; DM[i] (R7); dw[i] = pc && DM > hmax
//        22 dw: Hd[i][1] = T(DM[i]); halving loop j (ND[i], wf[i] recorded):
//           23 ha: Hd[i][j+2] = Hd[i][j+1] / T(2) | +Hd[i][j+1]
//           24 rs: CR = 0; XR = +GRd[j]; YR[c] = +GYd[j][c]; MR = bd ? +GMd[j] : Mtot - GMd[j]; φ GMd/GYd/GRd[j+1]
//              | PMd/PPd/PTd[j+1] (R7); GMd[j+1] = bd ? +Md[j] : Mtot - Md[j]; GYd[j+1][c] = +Yd[j][c];
//                GRd[j+1] = +Rd[j]; φ CR, XR = +Xd[j], YR[c] = +Yd[j][c], MR = +Md[j]
//           25 lo → fail   26 T0 = +MR   27 RR = hydro_rhs(T0, YR, Mtot, XR, …) → K1   28 fr: XA = +RR | +XR
//           29 !f1: Sd = badfunc; φ Xd[j+1] = +XA, Dd[j+1][c] = +Dd[j][c], Md[j+1] = +MR, Yd[j+1][c] = +YR[c]
//           30 f1: Xd[j+1] = rkf45_step(T0, Hd[j+2], YR, K1, Mtot, XA, …) → Y1, EE, D1   31 Dd[j+1][c] = +D1[c]
//           32 !f2: Sd = badfunc; φ Md[j+1] = +MR, Yd[j+1][c] = +YR[c]
//           33 f2: HN = rkf45_hnew (R7); sk = HN < Hd[j+2].v
//           34 sk: Sd = failure; φ Md[j+1] = +MR, Yd[j+1][c] = +YR[c]
//           35 !sk: Sd = ok; Md[j+1] = T0 + Hd[j+2]; Yd[j+1][c] = +Y1[c]
//           36 so: Nd[j+1] = find_phase; nq → fail; Rd[j+1] = eos_density(Yd[j+1][1], Yd[j+1][2], Rd[j], Nd[j+1])
//              | φ Nd[j+1] = Nd[j]; Rd[j+1] = +Rd[j]
//           37 exit when !(Hd[i][j+2].v > hmax)
//        38 cx[i] = pc && Sd[e] == ok && Nd[e] != PH[i]  (e = ND[i]; HF[i] = dw ? e + 1 : 0)
//        cx: 39 CP, CT, CTT, C0 (R7)   40 MB = bd ? +GMd[e] : Mtot - GMd[e]   41 HC = Md[e] - MB
//            42 G0 = g(GYd[e])   43 GB0 = +GRd[e]   44 RB = hydro_rhs(MB, GYd[e], Mtot, GB0, …) → KB
//            45 fb: GB1 = +RB | +GB0   46 GB2 = rkf45_step(MB, HC, GYd[e], KB, Mtot, GB1, …) → YE, EC, DE
//            47 G1 = g(YE)   48 br (recorded)
//            br: 49 SS[0] = G0 / (G0 - G1)   50 SH[0] = SS[0]·HC
//                51 GN[0] = rkf45_step(MB, SH[0], GYd[e], KB, Mtot, GB2, …) → YB[0], EB[0], DB[0]   52 GS[0] = g(YB[0])
//                Newton k (KN[i] recorded; exit on |GS[k].v| vs size (R7)):
//                53 SL[k] = HC·(…DB[k]…YB[k]…)   54 SS[k+1] = min(max(SS[k] - GS[k] / SL[k], 0), 1)
//                55 SH[k+1] = SS[k+1]·HC   56 GN[k+1] = rkf45_step(MB, SH[k+1], GYd[e], KB, Mtot, GN[k], …) → YB, EB, DB[k+1]
//                57 GS[k+1] = g(YB[k+1])
//                58 M[i+1] = MB + SS[KN]·HC   59 Y[i+1][c] = +YB[KN][c]; DY[i+1][c] = +DB[KN][c]; CN[i+1] = 1
//                60 RT[i+1] = eos_density(Y[i+1][1], Y[i+1][2], Rd[e], Nd[e])
//        61 !(cx && br): φ M[i+1] = +Md[e]; Y[i+1][c] = +Yd[e][c]; DY[i+1][c] = +Dd[e][c]; CN[i+1]; RT[i+1] = +Rd[e]
//        62 H[i+1] = +Hd[i][HF[i]]   63 PH, PM, PP, PT[i+1] (control, R7)
//        64 GM[i+1] = bd ? +M[i+1] : Mtot - M[i+1]   65 GY[i+1][c] = +Y[i+1][c]   66 GR[i+1] = +RT[i+1]
//        67 GX[i+1] = +RT[i+1]
//   !eo: 68 rt[i] (recorded) → else fail
//        69 H[i+1] = T(H[i].v / T(2)); CN[i+1] = 0; φ M, Y[c], DY[c], RT = +… [i]; GX[i+1] = +Xd[i][0]; PH, PM, PP,
//           PT copies; φ GM[i+1] = +GM[i], GY[i+1][c] = +GY[i][c], GR[i+1] = +GR[i]
// 70 fl: out[k] = T(NAN), ctl[k] = NAN   71 !fl: out[0] = +M[n]; out[1 + c] = +Y[n][c]; ctl from .v
// Composite calls (§4): evolve_step, hydro_rhs, rkf45_step, eos_density on values in the forward sweep with plain-T
// value views of their array arguments (R7, forward sweep only, no mirror; rkf45_step_adj precedent), their _adj on
// the ad<T> objects at the mirrored positions; rkf45_hnew, magrathea_find_phase, magrathea_finite are control on values.
// The argument s·hc of the boundary rkf45_step calls is the SSA local SH[k] (a composite call takes ad<T> lvalues).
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
    // TBR: ME R7 constant (constexpr); ok R7 constant (constexpr); failure R7 constant (constexpr); badfunc R7 constant (constexpr); nb_max R7 constant (constexpr), Newton loop cap (R5); g_rel R7 constant (constexpr); hmax (stmt 1) R7 constant; bd (stmt 2) recorded once (R4); M[i] (stmts 3, 58, 61, 69) stored per iteration (R5, std::deque); Y[i][c] (stmts 4, 59, 61, 69) stored per iteration (R5, std::deque); H[i] (stmts 5, 62, 69) stored per iteration (R5, std::deque); RT[i] (stmts 6, 60, 61, 69) stored per iteration (R5, std::deque); GX[i] (stmts 7, 67, 69) stored per iteration (R5, std::deque); PH[i] (stmts 8, 63, 69) plain control per iteration (R7, std::deque); GM[i] (stmts 9, 64, 69) stored per iteration (R5, std::deque); GY[i][c] (stmts 10, 65, 69) stored per iteration (R5, std::deque); GR[i] (stmts 11, 66, 69) stored per iteration (R5, std::deque); PM[i] (stmts 12, 63, 69) plain per iteration (R7, std::deque); PP[i] (stmts 12, 63, 69) plain per iteration (R7, std::deque); PT[i] (stmts 12, 63, 69) plain per iteration (R7, std::deque); CN[i] (stmts 12, 59, 61, 69) plain control per iteration (R7, std::deque); DY[i][c] (stmts 13, 59, 61, 69) stored per iteration (R5, std::deque); RU[i] (stmt 14) plain control per iteration (R7); Y_v[c] (stmt 15) plain-T value view (R7), forward sweep only; DY_v[c] (stmt 15) plain-T value view (R7), forward sweep only; EY_v[c] (stmt 15) plain-T value view (R7), forward sweep only; ED_v[c] (stmt 15) plain-T value view (R7), forward sweep only; ET_v (stmt 15) plain-T value view (R7), forward sweep only; EY[i][c] (stmt 15) stored per iteration (R5), values recomputed identically by evolve_step_adj; ED[i][c] (stmt 15) stored per iteration (R5), values recomputed identically by evolve_step_adj; ET[i] (stmt 15) stored per iteration (R5), value recomputed identically by evolve_step_adj; EH[i] (stmt 15) non-differentiated output of evolve_step, plain per iteration (R7); ES[i] (stmt 15) control output of evolve_step, plain per iteration (R7); eo[i] (stmt 16) recorded per iteration (R4); Xd[i][j] (stmts 15, 29, 30) stored per inner iteration (R5, nested std::deque); Md[i][j] (stmts 17, 29, 32, 34, 35) stored per inner iteration (R5, nested std::deque); Hd[i][j] (stmts 17, 22, 23) stored per inner iteration (R5, nested std::deque); Yd[i][j][c] (stmts 17, 29, 32, 34, 35) stored per inner iteration (R5, nested std::deque); Dd[i][j][c] (stmts 17, 29, 31) stored per inner iteration (R5, nested std::deque); Cd[i][j] (stmts 17, 29, 32, 34, 35) plain control per inner iteration (R7); Sd[i][j] (stmts 17, 29, 32, 34, 35) plain control per inner iteration (R7); Nd[i][j] (stmts 18, 36) plain control per inner iteration (R7); nf[i] (stmt 18) recorded per iteration (R4); Rd[i][j] (stmts 19, 36) stored per inner iteration (R5, nested std::deque); GMd[i][j] (stmts 20, 24) stored per inner iteration (R5, nested std::deque); GYd[i][j][c] (stmts 20, 24) stored per inner iteration (R5, nested std::deque); GRd[i][j] (stmts 20, 24) stored per inner iteration (R5, nested std::deque); PMd[i][j] (stmts 20, 24) plain per inner iteration (R7); PPd[i][j] (stmts 20, 24) plain per inner iteration (R7); PTd[i][j] (stmts 20, 24) plain per inner iteration (R7); pc[i] (stmt 21) recorded per iteration (R4); DM[i] (stmt 21) plain per iteration (R7); dw[i] (stmt 21) recorded per iteration (R4); ND[i] (stmts 22, 25, 36, 37) recorded per iteration (R5); wf[i] (stmts 22, 25, 36) recorded per iteration (R4); ha[i][j] (stmt 23) recorded per inner iteration (R4); rs[i][j] (stmt 24) recorded per inner iteration (R4); CR[i][j] (stmt 24) plain control per inner iteration (R7); XR[i][j] (stmt 24) stored per inner iteration (R5, nested std::deque); YR[i][j][c] (stmt 24) stored per inner iteration (R5, nested std::deque); MR[i][j] (stmt 24) stored per inner iteration (R5, nested std::deque); lo[i][j] (stmt 25) recorded per inner iteration (R4); T0[i][j] (stmt 26) stored per inner iteration (R5, nested std::deque); YR_v[c] (stmt 27) plain-T value view (R7), forward sweep only; K1_v[c] (stmt 27) plain-T value view (R7), forward sweep only; RR[i][j] (stmt 27) stored per inner iteration (R5), value recomputed identically by hydro_rhs_adj; K1[i][j][c] (stmt 27) stored per inner iteration (R5), values recomputed identically by hydro_rhs_adj; fr[i][j] (stmt 28) recorded per inner iteration (R4); XA[i][j] (stmt 28) stored per inner iteration (R5, nested std::deque); f1[i][j] (stmt 29) recorded per inner iteration (R4); Y1_v[c] (stmt 30) plain-T value view (R7), forward sweep only; D1_v[c] (stmt 30) plain-T value view (R7), forward sweep only; Y1[i][j][c] (stmt 30) stored per inner iteration (R5), values recomputed identically by rkf45_step_adj; D1[i][j][c] (stmt 30) stored per inner iteration (R5), values recomputed identically by rkf45_step_adj; EE[i][j][c] (stmt 30) non-differentiated output of rkf45_step, plain per inner iteration (R7); f2[i][j] (stmt 32) recorded per inner iteration (R4); yv[c] (stmt 33) plain-T value view (R7), forward sweep only; HN[i][j] (stmt 33) plain per inner iteration (R7); sk[i][j] (stmt 33) recorded per inner iteration (R4); so[i][j] (stmt 36) recorded per inner iteration (R4); nq[i][j] (stmt 36) recorded per inner iteration (R4); HF[i] (stmt 38) recorded per iteration (R5); cx[i] (stmt 38) recorded per iteration (R4); line1 (stmt 39) plain control (R7), forward sweep only; q (stmt 39) plain control (R7), forward sweep only; CP[i] (stmt 39) plain per iteration (R7); CT[i] (stmt 39) plain per iteration (R7); CTT[i] (stmt 39) plain per iteration (R7); C0[i] (stmt 39) plain per iteration (R7); MB[i] (stmt 40) stored per iteration (R5, std::deque); HC[i] (stmt 41) stored per iteration (R5, std::deque); G0[i] (stmt 42) stored per iteration (R5, std::deque); GB0[i] (stmt 43) stored per iteration (R5, std::deque); GY_v[c] (stmt 44) plain-T value view (R7), forward sweep only; KB_v[c] (stmt 44) plain-T value view (R7), forward sweep only; RB[i] (stmt 44) stored per iteration (R5), value recomputed identically by hydro_rhs_adj; KB[i][c] (stmt 44) stored per iteration (R5), values recomputed identically by hydro_rhs_adj; fb[i] (stmt 45) recorded per iteration (R4); GB1[i] (stmt 45) stored per iteration (R5, std::deque); YE_v[c] (stmt 46) plain-T value view (R7), forward sweep only; DE_v[c] (stmt 46) plain-T value view (R7), forward sweep only; GB2[i] (stmt 46) stored per iteration (R5), value recomputed identically by rkf45_step_adj; YE[i][c] (stmt 46) stored per iteration (R5), values recomputed identically by rkf45_step_adj; DE[i][c] (stmt 46) stored per iteration (R5), values recomputed identically by rkf45_step_adj; EC[i][c] (stmt 46) non-differentiated output of rkf45_step, plain per iteration (R7); G1[i] (stmt 47) stored per iteration (R5, std::deque); br[i] (stmt 48) recorded per iteration (R4); YB_v[c] (stmts 51, 56) plain-T value view (R7), forward sweep only; DB_v[c] (stmts 51, 56) plain-T value view (R7), forward sweep only; SS[i][k] (stmts 49, 54) stored per Newton iteration (R5, cap nb_max); SH[i][k] (stmts 50, 55) stored per Newton iteration (R5, cap nb_max); GN[i][k] (stmts 51, 56) stored per Newton iteration (R5, cap nb_max), values recomputed identically by rkf45_step_adj; YB[i][k][c] (stmts 51, 56) stored per Newton iteration (R5, cap nb_max), values recomputed identically by rkf45_step_adj; DB[i][k][c] (stmts 51, 56) stored per Newton iteration (R5, cap nb_max), values recomputed identically by rkf45_step_adj; EB[i][k][c] (stmts 51, 56) non-differentiated output of rkf45_step, plain per Newton iteration (R7); GS[i][k] (stmts 52, 57) stored per Newton iteration (R5, cap nb_max); size (stmt 53) plain (R7), forward sweep only; SL[i][k] (stmt 53) stored per Newton iteration (R5, cap nb_max); KN[i] (stmts 53-57) recorded per iteration (R5); n (outer loop exits) recorded (R5); fl (outer loop exits: stmts 18, 25, 36, 68) recorded (R4); out[k] (stmts 70, 71) pure output slots written once per path, never read, no snapshot; ctl[k] (stmts 70, 71) non-differentiated outputs (R7), no reverse statement; no external state updated in place, no snapshot (R6)
    // ARGS: m0 private; y0 private; h0 private; rho0 private; m_end private; Mtot private; out private
    // ---- forward sweep ----
    constexpr double ME = 5.9722E27;   // Earth mass, g
    constexpr int ok = 0;              // GSL_SUCCESS
    constexpr int failure = 1;         // GSL_FAILURE
    constexpr int badfunc = 2;         // GSL_EBADFUNC
    constexpr int nb_max = 8;          // cap on the Newton iterations of the boundary solve
    constexpr double g_rel = 1e-13;    // boundary solve: |g| below this fraction of its terms' size
    // outer loop state (index i = 0 … n)
    std::deque<aad::ad<T>> M(1);
    std::deque<aad::ad<T>[3]> Y(1);
    std::deque<aad::ad<T>> H(1);
    std::deque<aad::ad<T>> RT(1);
    std::deque<aad::ad<T>> GX(1);
    std::deque<aad::ad<T>> GM(1);
    std::deque<aad::ad<T>[3]> GY(1);
    std::deque<aad::ad<T>> GR(1);
    std::deque<aad::ad<T>[3]> DY(1);
    std::deque<T> PM(1);
    std::deque<T> PP(1);
    std::deque<T> PT(1);
    std::deque<int> PH(1);
    std::deque<int> CN(1);
    // per outer iteration
    std::deque<int> RU;
    std::deque<aad::ad<T>[3]> EY;
    std::deque<aad::ad<T>[3]> ED;
    std::deque<aad::ad<T>> ET;
    std::deque<T> EH;
    std::deque<int> ES;
    std::deque<bool> eo;
    std::deque<bool> rt;
    std::deque<bool> nf;
    std::deque<bool> pc;
    std::deque<bool> dw;
    std::deque<bool> wf;
    std::deque<bool> cx;
    std::deque<bool> fb;
    std::deque<bool> br;
    std::deque<T> DM;
    std::deque<int> ND;
    std::deque<int> HF;
    // halving loop (index i, j)
    std::deque<std::deque<aad::ad<T>>> Md;
    std::deque<std::deque<aad::ad<T>[3]>> Yd;
    std::deque<std::deque<aad::ad<T>[3]>> Dd;
    std::deque<std::deque<aad::ad<T>>> Xd;
    std::deque<std::deque<aad::ad<T>>> Rd;
    std::deque<std::deque<aad::ad<T>>> GMd;
    std::deque<std::deque<aad::ad<T>[3]>> GYd;
    std::deque<std::deque<aad::ad<T>>> GRd;
    std::deque<std::deque<aad::ad<T>>> Hd;
    std::deque<std::deque<int>> Sd;
    std::deque<std::deque<int>> Nd;
    std::deque<std::deque<int>> Cd;
    std::deque<std::deque<int>> CR;
    std::deque<std::deque<T>> PMd;
    std::deque<std::deque<T>> PPd;
    std::deque<std::deque<T>> PTd;
    std::deque<std::deque<bool>> ha;
    std::deque<std::deque<bool>> rs;
    std::deque<std::deque<bool>> lo;
    std::deque<std::deque<bool>> fr;
    std::deque<std::deque<bool>> f1;
    std::deque<std::deque<bool>> f2;
    std::deque<std::deque<bool>> sk;
    std::deque<std::deque<bool>> so;
    std::deque<std::deque<bool>> nq;
    std::deque<std::deque<aad::ad<T>>> XR;
    std::deque<std::deque<aad::ad<T>[3]>> YR;
    std::deque<std::deque<aad::ad<T>>> MR;
    std::deque<std::deque<aad::ad<T>>> T0;
    std::deque<std::deque<aad::ad<T>>> RR;
    std::deque<std::deque<aad::ad<T>[3]>> K1;
    std::deque<std::deque<aad::ad<T>>> XA;
    std::deque<std::deque<aad::ad<T>[3]>> Y1;
    std::deque<std::deque<aad::ad<T>[3]>> D1;
    std::deque<std::deque<T[3]>> EE;
    std::deque<std::deque<T>> HN;
    // phase-boundary crossing (index i; Newton index k)
    std::deque<T> CP;
    std::deque<T> CT;
    std::deque<T> CTT;
    std::deque<T> C0;
    std::deque<aad::ad<T>> MB;
    std::deque<aad::ad<T>> HC;
    std::deque<aad::ad<T>> G0;
    std::deque<aad::ad<T>> GB0;
    std::deque<aad::ad<T>> RB;
    std::deque<aad::ad<T>[3]> KB;
    std::deque<aad::ad<T>> GB1;
    std::deque<aad::ad<T>> GB2;
    std::deque<aad::ad<T>[3]> YE;
    std::deque<T[3]> EC;
    std::deque<aad::ad<T>[3]> DE;
    std::deque<aad::ad<T>> G1;
    std::deque<aad::ad<T>[nb_max + 1]> SS;
    std::deque<aad::ad<T>[nb_max + 1]> SH;
    std::deque<aad::ad<T>[nb_max + 1]> GN;
    std::deque<aad::ad<T>[nb_max + 1][3]> YB;
    std::deque<T[nb_max + 1][3]> EB;
    std::deque<aad::ad<T>[nb_max + 1][3]> DB;
    std::deque<aad::ad<T>[nb_max + 1]> GS;
    std::deque<aad::ad<T>[nb_max]> SL;
    std::deque<int> KN;
    int n = 0;
    bool fl = false;
    const T hmax = T(ME) * ode_tol;
    const bool bd = (dir > 0);
    M[0] = +m0;
    for (int c = 0; c < 3; ++c) { Y[0][c] = +y0[c]; }
    H[0] = +h0;
    RT[0] = +rho0;
    GX[0] = +rho0;
    PH[0] = phase0;
    if (bd) { GM[0] = +m0; } else { GM[0] = Mtot - m0; }
    for (int c = 0; c < 3; ++c) { GY[0][c] = +y0[c]; }
    GR[0] = +rho0;
    PM[0] = GM[0].v;
    PP[0] = y0[1].v;
    PT[0] = y0[2].v;
    CN[0] = 0;
    for (int c = 0; c < 3; ++c) { DY[0][c] = T(0); }
    for (int i = 0; ; ++i) {
        if (!(M[i].v < m_end.v && (bd ? (Y[i][1].v > P_stop) : (Y[i][1].v < P_stop)))) { n = i; fl = false; break; }
        M.emplace_back();  Y.emplace_back();  H.emplace_back();  RT.emplace_back();  GX.emplace_back();
        GM.emplace_back();  GY.emplace_back();  GR.emplace_back();  DY.emplace_back();
        PM.emplace_back();  PP.emplace_back();  PT.emplace_back();  PH.emplace_back();  CN.emplace_back();
        RU.emplace_back();  EY.emplace_back();  ED.emplace_back();  ET.emplace_back();  EH.emplace_back();  ES.emplace_back();
        eo.emplace_back();  rt.emplace_back();  nf.emplace_back();  pc.emplace_back();  dw.emplace_back();  wf.emplace_back();
        cx.emplace_back();  fb.emplace_back();  br.emplace_back();  DM.emplace_back();  ND.emplace_back();  HF.emplace_back();
        Md.emplace_back(1);  Yd.emplace_back(1);  Dd.emplace_back(1);  Xd.emplace_back(1);  Rd.emplace_back(1);
        GMd.emplace_back(1);  GYd.emplace_back(1);  GRd.emplace_back(1);  Hd.emplace_back(1);
        Sd.emplace_back(1);  Nd.emplace_back(1);  Cd.emplace_back(1);  PMd.emplace_back(1);  PPd.emplace_back(1);
        PTd.emplace_back(1);  CR.emplace_back();  ha.emplace_back();  rs.emplace_back();  lo.emplace_back();
        fr.emplace_back();  f1.emplace_back();  f2.emplace_back();  sk.emplace_back();  so.emplace_back();  nq.emplace_back();
        XR.emplace_back();  YR.emplace_back();  MR.emplace_back();  T0.emplace_back();  RR.emplace_back();  K1.emplace_back();
        XA.emplace_back();  Y1.emplace_back();  D1.emplace_back();  EE.emplace_back();  HN.emplace_back();
        CP.emplace_back();  CT.emplace_back();  CTT.emplace_back();  C0.emplace_back();  MB.emplace_back();
        HC.emplace_back();  G0.emplace_back();  GB0.emplace_back();  RB.emplace_back();  KB.emplace_back();
        GB1.emplace_back();  GB2.emplace_back();  YE.emplace_back();  EC.emplace_back();  DE.emplace_back();
        G1.emplace_back();  SS.emplace_back();  SH.emplace_back();  GN.emplace_back();  YB.emplace_back();
        EB.emplace_back();  DB.emplace_back();  GS.emplace_back();  SL.emplace_back();  KN.emplace_back();
        RU[i] = (CN[i] > 0) ? 1 : 0;
        T Y_v[3];
        T DY_v[3];
        T EY_v[3];
        T ED_v[3];
        T ET_v;
        for (int c = 0; c < 3; ++c) {
            Y_v[c] = Y[i][c].v;
            DY_v[c] = DY[i][c].v;
        }
        Xd[i][0] = evolve_step(M[i].v, Y_v, H[i].v, m_end.v, DY_v, RU[i], GX[i].v, Mtot.v, ode_tol, dir, PH[i], EY_v,
                               ED_v, ET_v, EH[i], ES[i]);
        for (int c = 0; c < 3; ++c) {
            EY[i][c] = EY_v[c];
            ED[i][c] = ED_v[c];
        }
        ET[i] = ET_v;
        eo[i] = (ES[i] == ok);
        if (eo[i]) {
            Md[i][0] = +ET[i];
            Hd[i][0] = T(EH[i]);
            for (int c = 0; c < 3; ++c) {
                Yd[i][0][c] = +EY[i][c];
                Dd[i][0][c] = +ED[i][c];
            }
            Cd[i][0] = 1;
            Sd[i][0] = ES[i];
            Nd[i][0] = magrathea_find_phase(layer, Yd[i][0][1].v, Yd[i][0][2].v);
            nf[i] = (Nd[i][0] < 0);
            if (nf[i]) { n = i + 1; fl = true; break; }
            Rd[i][0] = eos_density(Yd[i][0][1].v, Yd[i][0][2].v, RT[i].v, Nd[i][0]);
            GMd[i][0] = +GM[i];
            for (int c = 0; c < 3; ++c) { GYd[i][0][c] = +GY[i][c]; }
            GRd[i][0] = +GR[i];
            PMd[i][0] = PM[i];
            PPd[i][0] = PP[i];
            PTd[i][0] = PT[i];
            pc[i] = (Nd[i][0] != PH[i]);
            if (pc[i]) { DM[i] = bd ? Md[i][0].v - GMd[i][0].v : GMd[i][0].v - Mtot.v + Md[i][0].v; }
            dw[i] = (pc[i] && DM[i] > hmax);
            if (dw[i]) {
                Hd[i].emplace_back();
                Hd[i][1] = T(DM[i]);
                for (int j = 0; ; ++j) {
                    Md[i].emplace_back();  Yd[i].emplace_back();  Dd[i].emplace_back();  Xd[i].emplace_back();
                    Rd[i].emplace_back();  GMd[i].emplace_back();  GYd[i].emplace_back();  GRd[i].emplace_back();
                    Hd[i].emplace_back();  Sd[i].emplace_back();  Nd[i].emplace_back();  Cd[i].emplace_back();
                    PMd[i].emplace_back();  PPd[i].emplace_back();  PTd[i].emplace_back();  CR[i].emplace_back();
                    ha[i].emplace_back();  rs[i].emplace_back();  lo[i].emplace_back();  fr[i].emplace_back();
                    f1[i].emplace_back();  f2[i].emplace_back();  sk[i].emplace_back();  so[i].emplace_back();
                    nq[i].emplace_back();  XR[i].emplace_back();  YR[i].emplace_back();  MR[i].emplace_back();
                    T0[i].emplace_back();  RR[i].emplace_back();  K1[i].emplace_back();  XA[i].emplace_back();
                    Y1[i].emplace_back();  D1[i].emplace_back();  EE[i].emplace_back();  HN[i].emplace_back();
                    ha[i][j] = (Hd[i][j + 1].v > hmax || Sd[i][j] == failure);
                    if (ha[i][j]) { Hd[i][j + 2] = Hd[i][j + 1] / T(2); } else { Hd[i][j + 2] = +Hd[i][j + 1]; }
                    rs[i][j] = (Nd[i][j] != PH[i] || Sd[i][j] == failure);
                    if (rs[i][j]) {
                        CR[i][j] = 0;
                        XR[i][j] = +GRd[i][j];
                        for (int c = 0; c < 3; ++c) { YR[i][j][c] = +GYd[i][j][c]; }
                        if (bd) { MR[i][j] = +GMd[i][j]; } else { MR[i][j] = Mtot - GMd[i][j]; }
                        GMd[i][j + 1] = +GMd[i][j];
                        for (int c = 0; c < 3; ++c) { GYd[i][j + 1][c] = +GYd[i][j][c]; }
                        GRd[i][j + 1] = +GRd[i][j];
                        PMd[i][j + 1] = PMd[i][j];
                        PPd[i][j + 1] = PPd[i][j];
                        PTd[i][j + 1] = PTd[i][j];
                    } else {
                        PMd[i][j + 1] = GMd[i][j].v;
                        PPd[i][j + 1] = GYd[i][j][1].v;
                        PTd[i][j + 1] = GYd[i][j][2].v;
                        if (bd) { GMd[i][j + 1] = +Md[i][j]; } else { GMd[i][j + 1] = Mtot - Md[i][j]; }
                        for (int c = 0; c < 3; ++c) { GYd[i][j + 1][c] = +Yd[i][j][c]; }
                        GRd[i][j + 1] = +Rd[i][j];
                        CR[i][j] = Cd[i][j];
                        XR[i][j] = +Xd[i][j];
                        for (int c = 0; c < 3; ++c) { YR[i][j][c] = +Yd[i][j][c]; }
                        MR[i][j] = +Md[i][j];
                    }
                    lo[i][j] = (Hd[i][j + 2].v < hmax / T(10));
                    if (lo[i][j]) { ND[i] = j + 1; wf[i] = true; break; }
                    // evolve_apply_fixed_step(m, h) with the old phase
                    T0[i][j] = +MR[i][j];
                    T YR_v[3];
                    T K1_v[3];
                    T Y1_v[3];
                    T D1_v[3];
                    for (int c = 0; c < 3; ++c) { YR_v[c] = YR[i][j][c].v; }
                    RR[i][j] = hydro_rhs(T0[i][j].v, YR_v, Mtot.v, XR[i][j].v, dir, PH[i], K1_v);
                    for (int c = 0; c < 3; ++c) { K1[i][j][c] = K1_v[c]; }
                    fr[i][j] = magrathea_finite(RR[i][j].v);
                    if (fr[i][j]) { XA[i][j] = +RR[i][j]; } else { XA[i][j] = +XR[i][j]; }
                    f1[i][j] = (magrathea_finite(RR[i][j].v) && magrathea_finite(K1[i][j][0].v)
                                && magrathea_finite(K1[i][j][1].v) && (dir > 0 || magrathea_finite(K1[i][j][2].v)));
                    if (!f1[i][j]) {
                        Sd[i][j + 1] = badfunc;
                        Xd[i][j + 1] = +XA[i][j];
                        for (int c = 0; c < 3; ++c) { Dd[i][j + 1][c] = +Dd[i][j][c]; }
                        Md[i][j + 1] = +MR[i][j];
                        for (int c = 0; c < 3; ++c) { Yd[i][j + 1][c] = +YR[i][j][c]; }
                        Cd[i][j + 1] = CR[i][j];
                    } else {
                        Xd[i][j + 1] = rkf45_step(T0[i][j].v, Hd[i][j + 2].v, YR_v, K1_v, Mtot.v, XA[i][j].v, dir, PH[i],
                                                  Y1_v, EE[i][j], D1_v);
                        for (int c = 0; c < 3; ++c) {
                            Y1[i][j][c] = Y1_v[c];
                            D1[i][j][c] = D1_v[c];
                        }
                        const T yv[3] = {Y1[i][j][0].v, Y1[i][j][1].v, Y1[i][j][2].v};
                        for (int c = 0; c < 3; ++c) { Dd[i][j + 1][c] = +D1[i][j][c]; }
                        f2[i][j] = (magrathea_finite(Y1[i][j][0].v) && magrathea_finite(Y1[i][j][1].v)
                                    && magrathea_finite(Y1[i][j][2].v) && magrathea_finite(D1[i][j][0].v)
                                    && magrathea_finite(D1[i][j][1].v) && (dir > 0 || magrathea_finite(D1[i][j][2].v)));
                        if (!f2[i][j]) {
                            Sd[i][j + 1] = badfunc;
                            Md[i][j + 1] = +MR[i][j];
                            for (int c = 0; c < 3; ++c) { Yd[i][j + 1][c] = +YR[i][j][c]; }
                            Cd[i][j + 1] = CR[i][j];
                        } else {
                            HN[i][j] = rkf45_hnew(Hd[i][j + 2].v, yv, EE[i][j], ode_tol);
                            sk[i][j] = (HN[i][j] < Hd[i][j + 2].v);
                            if (sk[i][j]) {
                                Sd[i][j + 1] = failure;
                                Md[i][j + 1] = +MR[i][j];
                                for (int c = 0; c < 3; ++c) { Yd[i][j + 1][c] = +YR[i][j][c]; }
                                Cd[i][j + 1] = CR[i][j];
                            } else {
                                Sd[i][j + 1] = ok;
                                Cd[i][j + 1] = CR[i][j] + 1;
                                Md[i][j + 1] = T0[i][j] + Hd[i][j + 2];
                                for (int c = 0; c < 3; ++c) { Yd[i][j + 1][c] = +Y1[i][j][c]; }
                            }
                        }
                    }
                    so[i][j] = (Sd[i][j + 1] == ok);
                    if (so[i][j]) {
                        Nd[i][j + 1] = magrathea_find_phase(layer, Yd[i][j + 1][1].v, Yd[i][j + 1][2].v);
                        nq[i][j] = (Nd[i][j + 1] < 0);
                        if (nq[i][j]) { ND[i] = j + 1; wf[i] = true; break; }
                        Rd[i][j + 1] = eos_density(Yd[i][j + 1][1].v, Yd[i][j + 1][2].v, Rd[i][j].v, Nd[i][j + 1]);
                    } else {
                        Nd[i][j + 1] = Nd[i][j];
                        Rd[i][j + 1] = +Rd[i][j];
                    }
                    if (!(Hd[i][j + 2].v > hmax)) { ND[i] = j + 1; wf[i] = false; break; }
                }
                if (wf[i]) { n = i + 1; fl = true; break; }
            } else {
                ND[i] = 0;
                wf[i] = false;
            }
            HF[i] = dw[i] ? ND[i] + 1 : 0;
            cx[i] = (pc[i] && Sd[i][ND[i]] == ok && Nd[i][ND[i]] != PH[i]);
            if (cx[i]) {
                // the crossing step from the last grid point, cut at the phase boundary
                const bool line1 = (T(12.8) * (GYd[i][ND[i]][1].v / T(1E10)) + T(2424)
                                    >= T(13.7) * (GYd[i][ND[i]][1].v / T(1E10)) + T(2328));
                const int q = (PH[i] > Nd[i][ND[i]]) ? PH[i] : Nd[i][ND[i]];
                CP[i] = (layer == 0) ? (line1 ? T(-12.8) : T(-13.7)) : T(1);
                CT[i] = (layer == 0) ? T(1)
                        : (q == 6)   ? T(-7E-3)
                        : (q == 5)   ? T(2.12E-4)
                        : (q == 4)   ? T(-6.05E-3)
                                     : T(-2.76E-3);
                CTT[i] = (layer != 0 && q == 5) ? T(3.49E-7) : T(0);
                C0[i] = (layer == 0) ? (line1 ? T(-2424) : T(-2328))
                        : (q == 6)   ? T(-112.5)
                        : (q == 5)   ? T(-24.3)
                        : (q == 4)   ? T(-8.69)
                                     : T(-9.45);
                if (bd) { MB[i] = +GMd[i][ND[i]]; } else { MB[i] = Mtot - GMd[i][ND[i]]; }
                HC[i] = Md[i][ND[i]] - MB[i];
                G0[i] = CP[i] * (GYd[i][ND[i]][1] / T(1E10)) + CT[i] * GYd[i][ND[i]][2]
                        + CTT[i] * GYd[i][ND[i]][2] * GYd[i][ND[i]][2] + C0[i];
                GB0[i] = +GRd[i][ND[i]];
                T GY_v[3];
                T KB_v[3];
                T YE_v[3];
                T DE_v[3];
                for (int c = 0; c < 3; ++c) { GY_v[c] = GYd[i][ND[i]][c].v; }
                RB[i] = hydro_rhs(MB[i].v, GY_v, Mtot.v, GB0[i].v, dir, PH[i], KB_v);
                for (int c = 0; c < 3; ++c) { KB[i][c] = KB_v[c]; }
                fb[i] = magrathea_finite(RB[i].v);
                if (fb[i]) { GB1[i] = +RB[i]; } else { GB1[i] = +GB0[i]; }
                GB2[i] = rkf45_step(MB[i].v, HC[i].v, GY_v, KB_v, Mtot.v, GB1[i].v, dir, PH[i], YE_v, EC[i], DE_v);
                for (int c = 0; c < 3; ++c) {
                    YE[i][c] = YE_v[c];
                    DE[i][c] = DE_v[c];
                }
                G1[i] = CP[i] * (YE[i][1] / T(1E10)) + CT[i] * YE[i][2] + CTT[i] * YE[i][2] * YE[i][2] + C0[i];
                br[i] = (magrathea_finite(G1[i].v)
                         && ((G0[i].v < T(0) && G1[i].v > T(0)) || (G0[i].v > T(0) && G1[i].v < T(0))));
                if (br[i]) {
                    T YB_v[3];
                    T DB_v[3];
                    SS[i][0] = G0[i] / (G0[i] - G1[i]);
                    SH[i][0] = SS[i][0] * HC[i];
                    GN[i][0] = rkf45_step(MB[i].v, SH[i][0].v, GY_v, KB_v, Mtot.v, GB2[i].v, dir, PH[i], YB_v, EB[i][0],
                                          DB_v);
                    for (int c = 0; c < 3; ++c) {
                        YB[i][0][c] = YB_v[c];
                        DB[i][0][c] = DB_v[c];
                    }
                    GS[i][0] = CP[i] * (YB[i][0][1] / T(1E10)) + CT[i] * YB[i][0][2]
                               + CTT[i] * YB[i][0][2] * YB[i][0][2] + C0[i];
                    KN[i] = nb_max;
                    for (int k = 0; k < nb_max; ++k) {
                        const T size = aad::abs(CP[i] * (YB[i][k][1].v / T(1E10))) + aad::abs(CT[i] * YB[i][k][2].v)
                                       + aad::abs(CTT[i] * YB[i][k][2].v * YB[i][k][2].v) + aad::abs(C0[i]);
                        if (!(aad::abs(GS[i][k].v) > T(g_rel) * size)) { KN[i] = k; break; }
                        SL[i][k] = HC[i] * (CP[i] * (DB[i][k][1] / T(1E10)) + (CT[i] + T(2) * CTT[i] * YB[i][k][2]) * DB[i][k][2]);
                        SS[i][k + 1] = aad::min(aad::max(SS[i][k] - GS[i][k] / SL[i][k], T(0)), T(1));
                        SH[i][k + 1] = SS[i][k + 1] * HC[i];
                        GN[i][k + 1] = rkf45_step(MB[i].v, SH[i][k + 1].v, GY_v, KB_v, Mtot.v, GN[i][k].v, dir, PH[i], YB_v,
                                                  EB[i][k + 1], DB_v);
                        for (int c = 0; c < 3; ++c) {
                            YB[i][k + 1][c] = YB_v[c];
                            DB[i][k + 1][c] = DB_v[c];
                        }
                        GS[i][k + 1] = CP[i] * (YB[i][k + 1][1] / T(1E10)) + CT[i] * YB[i][k + 1][2]
                                       + CTT[i] * YB[i][k + 1][2] * YB[i][k + 1][2] + C0[i];
                    }
                    M[i + 1] = MB[i] + SS[i][KN[i]] * HC[i];
                    for (int c = 0; c < 3; ++c) {
                        Y[i + 1][c] = +YB[i][KN[i]][c];
                        DY[i + 1][c] = +DB[i][KN[i]][c];
                    }
                    CN[i + 1] = 1;
                    RT[i + 1] = eos_density(Y[i + 1][1].v, Y[i + 1][2].v, Rd[i][ND[i]].v, Nd[i][ND[i]]);
                }
            }
            if (!(cx[i] && br[i])) {
                M[i + 1] = +Md[i][ND[i]];
                for (int c = 0; c < 3; ++c) {
                    Y[i + 1][c] = +Yd[i][ND[i]][c];
                    DY[i + 1][c] = +Dd[i][ND[i]][c];
                }
                CN[i + 1] = Cd[i][ND[i]];
                RT[i + 1] = +Rd[i][ND[i]];
            }
            H[i + 1] = +Hd[i][HF[i]];
            PH[i + 1] = Nd[i][ND[i]];
            // new grid point
            PM[i + 1] = GMd[i][ND[i]].v;
            PP[i + 1] = GYd[i][ND[i]][1].v;
            PT[i + 1] = GYd[i][ND[i]][2].v;
            if (bd) { GM[i + 1] = +M[i + 1]; } else { GM[i + 1] = Mtot - M[i + 1]; }
            for (int c = 0; c < 3; ++c) { GY[i + 1][c] = +Y[i + 1][c]; }
            GR[i + 1] = +RT[i + 1];
            GX[i + 1] = +RT[i + 1];
        } else {
            rt[i] = (ES[i] == badfunc && H[i].v / T(ME) > T(1E-13));
            if (!rt[i]) { n = i + 1; fl = true; break; }
            H[i + 1] = T(H[i].v / T(2));
            CN[i + 1] = 0;
            M[i + 1] = +M[i];
            for (int c = 0; c < 3; ++c) {
                Y[i + 1][c] = +Y[i][c];
                DY[i + 1][c] = +DY[i][c];
            }
            RT[i + 1] = +RT[i];
            GX[i + 1] = +Xd[i][0];
            PH[i + 1] = PH[i];
            PM[i + 1] = PM[i];
            PP[i + 1] = PP[i];
            PT[i + 1] = PT[i];
            GM[i + 1] = +GM[i];
            for (int c = 0; c < 3; ++c) { GY[i + 1][c] = +GY[i][c]; }
            GR[i + 1] = +GR[i];
        }
    }
    if (fl) {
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
    if (fl) {
        for (int k = 3; k >= 0; --k) { adj(out[k]) = T(NAN); }
    } else {
        adj(out[3]) = +Y[n][2];
        adj(out[2]) = +Y[n][1];
        adj(out[1]) = +Y[n][0];
        adj(out[0]) = +M[n];
    }
    for (int i = n - 1; i >= 0; --i) {
        if (eo[i]) {
            if (!nf[i]) {
                if (!wf[i]) {
                    adj(GX[i + 1]) = +RT[i + 1];
                    adj(GR[i + 1]) = +RT[i + 1];
                    for (int c = 2; c >= 0; --c) { adj(GY[i + 1][c]) = +Y[i + 1][c]; }
                    if (bd) { adj(GM[i + 1]) = +M[i + 1]; } else { adj(GM[i + 1]) = Mtot - M[i + 1]; }
                    adj(H[i + 1]) = +Hd[i][HF[i]];
                    if (!(cx[i] && br[i])) {
                        adj(RT[i + 1]) = +Rd[i][ND[i]];
                        for (int c = 2; c >= 0; --c) {
                            adj(DY[i + 1][c]) = +Dd[i][ND[i]][c];
                            adj(Y[i + 1][c]) = +Yd[i][ND[i]][c];
                        }
                        adj(M[i + 1]) = +Md[i][ND[i]];
                    }
                    if (cx[i]) {
                        if (br[i]) {
                            eos_density_adj(Y[i + 1][1], Y[i + 1][2], Rd[i][ND[i]], Nd[i][ND[i]], RT[i + 1]);
                            for (int c = 2; c >= 0; --c) {
                                adj(DY[i + 1][c]) = +DB[i][KN[i]][c];
                                adj(Y[i + 1][c]) = +YB[i][KN[i]][c];
                            }
                            adj(M[i + 1]) = MB[i] + SS[i][KN[i]] * HC[i];
                            for (int k = KN[i] - 1; k >= 0; --k) {
                                adj(GS[i][k + 1]) = CP[i] * (YB[i][k + 1][1] / T(1E10)) + CT[i] * YB[i][k + 1][2]
                                                    + CTT[i] * YB[i][k + 1][2] * YB[i][k + 1][2] + C0[i];
                                rkf45_step_adj(MB[i], SH[i][k + 1], GYd[i][ND[i]], KB[i], Mtot, GN[i][k], dir, PH[i],
                                               YB[i][k + 1], EB[i][k + 1], DB[i][k + 1], GN[i][k + 1]);
                                adj(SH[i][k + 1]) = SS[i][k + 1] * HC[i];
                                adj(SS[i][k + 1]) = aad::min(aad::max(SS[i][k] - GS[i][k] / SL[i][k], T(0)), T(1));
                                adj(SL[i][k]) = HC[i] * (CP[i] * (DB[i][k][1] / T(1E10)) + (CT[i] + T(2) * CTT[i] * YB[i][k][2]) * DB[i][k][2]);
                            }
                            adj(GS[i][0]) = CP[i] * (YB[i][0][1] / T(1E10)) + CT[i] * YB[i][0][2]
                                            + CTT[i] * YB[i][0][2] * YB[i][0][2] + C0[i];
                            rkf45_step_adj(MB[i], SH[i][0], GYd[i][ND[i]], KB[i], Mtot, GB2[i], dir, PH[i], YB[i][0],
                                           EB[i][0], DB[i][0], GN[i][0]);
                            adj(SH[i][0]) = SS[i][0] * HC[i];
                            adj(SS[i][0]) = G0[i] / (G0[i] - G1[i]);
                        }
                        adj(G1[i]) = CP[i] * (YE[i][1] / T(1E10)) + CT[i] * YE[i][2] + CTT[i] * YE[i][2] * YE[i][2] + C0[i];
                        rkf45_step_adj(MB[i], HC[i], GYd[i][ND[i]], KB[i], Mtot, GB1[i], dir, PH[i], YE[i], EC[i], DE[i],
                                       GB2[i]);
                        if (fb[i]) { adj(GB1[i]) = +RB[i]; } else { adj(GB1[i]) = +GB0[i]; }
                        hydro_rhs_adj(MB[i], GYd[i][ND[i]], Mtot, GB0[i], dir, PH[i], KB[i], RB[i]);
                        adj(GB0[i]) = +GRd[i][ND[i]];
                        adj(G0[i]) = CP[i] * (GYd[i][ND[i]][1] / T(1E10)) + CT[i] * GYd[i][ND[i]][2]
                                     + CTT[i] * GYd[i][ND[i]][2] * GYd[i][ND[i]][2] + C0[i];
                        adj(HC[i]) = Md[i][ND[i]] - MB[i];
                        if (bd) { adj(MB[i]) = +GMd[i][ND[i]]; } else { adj(MB[i]) = Mtot - GMd[i][ND[i]]; }
                    }
                }
                if (dw[i]) {
                    for (int j = ND[i] - 1; j >= 0; --j) {
                        if (!lo[i][j]) {
                            if (so[i][j]) {
                                if (!nq[i][j]) {
                                    eos_density_adj(Yd[i][j + 1][1], Yd[i][j + 1][2], Rd[i][j], Nd[i][j + 1], Rd[i][j + 1]);
                                }
                            } else {
                                adj(Rd[i][j + 1]) = +Rd[i][j];
                            }
                            if (!f1[i][j]) {
                                for (int c = 2; c >= 0; --c) { adj(Yd[i][j + 1][c]) = +YR[i][j][c]; }
                                adj(Md[i][j + 1]) = +MR[i][j];
                                for (int c = 2; c >= 0; --c) { adj(Dd[i][j + 1][c]) = +Dd[i][j][c]; }
                                adj(Xd[i][j + 1]) = +XA[i][j];
                            } else {
                                if (!f2[i][j]) {
                                    for (int c = 2; c >= 0; --c) { adj(Yd[i][j + 1][c]) = +YR[i][j][c]; }
                                    adj(Md[i][j + 1]) = +MR[i][j];
                                } else {
                                    if (sk[i][j]) {
                                        for (int c = 2; c >= 0; --c) { adj(Yd[i][j + 1][c]) = +YR[i][j][c]; }
                                        adj(Md[i][j + 1]) = +MR[i][j];
                                    } else {
                                        for (int c = 2; c >= 0; --c) { adj(Yd[i][j + 1][c]) = +Y1[i][j][c]; }
                                        adj(Md[i][j + 1]) = T0[i][j] + Hd[i][j + 2];
                                    }
                                }
                                for (int c = 2; c >= 0; --c) { adj(Dd[i][j + 1][c]) = +D1[i][j][c]; }
                                rkf45_step_adj(T0[i][j], Hd[i][j + 2], YR[i][j], K1[i][j], Mtot, XA[i][j], dir, PH[i],
                                               Y1[i][j], EE[i][j], D1[i][j], Xd[i][j + 1]);
                            }
                            if (fr[i][j]) { adj(XA[i][j]) = +RR[i][j]; } else { adj(XA[i][j]) = +XR[i][j]; }
                            hydro_rhs_adj(T0[i][j], YR[i][j], Mtot, XR[i][j], dir, PH[i], K1[i][j], RR[i][j]);
                            adj(T0[i][j]) = +MR[i][j];
                        }
                        if (rs[i][j]) {
                            adj(GRd[i][j + 1]) = +GRd[i][j];
                            for (int c = 2; c >= 0; --c) { adj(GYd[i][j + 1][c]) = +GYd[i][j][c]; }
                            adj(GMd[i][j + 1]) = +GMd[i][j];
                            if (bd) { adj(MR[i][j]) = +GMd[i][j]; } else { adj(MR[i][j]) = Mtot - GMd[i][j]; }
                            for (int c = 2; c >= 0; --c) { adj(YR[i][j][c]) = +GYd[i][j][c]; }
                            adj(XR[i][j]) = +GRd[i][j];
                        } else {
                            adj(MR[i][j]) = +Md[i][j];
                            for (int c = 2; c >= 0; --c) { adj(YR[i][j][c]) = +Yd[i][j][c]; }
                            adj(XR[i][j]) = +Xd[i][j];
                            adj(GRd[i][j + 1]) = +Rd[i][j];
                            for (int c = 2; c >= 0; --c) { adj(GYd[i][j + 1][c]) = +Yd[i][j][c]; }
                            if (bd) { adj(GMd[i][j + 1]) = +Md[i][j]; } else { adj(GMd[i][j + 1]) = Mtot - Md[i][j]; }
                        }
                        if (ha[i][j]) { adj(Hd[i][j + 2]) = Hd[i][j + 1] / T(2); } else { adj(Hd[i][j + 2]) = +Hd[i][j + 1]; }
                    }
                    adj(Hd[i][1]) = T(DM[i]);
                }
                adj(GRd[i][0]) = +GR[i];
                for (int c = 2; c >= 0; --c) { adj(GYd[i][0][c]) = +GY[i][c]; }
                adj(GMd[i][0]) = +GM[i];
                eos_density_adj(Yd[i][0][1], Yd[i][0][2], RT[i], Nd[i][0], Rd[i][0]);
            }
            for (int c = 2; c >= 0; --c) {
                adj(Dd[i][0][c]) = +ED[i][c];
                adj(Yd[i][0][c]) = +EY[i][c];
            }
            adj(Hd[i][0]) = T(EH[i]);
            adj(Md[i][0]) = +ET[i];
        } else {
            if (rt[i]) {
                adj(GR[i + 1]) = +GR[i];
                for (int c = 2; c >= 0; --c) { adj(GY[i + 1][c]) = +GY[i][c]; }
                adj(GM[i + 1]) = +GM[i];
                adj(GX[i + 1]) = +Xd[i][0];
                adj(RT[i + 1]) = +RT[i];
                for (int c = 2; c >= 0; --c) {
                    adj(DY[i + 1][c]) = +DY[i][c];
                    adj(Y[i + 1][c]) = +Y[i][c];
                }
                adj(M[i + 1]) = +M[i];
                adj(H[i + 1]) = T(H[i].v / T(2));
            }
        }
        evolve_step_adj(M[i], Y[i], H[i], m_end, DY[i], RU[i], GX[i], Mtot, ode_tol, dir, PH[i], EY[i], ED[i], ET[i],
                        EH[i], ES[i], Xd[i][0]);
    }
    for (int c = 2; c >= 0; --c) { adj(DY[0][c]) = T(0); }
    adj(GR[0]) = +rho0;
    for (int c = 2; c >= 0; --c) { adj(GY[0][c]) = +y0[c]; }
    if (bd) { adj(GM[0]) = +m0; } else { adj(GM[0]) = Mtot - m0; }
    adj(GX[0]) = +rho0;
    adj(RT[0]) = +rho0;
    adj(H[0]) = +h0;
    for (int c = 2; c >= 0; --c) { adj(Y[0][c]) = +y0[c]; }
    adj(M[0]) = +m0;
}
