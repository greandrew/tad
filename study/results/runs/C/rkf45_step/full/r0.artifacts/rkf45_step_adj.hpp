// src/adjoint/rkf45_step_adj.hpp — adjoint of src/forward/tierC/rkf45_step.hpp::rkf45_step (derived via derive-adjoint).
// t, h, y[0..2], k1[0..2], Mtot and rho_guess are differentiated; dir and phase are R7 control integers in the same
// positions. y and k1 are pure-input arrays (never assigned); y1 and dydt_out are arrays of pure output slots (DESIGN
// §4), each written once; y1 is read afterwards as the input of the end-point call. err is the non-differentiated
// output (§4, R7): T (&err)[3], assigned from .v in the forward sweep, no reverse statement. The tableau is R7
// (constexpr double, the forward's). The density guess g is the SSA chain g1 (the forward's copy of rho_guess, +x)
// and g2 ... g7 after the six calls it is threaded through; each finiteness test is recorded once in f2 ... f7 (R4)
// and both arms are value copies (+x). The stage arguments t + a_j h are the SSA locals t2 ... t7 (hydro_rhs_adj
// takes its mass coordinate by reference). Each stage is the composite hydro_rhs on values (§4): its array argument
// and array output go through plain-T value views yt<j>_v, k<j>_v (y1_v, d_v for the end point; R7, forward sweep
// only, gmm_loglik precedent), and the call's outputs are the value assignments k<j>[i] = k<j>_v[i] (dydt_out[i] =
// d_v[i]), which together with the call are the forward half of the composite call; hydro_rhs_adj on the ad<T>
// objects is their mirror. The per-component loops are fixed (trip count 3) over independent elements.
#pragma once
#include <aad/aad.hpp>
#include "src/forward/tierC/hydro_rhs.hpp"
#include "src/forward/tierC/magrathea_params.hpp"
#include "src/adjoint/hydro_rhs_adj.hpp"

template <class T>
AAD_HD void rkf45_step_adj(aad::ad<T>& t, aad::ad<T>& h, aad::ad<T> (&y)[3], aad::ad<T> (&k1)[3], aad::ad<T>& Mtot,
                           aad::ad<T>& rho_guess, int dir, int phase, aad::ad<T> (&y1)[3], T (&err)[3],
                           aad::ad<T> (&dydt_out)[3], aad::ad<T>& out) {
    // TBR: ah0 ... ec6 R7 tableau constants; g1 (stmt 1) live; yt2[i] (stmt 2) live; t2 (stmt 3) live; yt2_v[i], k2_v[i] (stmt 4) R7 value views, read in the forward sweep only; rho2, k2[i] (stmt 4) live; f2 (stmt 5) recorded once from rho2.v, live (R4); g2 (stmt 5) live; yt3[i] (stmt 6) live; t3 (stmt 7) live; yt3_v[i], k3_v[i] (stmt 8) R7 value views, read in the forward sweep only; rho3, k3[i] (stmt 8) live; f3 (stmt 9) recorded once from rho3.v, live (R4); g3 (stmt 9) live; yt4[i] (stmt 10) live; t4 (stmt 11) live; yt4_v[i], k4_v[i] (stmt 12) R7 value views, read in the forward sweep only; rho4, k4[i] (stmt 12) live; f4 (stmt 13) recorded once from rho4.v, live (R4); g4 (stmt 13) live; yt5[i] (stmt 14) live; t5 (stmt 15) live; yt5_v[i], k5_v[i] (stmt 16) R7 value views, read in the forward sweep only; rho5, k5[i] (stmt 16) live; f5 (stmt 17) recorded once from rho5.v, live (R4); g5 (stmt 17) live; yt6[i] (stmt 18) live; t6 (stmt 19) live; yt6_v[i], k6_v[i] (stmt 20) R7 value views, read in the forward sweep only; rho6, k6[i] (stmt 20) live; f6 (stmt 21) recorded once from rho6.v, live (R4); g6 (stmt 21) live; y1[i] (stmt 22) output slots, written once, read by stmt 24, live; t7 (stmt 23) live; y1_v[i], d_v[i] (stmt 24) R7 value views, read in the forward sweep only; rho7 (stmt 24) live; dydt_out[i] (stmt 24) output slots, written once, never read; f7 (stmt 25) recorded once from rho7.v, live (R4); g7 (stmt 25) live; err[i] (stmt 26) R7 output from .v, no reverse statement; no external state written, no snapshot
    // ARGS: t private; h private; y private; k1 private; Mtot private; rho_guess private; y1 private; dydt_out private
    // ---- forward sweep ----
    constexpr double ah0 = 1.0 / 4.0, ah1 = 3.0 / 8.0, ah2 = 12.0 / 13.0, ah3 = 1.0, ah4 = 1.0 / 2.0;
    constexpr double b3_0 = 3.0 / 32.0, b3_1 = 9.0 / 32.0;
    constexpr double b4_0 = 1932.0 / 2197.0, b4_1 = -7200.0 / 2197.0, b4_2 = 7296.0 / 2197.0;
    constexpr double b5_0 = 8341.0 / 4104.0, b5_1 = -32832.0 / 4104.0, b5_2 = 29440.0 / 4104.0;
    constexpr double b5_3 = -845.0 / 4104.0;
    constexpr double b6_0 = -6080.0 / 20520.0, b6_1 = 41040.0 / 20520.0, b6_2 = -28352.0 / 20520.0;
    constexpr double b6_3 = 9295.0 / 20520.0, b6_4 = -5643.0 / 20520.0;
    constexpr double c1 = 902880.0 / 7618050.0, c3 = 3953664.0 / 7618050.0, c4 = 3855735.0 / 7618050.0;
    constexpr double c5 = -1371249.0 / 7618050.0, c6 = 277020.0 / 7618050.0;
    constexpr double ec1 = 1.0 / 360.0, ec3 = -128.0 / 4275.0, ec4 = -2197.0 / 75240.0, ec5 = 1.0 / 50.0;
    constexpr double ec6 = 2.0 / 55.0;
    aad::ad<T> g1 = +rho_guess;
    aad::ad<T> yt2[3];
    for (int i = 0; i < 3; ++i) { yt2[i] = y[i] + T(ah0) * h * k1[i]; }
    aad::ad<T> t2 = t + T(ah0) * h;
    T yt2_v[3];
    for (int i = 0; i < 3; ++i) { yt2_v[i] = yt2[i].v; }
    T k2_v[3];
    aad::ad<T> k2[3];
    aad::ad<T> rho2 = hydro_rhs(t2.v, yt2_v, Mtot.v, g1.v, dir, phase, k2_v);
    for (int i = 0; i < 3; ++i) { k2[i] = k2_v[i]; }
    const bool f2 = magrathea_finite(rho2.v);
    aad::ad<T> g2;
    if (f2) { g2 = +rho2; } else { g2 = +g1; }
    aad::ad<T> yt3[3];
    for (int i = 0; i < 3; ++i) { yt3[i] = y[i] + h * (T(b3_0) * k1[i] + T(b3_1) * k2[i]); }
    aad::ad<T> t3 = t + T(ah1) * h;
    T yt3_v[3];
    for (int i = 0; i < 3; ++i) { yt3_v[i] = yt3[i].v; }
    T k3_v[3];
    aad::ad<T> k3[3];
    aad::ad<T> rho3 = hydro_rhs(t3.v, yt3_v, Mtot.v, g2.v, dir, phase, k3_v);
    for (int i = 0; i < 3; ++i) { k3[i] = k3_v[i]; }
    const bool f3 = magrathea_finite(rho3.v);
    aad::ad<T> g3;
    if (f3) { g3 = +rho3; } else { g3 = +g2; }
    aad::ad<T> yt4[3];
    for (int i = 0; i < 3; ++i) { yt4[i] = y[i] + h * (T(b4_0) * k1[i] + T(b4_1) * k2[i] + T(b4_2) * k3[i]); }
    aad::ad<T> t4 = t + T(ah2) * h;
    T yt4_v[3];
    for (int i = 0; i < 3; ++i) { yt4_v[i] = yt4[i].v; }
    T k4_v[3];
    aad::ad<T> k4[3];
    aad::ad<T> rho4 = hydro_rhs(t4.v, yt4_v, Mtot.v, g3.v, dir, phase, k4_v);
    for (int i = 0; i < 3; ++i) { k4[i] = k4_v[i]; }
    const bool f4 = magrathea_finite(rho4.v);
    aad::ad<T> g4;
    if (f4) { g4 = +rho4; } else { g4 = +g3; }
    aad::ad<T> yt5[3];
    for (int i = 0; i < 3; ++i) {
        yt5[i] = y[i] + h * (T(b5_0) * k1[i] + T(b5_1) * k2[i] + T(b5_2) * k3[i] + T(b5_3) * k4[i]);
    }
    aad::ad<T> t5 = t + T(ah3) * h;
    T yt5_v[3];
    for (int i = 0; i < 3; ++i) { yt5_v[i] = yt5[i].v; }
    T k5_v[3];
    aad::ad<T> k5[3];
    aad::ad<T> rho5 = hydro_rhs(t5.v, yt5_v, Mtot.v, g4.v, dir, phase, k5_v);
    for (int i = 0; i < 3; ++i) { k5[i] = k5_v[i]; }
    const bool f5 = magrathea_finite(rho5.v);
    aad::ad<T> g5;
    if (f5) { g5 = +rho5; } else { g5 = +g4; }
    aad::ad<T> yt6[3];
    for (int i = 0; i < 3; ++i) {
        yt6[i] = y[i] + h * (T(b6_0) * k1[i] + T(b6_1) * k2[i] + T(b6_2) * k3[i] + T(b6_3) * k4[i]
                             + T(b6_4) * k5[i]);
    }
    aad::ad<T> t6 = t + T(ah4) * h;
    T yt6_v[3];
    for (int i = 0; i < 3; ++i) { yt6_v[i] = yt6[i].v; }
    T k6_v[3];
    aad::ad<T> k6[3];
    aad::ad<T> rho6 = hydro_rhs(t6.v, yt6_v, Mtot.v, g5.v, dir, phase, k6_v);
    for (int i = 0; i < 3; ++i) { k6[i] = k6_v[i]; }
    const bool f6 = magrathea_finite(rho6.v);
    aad::ad<T> g6;
    if (f6) { g6 = +rho6; } else { g6 = +g5; }
    for (int i = 0; i < 3; ++i) {
        y1[i] = y[i] + h * (T(c1) * k1[i] + T(c3) * k3[i] + T(c4) * k4[i] + T(c5) * k5[i] + T(c6) * k6[i]);
    }
    aad::ad<T> t7 = t + h;
    T y1_v[3];
    for (int i = 0; i < 3; ++i) { y1_v[i] = y1[i].v; }
    T d_v[3];
    aad::ad<T> rho7 = hydro_rhs(t7.v, y1_v, Mtot.v, g6.v, dir, phase, d_v);
    for (int i = 0; i < 3; ++i) { dydt_out[i] = d_v[i]; }
    const bool f7 = magrathea_finite(rho7.v);
    aad::ad<T> g7;
    if (f7) { g7 = +rho7; } else { g7 = +g6; }
    for (int i = 0; i < 3; ++i) {
        err[i] = h.v * (T(ec1) * k1[i].v + T(ec3) * k3[i].v + T(ec4) * k4[i].v + T(ec5) * k5[i].v + T(ec6) * k6[i].v);
    }
    out = +g7;
    // ---- reverse sweep ----
    adj(out) = +g7;
    if (f7) { adj(g7) = +rho7; } else { adj(g7) = +g6; }
    hydro_rhs_adj(t7, y1, Mtot, g6, dir, phase, dydt_out, rho7);
    adj(t7) = t + h;
    for (int i = 2; i >= 0; --i) {
        adj(y1[i]) = y[i] + h * (T(c1) * k1[i] + T(c3) * k3[i] + T(c4) * k4[i] + T(c5) * k5[i] + T(c6) * k6[i]);
    }
    if (f6) { adj(g6) = +rho6; } else { adj(g6) = +g5; }
    hydro_rhs_adj(t6, yt6, Mtot, g5, dir, phase, k6, rho6);
    adj(t6) = t + T(ah4) * h;
    for (int i = 2; i >= 0; --i) {
        adj(yt6[i]) = y[i] + h * (T(b6_0) * k1[i] + T(b6_1) * k2[i] + T(b6_2) * k3[i] + T(b6_3) * k4[i]
                                  + T(b6_4) * k5[i]);
    }
    if (f5) { adj(g5) = +rho5; } else { adj(g5) = +g4; }
    hydro_rhs_adj(t5, yt5, Mtot, g4, dir, phase, k5, rho5);
    adj(t5) = t + T(ah3) * h;
    for (int i = 2; i >= 0; --i) {
        adj(yt5[i]) = y[i] + h * (T(b5_0) * k1[i] + T(b5_1) * k2[i] + T(b5_2) * k3[i] + T(b5_3) * k4[i]);
    }
    if (f4) { adj(g4) = +rho4; } else { adj(g4) = +g3; }
    hydro_rhs_adj(t4, yt4, Mtot, g3, dir, phase, k4, rho4);
    adj(t4) = t + T(ah2) * h;
    for (int i = 2; i >= 0; --i) { adj(yt4[i]) = y[i] + h * (T(b4_0) * k1[i] + T(b4_1) * k2[i] + T(b4_2) * k3[i]); }
    if (f3) { adj(g3) = +rho3; } else { adj(g3) = +g2; }
    hydro_rhs_adj(t3, yt3, Mtot, g2, dir, phase, k3, rho3);
    adj(t3) = t + T(ah1) * h;
    for (int i = 2; i >= 0; --i) { adj(yt3[i]) = y[i] + h * (T(b3_0) * k1[i] + T(b3_1) * k2[i]); }
    if (f2) { adj(g2) = +rho2; } else { adj(g2) = +g1; }
    hydro_rhs_adj(t2, yt2, Mtot, g1, dir, phase, k2, rho2);
    adj(t2) = t + T(ah0) * h;
    for (int i = 2; i >= 0; --i) { adj(yt2[i]) = y[i] + T(ah0) * h * k1[i]; }
    adj(g1) = +rho_guess;
}
