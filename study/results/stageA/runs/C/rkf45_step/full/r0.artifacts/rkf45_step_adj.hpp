// src/adjoint/rkf45_step_adj.hpp — adjoint of src/forward/tierC/rkf45_step.hpp::rkf45_step (derived via derive-adjoint).
// t, h, y[0..2], k1[0..2], Mtot and rho_guess are differentiated inputs (y and k1 pure-input arrays, never assigned); dir
// and phase are R7 control integers in the same positions. y1[0..2] and dydt_out[0..2] are pure output slots (§4 array
// parameters), each written once and never updated; y1 is read afterwards as the input of the stage-7 call. err[0..2] is
// the non-differentiated output (§4, R7): plain T&, computed from .v, no reverse statement. The returned density is the
// trailing output out, a value copy of the last guess (R8).
// SSA renaming of the density guess g: g0 = rho_guess, g<k> = the guess after stage k (k = 2..7); each
// `if (magrathea_finite(rho<k>)) g = rho<k>;` is recorded in b<k> (R4) with both arms assigning g<k> (else: value copy).
// The stage times t + a h are the SSA locals ts2..ts7. Composite calls (§4): hydro_rhs on values in the forward sweep,
// hydro_rhs_adj on the ad<T> objects at the mirrored position. hydro_rhs takes arrays, so its array arguments are
// plain-T value views (R7, forward sweep only, no mirror; gmm_loglik precedent): the input views yt<k>_v / y1_v, and the
// output views k<k>_v / dydt_v whose values are assigned to the ad<T> output slots k<k>[i] / dydt_out[i] — the array
// counterpart of `ad<T> u = g(...)`; hydro_rhs_adj consumes those slots' adjoints and recomputes their values.
// The tableau constants are the forward's constexpr doubles, used as T(...) (R7).
#pragma once
#include <aad/aad.hpp>
#include "src/forward/tierC/hydro_rhs.hpp"
#include "src/forward/tierC/magrathea_params.hpp"
#include "src/adjoint/hydro_rhs_adj.hpp"

template <class T>
AAD_HD void rkf45_step_adj(aad::ad<T>& t, aad::ad<T>& h, aad::ad<T> (&y)[3], aad::ad<T> (&k1)[3], aad::ad<T>& Mtot,
                           aad::ad<T>& rho_guess, int dir, int phase, aad::ad<T> (&y1)[3], T (&err)[3],
                           aad::ad<T> (&dydt_out)[3], aad::ad<T>& out) {
    // TBR: g0 (stmt 1) live; yt2[i] (stmt 2) live per element; ts2 (stmt 3) live; yt2_v[i], k2_v[i] plain-T value views (R7), forward sweep only; k2[i], rho2 (stmt 4) live, values recomputed identically by hydro_rhs_adj; b2 (stmt 5) recorded once (R4); g2 (stmt 5) live; yt3[i] (stmt 6) live per element; ts3 (stmt 7) live; yt3_v[i], k3_v[i] plain-T value views (R7), forward sweep only; k3[i], rho3 (stmt 8) live; b3 (stmt 9) recorded once (R4); g3 (stmt 9) live; yt4[i] (stmt 10) live per element; ts4 (stmt 11) live; yt4_v[i], k4_v[i] plain-T value views (R7), forward sweep only; k4[i], rho4 (stmt 12) live; b4 (stmt 13) recorded once (R4); g4 (stmt 13) live; yt5[i] (stmt 14) live per element; ts5 (stmt 15) live; yt5_v[i], k5_v[i] plain-T value views (R7), forward sweep only; k5[i], rho5 (stmt 16) live; b5 (stmt 17) recorded once (R4); g5 (stmt 17) live; yt6[i] (stmt 18) live per element; ts6 (stmt 19) live; yt6_v[i], k6_v[i] plain-T value views (R7), forward sweep only; k6[i], rho6 (stmt 20) live; b6 (stmt 21) recorded once (R4); g6 (stmt 21) live; y1[i] pure output slots (stmt 22), written once, read by stmt 24, never updated, no snapshot; ts7 (stmt 23) live; y1_v[i], dydt_v[i] plain-T value views (R7), forward sweep only; dydt_out[i] pure output slots, rho7 (stmt 24) written once; b7 (stmt 25) recorded once (R4); g7 (stmt 25) live; err[i] non-differentiated output (stmt 26, R7), no reverse statement; no external state updated, no snapshot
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
    aad::ad<T> yt2[3];
    aad::ad<T> yt3[3];
    aad::ad<T> yt4[3];
    aad::ad<T> yt5[3];
    aad::ad<T> yt6[3];
    aad::ad<T> k2[3];
    aad::ad<T> k3[3];
    aad::ad<T> k4[3];
    aad::ad<T> k5[3];
    aad::ad<T> k6[3];
    T yt2_v[3];
    T yt3_v[3];
    T yt4_v[3];
    T yt5_v[3];
    T yt6_v[3];
    T y1_v[3];
    T k2_v[3];
    T k3_v[3];
    T k4_v[3];
    T k5_v[3];
    T k6_v[3];
    T dydt_v[3];
    aad::ad<T> g2;
    aad::ad<T> g3;
    aad::ad<T> g4;
    aad::ad<T> g5;
    aad::ad<T> g6;
    aad::ad<T> g7;
    aad::ad<T> g0 = +rho_guess;
    for (int i = 0; i < 3; ++i) { yt2[i] = y[i] + T(ah0) * h * k1[i]; }
    aad::ad<T> ts2 = t + T(ah0) * h;
    for (int i = 0; i < 3; ++i) { yt2_v[i] = yt2[i].v; }
    aad::ad<T> rho2 = hydro_rhs(ts2.v, yt2_v, Mtot.v, g0.v, dir, phase, k2_v);
    for (int i = 0; i < 3; ++i) { k2[i] = k2_v[i]; }
    const bool b2 = magrathea_finite(rho2.v);
    if (b2) { g2 = +rho2; } else { g2 = +g0; }
    for (int i = 0; i < 3; ++i) { yt3[i] = y[i] + h * (T(b3_0) * k1[i] + T(b3_1) * k2[i]); }
    aad::ad<T> ts3 = t + T(ah1) * h;
    for (int i = 0; i < 3; ++i) { yt3_v[i] = yt3[i].v; }
    aad::ad<T> rho3 = hydro_rhs(ts3.v, yt3_v, Mtot.v, g2.v, dir, phase, k3_v);
    for (int i = 0; i < 3; ++i) { k3[i] = k3_v[i]; }
    const bool b3 = magrathea_finite(rho3.v);
    if (b3) { g3 = +rho3; } else { g3 = +g2; }
    for (int i = 0; i < 3; ++i) { yt4[i] = y[i] + h * (T(b4_0) * k1[i] + T(b4_1) * k2[i] + T(b4_2) * k3[i]); }
    aad::ad<T> ts4 = t + T(ah2) * h;
    for (int i = 0; i < 3; ++i) { yt4_v[i] = yt4[i].v; }
    aad::ad<T> rho4 = hydro_rhs(ts4.v, yt4_v, Mtot.v, g3.v, dir, phase, k4_v);
    for (int i = 0; i < 3; ++i) { k4[i] = k4_v[i]; }
    const bool b4 = magrathea_finite(rho4.v);
    if (b4) { g4 = +rho4; } else { g4 = +g3; }
    for (int i = 0; i < 3; ++i) {
        yt5[i] = y[i] + h * (T(b5_0) * k1[i] + T(b5_1) * k2[i] + T(b5_2) * k3[i] + T(b5_3) * k4[i]);
    }
    aad::ad<T> ts5 = t + T(ah3) * h;
    for (int i = 0; i < 3; ++i) { yt5_v[i] = yt5[i].v; }
    aad::ad<T> rho5 = hydro_rhs(ts5.v, yt5_v, Mtot.v, g4.v, dir, phase, k5_v);
    for (int i = 0; i < 3; ++i) { k5[i] = k5_v[i]; }
    const bool b5 = magrathea_finite(rho5.v);
    if (b5) { g5 = +rho5; } else { g5 = +g4; }
    for (int i = 0; i < 3; ++i) {
        yt6[i] = y[i] + h * (T(b6_0) * k1[i] + T(b6_1) * k2[i] + T(b6_2) * k3[i] + T(b6_3) * k4[i]
                             + T(b6_4) * k5[i]);
    }
    aad::ad<T> ts6 = t + T(ah4) * h;
    for (int i = 0; i < 3; ++i) { yt6_v[i] = yt6[i].v; }
    aad::ad<T> rho6 = hydro_rhs(ts6.v, yt6_v, Mtot.v, g5.v, dir, phase, k6_v);
    for (int i = 0; i < 3; ++i) { k6[i] = k6_v[i]; }
    const bool b6 = magrathea_finite(rho6.v);
    if (b6) { g6 = +rho6; } else { g6 = +g5; }
    for (int i = 0; i < 3; ++i) {
        y1[i] = y[i] + h * (T(c1) * k1[i] + T(c3) * k3[i] + T(c4) * k4[i] + T(c5) * k5[i] + T(c6) * k6[i]);
    }
    aad::ad<T> ts7 = t + h;
    for (int i = 0; i < 3; ++i) { y1_v[i] = y1[i].v; }
    aad::ad<T> rho7 = hydro_rhs(ts7.v, y1_v, Mtot.v, g6.v, dir, phase, dydt_v);
    for (int i = 0; i < 3; ++i) { dydt_out[i] = dydt_v[i]; }
    const bool b7 = magrathea_finite(rho7.v);
    if (b7) { g7 = +rho7; } else { g7 = +g6; }
    for (int i = 0; i < 3; ++i) {
        err[i] = h.v * (T(ec1) * k1[i].v + T(ec3) * k3[i].v + T(ec4) * k4[i].v + T(ec5) * k5[i].v + T(ec6) * k6[i].v);
    }
    out = +g7;
    // ---- reverse sweep ----
    adj(out) = +g7;
    if (b7) { adj(g7) = +rho7; } else { adj(g7) = +g6; }
    hydro_rhs_adj(ts7, y1, Mtot, g6, dir, phase, dydt_out, rho7);
    adj(ts7) = t + h;
    for (int i = 2; i >= 0; --i) {
        adj(y1[i]) = y[i] + h * (T(c1) * k1[i] + T(c3) * k3[i] + T(c4) * k4[i] + T(c5) * k5[i] + T(c6) * k6[i]);
    }
    if (b6) { adj(g6) = +rho6; } else { adj(g6) = +g5; }
    hydro_rhs_adj(ts6, yt6, Mtot, g5, dir, phase, k6, rho6);
    adj(ts6) = t + T(ah4) * h;
    for (int i = 2; i >= 0; --i) {
        adj(yt6[i]) = y[i] + h * (T(b6_0) * k1[i] + T(b6_1) * k2[i] + T(b6_2) * k3[i] + T(b6_3) * k4[i]
                                  + T(b6_4) * k5[i]);
    }
    if (b5) { adj(g5) = +rho5; } else { adj(g5) = +g4; }
    hydro_rhs_adj(ts5, yt5, Mtot, g4, dir, phase, k5, rho5);
    adj(ts5) = t + T(ah3) * h;
    for (int i = 2; i >= 0; --i) {
        adj(yt5[i]) = y[i] + h * (T(b5_0) * k1[i] + T(b5_1) * k2[i] + T(b5_2) * k3[i] + T(b5_3) * k4[i]);
    }
    if (b4) { adj(g4) = +rho4; } else { adj(g4) = +g3; }
    hydro_rhs_adj(ts4, yt4, Mtot, g3, dir, phase, k4, rho4);
    adj(ts4) = t + T(ah2) * h;
    for (int i = 2; i >= 0; --i) { adj(yt4[i]) = y[i] + h * (T(b4_0) * k1[i] + T(b4_1) * k2[i] + T(b4_2) * k3[i]); }
    if (b3) { adj(g3) = +rho3; } else { adj(g3) = +g2; }
    hydro_rhs_adj(ts3, yt3, Mtot, g2, dir, phase, k3, rho3);
    adj(ts3) = t + T(ah1) * h;
    for (int i = 2; i >= 0; --i) { adj(yt3[i]) = y[i] + h * (T(b3_0) * k1[i] + T(b3_1) * k2[i]); }
    if (b2) { adj(g2) = +rho2; } else { adj(g2) = +g0; }
    hydro_rhs_adj(ts2, yt2, Mtot, g0, dir, phase, k2, rho2);
    adj(ts2) = t + T(ah0) * h;
    for (int i = 2; i >= 0; --i) { adj(yt2[i]) = y[i] + T(ah0) * h * k1[i]; }
    adj(g0) = +rho_guess;
}
