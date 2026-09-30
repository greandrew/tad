// src/adjoint/rkf45_step_adj.hpp — adjoint of src/forward/tierC/rkf45_step.hpp::rkf45_step (derived via derive-adjoint).
// t, h, y[0..2], k1[0..2], Mtot and rho_guess are differentiated; dir and phase are R7 control integers in the same
// positions. y and k1 are pure-input arrays (never assigned); y1[0..2] and dydt_out[0..2] are pure output slots (§4
// array parameters), each written once and never overwritten (y1 is read as the stage-7 state); err[0..2] is a
// non-differentiated output (§4, R7: plain T, computed from .v, no reverse statement); the returned density guess is
// the trailing output out, a value copy of the SSA local g6 (R8). The carried guess g is renamed g0 … g6; each
// `if (magrathea_finite(rho_k)) g = rho_k;` is a recorded bool b_k (R4) whose arms are g_{k-1} = +rho_k / +g_{k-2}.
// Composite: the seven hydro_rhs calls run on values in the forward sweep and hydro_rhs_adj at the mirrored positions.
// hydro_rhs takes arrays, so its value arguments are plain-T value views (ytk_v, y1_v) and its array output is a
// plain-T buffer (kk_v, d7_v) whose values are transferred into the ad<T> output slots (kk[i], dydt_out[i]) as part
// of the call's forward half (R7, forward sweep only, no mirror); hydro_rhs_adj consumes those slots' adjoints.
// The mass-coordinate argument t + a*h of each call is the SSA local xk.
#pragma once
#include <aad/aad.hpp>
#include "src/forward/tierC/hydro_rhs.hpp"
#include "src/forward/tierC/magrathea_params.hpp"
#include "src/adjoint/hydro_rhs_adj.hpp"

template <class T>
AAD_HD void rkf45_step_adj(aad::ad<T>& t, aad::ad<T>& h, aad::ad<T> (&y)[3], aad::ad<T> (&k1)[3], aad::ad<T>& Mtot,
                           aad::ad<T>& rho_guess, int dir, int phase, aad::ad<T> (&y1)[3], T (&err)[3],
                           aad::ad<T> (&dydt_out)[3], aad::ad<T>& out) {
    // TBR: ah0 (stmt 1) R7 constant; ah1 (stmt 2) R7 constant; ah2 (stmt 3) R7 constant; ah3 (stmt 4) R7 constant; ah4 (stmt 5) R7 constant; b3_0 (stmt 6) R7 constant; b3_1 (stmt 7) R7 constant; b4_0 (stmt 8) R7 constant; b4_1 (stmt 9) R7 constant; b4_2 (stmt 10) R7 constant; b5_0 (stmt 11) R7 constant; b5_1 (stmt 12) R7 constant; b5_2 (stmt 13) R7 constant; b5_3 (stmt 14) R7 constant; b6_0 (stmt 15) R7 constant; b6_1 (stmt 16) R7 constant; b6_2 (stmt 17) R7 constant; b6_3 (stmt 18) R7 constant; b6_4 (stmt 19) R7 constant; c1 (stmt 20) R7 constant; c3 (stmt 21) R7 constant; c4 (stmt 22) R7 constant; c5 (stmt 23) R7 constant; c6 (stmt 24) R7 constant; ec1 (stmt 25) R7 constant; ec3 (stmt 26) R7 constant; ec4 (stmt 27) R7 constant; ec5 (stmt 28) R7 constant; ec6 (stmt 29) R7 constant; g0 (stmt 30) live; yt2[i] (stmt 31) live, constant-index elements, no storage; x2 (stmt 32) live; yt2_v[i] (stmt 33) R7 value view, forward sweep only; k2_v[i] (stmt 34) R7 value buffer, forward sweep only; rho2 (stmt 34) live; k2[i] (stmt 34) live; b2 (stmt 35) recorded once (R4); g1 (stmt 36) live; yt3[i] (stmt 37) live; x3 (stmt 38) live; yt3_v[i] (stmt 39) R7 value view, forward sweep only; k3_v[i] (stmt 40) R7 value buffer, forward sweep only; rho3 (stmt 40) live; k3[i] (stmt 40) live; b3 (stmt 41) recorded once (R4); g2 (stmt 42) live; yt4[i] (stmt 43) live; x4 (stmt 44) live; yt4_v[i] (stmt 45) R7 value view, forward sweep only; k4_v[i] (stmt 46) R7 value buffer, forward sweep only; rho4 (stmt 46) live; k4[i] (stmt 46) live; b4 (stmt 47) recorded once (R4); g3 (stmt 48) live; yt5[i] (stmt 49) live; x5 (stmt 50) live; yt5_v[i] (stmt 51) R7 value view, forward sweep only; k5_v[i] (stmt 52) R7 value buffer, forward sweep only; rho5 (stmt 52) live; k5[i] (stmt 52) live; b5 (stmt 53) recorded once (R4); g4 (stmt 54) live; yt6[i] (stmt 55) live; x6 (stmt 56) live; yt6_v[i] (stmt 57) R7 value view, forward sweep only; k6_v[i] (stmt 58) R7 value buffer, forward sweep only; rho6 (stmt 58) live; k6[i] (stmt 58) live; b6 (stmt 59) recorded once (R4); g5 (stmt 60) live; y1[i] (stmt 61) output slots written once, read by stmt 64, never overwritten, no snapshot; x7 (stmt 62) live; y1_v[i] (stmt 63) R7 value view, forward sweep only; d7_v[i] (stmt 64) R7 value buffer, forward sweep only; rho7 (stmt 64) live; dydt_out[i] (stmt 64) output slots written once, never read, no snapshot; b7 (stmt 65) recorded once (R4); g6 (stmt 66) live; err[i] (stmt 67) R7 output, no reverse statement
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
    aad::ad<T> g0 = +rho_guess;
    aad::ad<T> yt2[3];
    for (int i = 0; i < 3; i++) { yt2[i] = y[i] + T(ah0) * h * k1[i]; }
    aad::ad<T> x2 = t + T(ah0) * h;
    T yt2_v[3];
    for (int i = 0; i < 3; i++) { yt2_v[i] = yt2[i].v; }
    aad::ad<T> k2[3];
    T k2_v[3];
    aad::ad<T> rho2 = hydro_rhs(x2.v, yt2_v, Mtot.v, g0.v, dir, phase, k2_v);
    for (int i = 0; i < 3; i++) { k2[i] = k2_v[i]; }
    const bool b2 = magrathea_finite(rho2.v);
    aad::ad<T> g1;
    if (b2) { g1 = +rho2; } else { g1 = +g0; }
    aad::ad<T> yt3[3];
    for (int i = 0; i < 3; i++) { yt3[i] = y[i] + h * (T(b3_0) * k1[i] + T(b3_1) * k2[i]); }
    aad::ad<T> x3 = t + T(ah1) * h;
    T yt3_v[3];
    for (int i = 0; i < 3; i++) { yt3_v[i] = yt3[i].v; }
    aad::ad<T> k3[3];
    T k3_v[3];
    aad::ad<T> rho3 = hydro_rhs(x3.v, yt3_v, Mtot.v, g1.v, dir, phase, k3_v);
    for (int i = 0; i < 3; i++) { k3[i] = k3_v[i]; }
    const bool b3 = magrathea_finite(rho3.v);
    aad::ad<T> g2;
    if (b3) { g2 = +rho3; } else { g2 = +g1; }
    aad::ad<T> yt4[3];
    for (int i = 0; i < 3; i++) { yt4[i] = y[i] + h * (T(b4_0) * k1[i] + T(b4_1) * k2[i] + T(b4_2) * k3[i]); }
    aad::ad<T> x4 = t + T(ah2) * h;
    T yt4_v[3];
    for (int i = 0; i < 3; i++) { yt4_v[i] = yt4[i].v; }
    aad::ad<T> k4[3];
    T k4_v[3];
    aad::ad<T> rho4 = hydro_rhs(x4.v, yt4_v, Mtot.v, g2.v, dir, phase, k4_v);
    for (int i = 0; i < 3; i++) { k4[i] = k4_v[i]; }
    const bool b4 = magrathea_finite(rho4.v);
    aad::ad<T> g3;
    if (b4) { g3 = +rho4; } else { g3 = +g2; }
    aad::ad<T> yt5[3];
    for (int i = 0; i < 3; i++) {
        yt5[i] = y[i] + h * (T(b5_0) * k1[i] + T(b5_1) * k2[i] + T(b5_2) * k3[i] + T(b5_3) * k4[i]);
    }
    aad::ad<T> x5 = t + T(ah3) * h;
    T yt5_v[3];
    for (int i = 0; i < 3; i++) { yt5_v[i] = yt5[i].v; }
    aad::ad<T> k5[3];
    T k5_v[3];
    aad::ad<T> rho5 = hydro_rhs(x5.v, yt5_v, Mtot.v, g3.v, dir, phase, k5_v);
    for (int i = 0; i < 3; i++) { k5[i] = k5_v[i]; }
    const bool b5 = magrathea_finite(rho5.v);
    aad::ad<T> g4;
    if (b5) { g4 = +rho5; } else { g4 = +g3; }
    aad::ad<T> yt6[3];
    for (int i = 0; i < 3; i++) {
        yt6[i] = y[i] + h * (T(b6_0) * k1[i] + T(b6_1) * k2[i] + T(b6_2) * k3[i] + T(b6_3) * k4[i]
                             + T(b6_4) * k5[i]);
    }
    aad::ad<T> x6 = t + T(ah4) * h;
    T yt6_v[3];
    for (int i = 0; i < 3; i++) { yt6_v[i] = yt6[i].v; }
    aad::ad<T> k6[3];
    T k6_v[3];
    aad::ad<T> rho6 = hydro_rhs(x6.v, yt6_v, Mtot.v, g4.v, dir, phase, k6_v);
    for (int i = 0; i < 3; i++) { k6[i] = k6_v[i]; }
    const bool b6 = magrathea_finite(rho6.v);
    aad::ad<T> g5;
    if (b6) { g5 = +rho6; } else { g5 = +g4; }
    for (int i = 0; i < 3; i++) {
        y1[i] = y[i] + h * (T(c1) * k1[i] + T(c3) * k3[i] + T(c4) * k4[i] + T(c5) * k5[i] + T(c6) * k6[i]);
    }
    aad::ad<T> x7 = t + h;
    T y1_v[3];
    for (int i = 0; i < 3; i++) { y1_v[i] = y1[i].v; }
    T d7_v[3];
    aad::ad<T> rho7 = hydro_rhs(x7.v, y1_v, Mtot.v, g5.v, dir, phase, d7_v);
    for (int i = 0; i < 3; i++) { dydt_out[i] = d7_v[i]; }
    const bool b7 = magrathea_finite(rho7.v);
    aad::ad<T> g6;
    if (b7) { g6 = +rho7; } else { g6 = +g5; }
    for (int i = 0; i < 3; i++) {
        err[i] = h.v * (T(ec1) * k1[i].v + T(ec3) * k3[i].v + T(ec4) * k4[i].v + T(ec5) * k5[i].v
                        + T(ec6) * k6[i].v);
    }
    out = +g6;
    // ---- reverse sweep ----
    adj(out) = +g6;
    if (b7) { adj(g6) = +rho7; } else { adj(g6) = +g5; }
    hydro_rhs_adj(x7, y1, Mtot, g5, dir, phase, dydt_out, rho7);
    adj(x7) = t + h;
    for (int i = 2; i >= 0; i--) {
        adj(y1[i]) = y[i] + h * (T(c1) * k1[i] + T(c3) * k3[i] + T(c4) * k4[i] + T(c5) * k5[i] + T(c6) * k6[i]);
    }
    if (b6) { adj(g5) = +rho6; } else { adj(g5) = +g4; }
    hydro_rhs_adj(x6, yt6, Mtot, g4, dir, phase, k6, rho6);
    adj(x6) = t + T(ah4) * h;
    for (int i = 2; i >= 0; i--) {
        adj(yt6[i]) = y[i] + h * (T(b6_0) * k1[i] + T(b6_1) * k2[i] + T(b6_2) * k3[i] + T(b6_3) * k4[i]
                                  + T(b6_4) * k5[i]);
    }
    if (b5) { adj(g4) = +rho5; } else { adj(g4) = +g3; }
    hydro_rhs_adj(x5, yt5, Mtot, g3, dir, phase, k5, rho5);
    adj(x5) = t + T(ah3) * h;
    for (int i = 2; i >= 0; i--) {
        adj(yt5[i]) = y[i] + h * (T(b5_0) * k1[i] + T(b5_1) * k2[i] + T(b5_2) * k3[i] + T(b5_3) * k4[i]);
    }
    if (b4) { adj(g3) = +rho4; } else { adj(g3) = +g2; }
    hydro_rhs_adj(x4, yt4, Mtot, g2, dir, phase, k4, rho4);
    adj(x4) = t + T(ah2) * h;
    for (int i = 2; i >= 0; i--) { adj(yt4[i]) = y[i] + h * (T(b4_0) * k1[i] + T(b4_1) * k2[i] + T(b4_2) * k3[i]); }
    if (b3) { adj(g2) = +rho3; } else { adj(g2) = +g1; }
    hydro_rhs_adj(x3, yt3, Mtot, g1, dir, phase, k3, rho3);
    adj(x3) = t + T(ah1) * h;
    for (int i = 2; i >= 0; i--) { adj(yt3[i]) = y[i] + h * (T(b3_0) * k1[i] + T(b3_1) * k2[i]); }
    if (b2) { adj(g1) = +rho2; } else { adj(g1) = +g0; }
    hydro_rhs_adj(x2, yt2, Mtot, g0, dir, phase, k2, rho2);
    adj(x2) = t + T(ah0) * h;
    for (int i = 2; i >= 0; i--) { adj(yt2[i]) = y[i] + T(ah0) * h * k1[i]; }
    adj(g0) = +rho_guess;
}
