// src/adjoint/rkf45_step_adj.hpp — adjoint of src/forward/tierC/rkf45_step.hpp::rkf45_step (derived via derive-adjoint).
// t, h, y[0..2], k1[0..2], Mtot and rho_guess are differentiated; dir and phase are R7 control integers in the same
// positions. y and k1 are pure-input arrays; y1[0..2] and dydt_out[0..2] are pure output slots (§4 array parameters),
// each written once (y1 is then read as the input of the last stage call, which accumulates onto its seed before
// adj(y1[i]) consumes it); err[0..2] is the non-differentiated output (§4, R7: T (&)[3], assigned from .v, no reverse
// statement); the returned density is the trailing output out, a value copy of g6 (R8).
// The density guess g, overwritten after each stage, is renamed g0 … g6 (R1); each `if (magrathea_finite(rho)) g = rho;`
// is recorded once in bf2 … bf7 (R4), with the implicit else arm written as the value copy of the previous guess.
// The stage times t + a_j h are the SSA locals t2 … t7. hydro_rhs is called on values in the forward sweep and
// hydro_rhs_adj at the mirrored position (composite call, §4). Its array arguments need plain-T views (as in
// gmm_loglik_adj): the inputs yt2_v … yt6_v, y1_v are filled from .v, the outputs k2_v … k6_v, dydt_v receive the call's
// values, and the element copies k2[i] = k2_v[i] (resp. dydt_out[i] = dydt_v[i]) are the value half of the call
// statement `ad<T> u = g(...)` for an array output, so they have no mirror of their own: hydro_rhs_adj consumes k2[i].a.
#pragma once
#include <aad/aad.hpp>
#include "src/forward/tierC/hydro_rhs.hpp"
#include "src/forward/tierC/magrathea_params.hpp"
#include "src/adjoint/hydro_rhs_adj.hpp"

template <class T>
AAD_HD void rkf45_step_adj(aad::ad<T>& t, aad::ad<T>& h, aad::ad<T> (&y)[3], aad::ad<T> (&k1)[3], aad::ad<T>& Mtot,
                           aad::ad<T>& rho_guess, int dir, int phase, aad::ad<T> (&y1)[3], T (&err)[3],
                           aad::ad<T> (&dydt_out)[3], aad::ad<T>& out) {
    // TBR: ah0 (stmt 1) R7 constant; ah1 (stmt 2) R7 constant; ah2 (stmt 3) R7 constant; ah3 (stmt 4) R7 constant; ah4 (stmt 5) R7 constant; b3_0 (stmt 6) R7 constant; b3_1 (stmt 7) R7 constant; b4_0 (stmt 8) R7 constant; b4_1 (stmt 9) R7 constant; b4_2 (stmt 10) R7 constant; b5_0 (stmt 11) R7 constant; b5_1 (stmt 12) R7 constant; b5_2 (stmt 13) R7 constant; b5_3 (stmt 14) R7 constant; b6_0 (stmt 15) R7 constant; b6_1 (stmt 16) R7 constant; b6_2 (stmt 17) R7 constant; b6_3 (stmt 18) R7 constant; b6_4 (stmt 19) R7 constant; c1 (stmt 20) R7 constant; c3 (stmt 21) R7 constant; c4 (stmt 22) R7 constant; c5 (stmt 23) R7 constant; c6 (stmt 24) R7 constant; ec1 (stmt 25) R7 constant; ec3 (stmt 26) R7 constant; ec4 (stmt 27) R7 constant; ec5 (stmt 28) R7 constant; ec6 (stmt 29) R7 constant; g0 (stmt 30) live; yt2[i] (stmt 31) live; t2 (stmt 32) live; yt2_v[i] (stmt 33) R7 value view, forward sweep only; k2_v[i] (stmt 34) R7 value view, forward sweep only; k2[i] (stmt 34) live; rho2 (stmt 34) live; bf2 (stmt 35) recorded once (R4); g1 (stmt 36) live; yt3[i] (stmt 37) live; t3 (stmt 38) live; yt3_v[i] (stmt 39) R7 value view, forward sweep only; k3_v[i] (stmt 40) R7 value view, forward sweep only; k3[i] (stmt 40) live; rho3 (stmt 40) live; bf3 (stmt 41) recorded once (R4); g2 (stmt 42) live; yt4[i] (stmt 43) live; t4 (stmt 44) live; yt4_v[i] (stmt 45) R7 value view, forward sweep only; k4_v[i] (stmt 46) R7 value view, forward sweep only; k4[i] (stmt 46) live; rho4 (stmt 46) live; bf4 (stmt 47) recorded once (R4); g3 (stmt 48) live; yt5[i] (stmt 49) live; t5 (stmt 50) live; yt5_v[i] (stmt 51) R7 value view, forward sweep only; k5_v[i] (stmt 52) R7 value view, forward sweep only; k5[i] (stmt 52) live; rho5 (stmt 52) live; bf5 (stmt 53) recorded once (R4); g4 (stmt 54) live; yt6[i] (stmt 55) live; t6 (stmt 56) live; yt6_v[i] (stmt 57) R7 value view, forward sweep only; k6_v[i] (stmt 58) R7 value view, forward sweep only; k6[i] (stmt 58) live; rho6 (stmt 58) live; bf6 (stmt 59) recorded once (R4); g5 (stmt 60) live; y1[i] (stmt 61) output slot written once, live; t7 (stmt 62) live; y1_v[i] (stmt 63) R7 value view, forward sweep only; dydt_v[i] (stmt 64) R7 value view, forward sweep only; dydt_out[i] (stmt 64) output slot written once; rho7 (stmt 64) live; bf7 (stmt 65) recorded once (R4); g6 (stmt 66) live; err[i] (stmt 67) R7 output, forward sweep only; no external state updated in place, no snapshot
    // ARGS: t private; h private; y private; k1 private; Mtot private; rho_guess private; y1 private; dydt_out private
    // ---- forward sweep ----
    constexpr double ah0 = 1.0 / 4.0;
    constexpr double ah1 = 3.0 / 8.0;
    constexpr double ah2 = 12.0 / 13.0;
    constexpr double ah3 = 1.0;
    constexpr double ah4 = 1.0 / 2.0;
    constexpr double b3_0 = 3.0 / 32.0;
    constexpr double b3_1 = 9.0 / 32.0;
    constexpr double b4_0 = 1932.0 / 2197.0;
    constexpr double b4_1 = -7200.0 / 2197.0;
    constexpr double b4_2 = 7296.0 / 2197.0;
    constexpr double b5_0 = 8341.0 / 4104.0;
    constexpr double b5_1 = -32832.0 / 4104.0;
    constexpr double b5_2 = 29440.0 / 4104.0;
    constexpr double b5_3 = -845.0 / 4104.0;
    constexpr double b6_0 = -6080.0 / 20520.0;
    constexpr double b6_1 = 41040.0 / 20520.0;
    constexpr double b6_2 = -28352.0 / 20520.0;
    constexpr double b6_3 = 9295.0 / 20520.0;
    constexpr double b6_4 = -5643.0 / 20520.0;
    constexpr double c1 = 902880.0 / 7618050.0;
    constexpr double c3 = 3953664.0 / 7618050.0;
    constexpr double c4 = 3855735.0 / 7618050.0;
    constexpr double c5 = -1371249.0 / 7618050.0;
    constexpr double c6 = 277020.0 / 7618050.0;
    constexpr double ec1 = 1.0 / 360.0;
    constexpr double ec3 = -128.0 / 4275.0;
    constexpr double ec4 = -2197.0 / 75240.0;
    constexpr double ec5 = 1.0 / 50.0;
    constexpr double ec6 = 2.0 / 55.0;
    aad::ad<T> g0 = +rho_guess;
    aad::ad<T> yt2[3];
    for (int i = 0; i < 3; ++i) { yt2[i] = y[i] + T(ah0) * h * k1[i]; }
    aad::ad<T> t2 = t + T(ah0) * h;
    T yt2_v[3];
    for (int i = 0; i < 3; ++i) { yt2_v[i] = yt2[i].v; }
    T k2_v[3];
    aad::ad<T> k2[3];
    aad::ad<T> rho2 = hydro_rhs(t2.v, yt2_v, Mtot.v, g0.v, dir, phase, k2_v);
    for (int i = 0; i < 3; ++i) { k2[i] = k2_v[i]; }
    const bool bf2 = magrathea_finite(rho2.v);
    aad::ad<T> g1;
    if (bf2) { g1 = +rho2; } else { g1 = +g0; }
    aad::ad<T> yt3[3];
    for (int i = 0; i < 3; ++i) { yt3[i] = y[i] + h * (T(b3_0) * k1[i] + T(b3_1) * k2[i]); }
    aad::ad<T> t3 = t + T(ah1) * h;
    T yt3_v[3];
    for (int i = 0; i < 3; ++i) { yt3_v[i] = yt3[i].v; }
    T k3_v[3];
    aad::ad<T> k3[3];
    aad::ad<T> rho3 = hydro_rhs(t3.v, yt3_v, Mtot.v, g1.v, dir, phase, k3_v);
    for (int i = 0; i < 3; ++i) { k3[i] = k3_v[i]; }
    const bool bf3 = magrathea_finite(rho3.v);
    aad::ad<T> g2;
    if (bf3) { g2 = +rho3; } else { g2 = +g1; }
    aad::ad<T> yt4[3];
    for (int i = 0; i < 3; ++i) { yt4[i] = y[i] + h * (T(b4_0) * k1[i] + T(b4_1) * k2[i] + T(b4_2) * k3[i]); }
    aad::ad<T> t4 = t + T(ah2) * h;
    T yt4_v[3];
    for (int i = 0; i < 3; ++i) { yt4_v[i] = yt4[i].v; }
    T k4_v[3];
    aad::ad<T> k4[3];
    aad::ad<T> rho4 = hydro_rhs(t4.v, yt4_v, Mtot.v, g2.v, dir, phase, k4_v);
    for (int i = 0; i < 3; ++i) { k4[i] = k4_v[i]; }
    const bool bf4 = magrathea_finite(rho4.v);
    aad::ad<T> g3;
    if (bf4) { g3 = +rho4; } else { g3 = +g2; }
    aad::ad<T> yt5[3];
    for (int i = 0; i < 3; ++i) {
        yt5[i] = y[i] + h * (T(b5_0) * k1[i] + T(b5_1) * k2[i] + T(b5_2) * k3[i] + T(b5_3) * k4[i]);
    }
    aad::ad<T> t5 = t + T(ah3) * h;
    T yt5_v[3];
    for (int i = 0; i < 3; ++i) { yt5_v[i] = yt5[i].v; }
    T k5_v[3];
    aad::ad<T> k5[3];
    aad::ad<T> rho5 = hydro_rhs(t5.v, yt5_v, Mtot.v, g3.v, dir, phase, k5_v);
    for (int i = 0; i < 3; ++i) { k5[i] = k5_v[i]; }
    const bool bf5 = magrathea_finite(rho5.v);
    aad::ad<T> g4;
    if (bf5) { g4 = +rho5; } else { g4 = +g3; }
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
    aad::ad<T> rho6 = hydro_rhs(t6.v, yt6_v, Mtot.v, g4.v, dir, phase, k6_v);
    for (int i = 0; i < 3; ++i) { k6[i] = k6_v[i]; }
    const bool bf6 = magrathea_finite(rho6.v);
    aad::ad<T> g5;
    if (bf6) { g5 = +rho6; } else { g5 = +g4; }
    for (int i = 0; i < 3; ++i) {
        y1[i] = y[i] + h * (T(c1) * k1[i] + T(c3) * k3[i] + T(c4) * k4[i] + T(c5) * k5[i] + T(c6) * k6[i]);
    }
    aad::ad<T> t7 = t + h;
    T y1_v[3];
    for (int i = 0; i < 3; ++i) { y1_v[i] = y1[i].v; }
    T dydt_v[3];
    aad::ad<T> rho7 = hydro_rhs(t7.v, y1_v, Mtot.v, g5.v, dir, phase, dydt_v);
    for (int i = 0; i < 3; ++i) { dydt_out[i] = dydt_v[i]; }
    const bool bf7 = magrathea_finite(rho7.v);
    aad::ad<T> g6;
    if (bf7) { g6 = +rho7; } else { g6 = +g5; }
    for (int i = 0; i < 3; ++i) {
        err[i] = h.v * (T(ec1) * k1[i].v + T(ec3) * k3[i].v + T(ec4) * k4[i].v + T(ec5) * k5[i].v + T(ec6) * k6[i].v);
    }
    out = +g6;
    // ---- reverse sweep ----
    adj(out) = +g6;
    if (bf7) { adj(g6) = +rho7; } else { adj(g6) = +g5; }
    hydro_rhs_adj(t7, y1, Mtot, g5, dir, phase, dydt_out, rho7);
    adj(t7) = t + h;
    for (int i = 2; i >= 0; --i) {
        adj(y1[i]) = y[i] + h * (T(c1) * k1[i] + T(c3) * k3[i] + T(c4) * k4[i] + T(c5) * k5[i] + T(c6) * k6[i]);
    }
    if (bf6) { adj(g5) = +rho6; } else { adj(g5) = +g4; }
    hydro_rhs_adj(t6, yt6, Mtot, g4, dir, phase, k6, rho6);
    adj(t6) = t + T(ah4) * h;
    for (int i = 2; i >= 0; --i) {
        adj(yt6[i]) = y[i] + h * (T(b6_0) * k1[i] + T(b6_1) * k2[i] + T(b6_2) * k3[i] + T(b6_3) * k4[i]
                                  + T(b6_4) * k5[i]);
    }
    if (bf5) { adj(g4) = +rho5; } else { adj(g4) = +g3; }
    hydro_rhs_adj(t5, yt5, Mtot, g3, dir, phase, k5, rho5);
    adj(t5) = t + T(ah3) * h;
    for (int i = 2; i >= 0; --i) {
        adj(yt5[i]) = y[i] + h * (T(b5_0) * k1[i] + T(b5_1) * k2[i] + T(b5_2) * k3[i] + T(b5_3) * k4[i]);
    }
    if (bf4) { adj(g3) = +rho4; } else { adj(g3) = +g2; }
    hydro_rhs_adj(t4, yt4, Mtot, g2, dir, phase, k4, rho4);
    adj(t4) = t + T(ah2) * h;
    for (int i = 2; i >= 0; --i) { adj(yt4[i]) = y[i] + h * (T(b4_0) * k1[i] + T(b4_1) * k2[i] + T(b4_2) * k3[i]); }
    if (bf3) { adj(g2) = +rho3; } else { adj(g2) = +g1; }
    hydro_rhs_adj(t3, yt3, Mtot, g1, dir, phase, k3, rho3);
    adj(t3) = t + T(ah1) * h;
    for (int i = 2; i >= 0; --i) { adj(yt3[i]) = y[i] + h * (T(b3_0) * k1[i] + T(b3_1) * k2[i]); }
    if (bf2) { adj(g1) = +rho2; } else { adj(g1) = +g0; }
    hydro_rhs_adj(t2, yt2, Mtot, g0, dir, phase, k2, rho2);
    adj(t2) = t + T(ah0) * h;
    for (int i = 2; i >= 0; --i) { adj(yt2[i]) = y[i] + T(ah0) * h * k1[i]; }
    adj(g0) = +rho_guess;
}
