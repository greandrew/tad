// src/adjoint/rkf45_step_adj.hpp — adjoint of src/forward/tierC/rkf45_step.hpp::rkf45_step (derived via derive-adjoint).
// t, h, y[0..2], k1[0..2], Mtot and rho_guess are differentiated; dir and phase are R7 control integers in the same
// positions. y and k1 are pure-input arrays (ad<T> (&)[3], never assigned); y1[0..2] and dydt_out[0..2] are pure output
// slots (§4 array parameters), each written once (y1 is then read by the seventh stage call); err[0..2] is the
// non-differentiated output (§4, R7): plain T computed from .v, no reverse statement; the returned density guess is the
// trailing output out, a value copy of the last guess (R8). The forward's reassigned guess g is the SSA chain g[0..6]:
// g[0] its initial copy of rho_guess, g[k] its value after stage call k + 1; each `if (magrathea_finite(rho)) g = rho;`
// is recorded once in b2..b7 (R4) and its arms are g[k] = +rho (taken) and g[k] = +g[k - 1] (not taken, the phi copy).
// The stage abscissae t + a_j h are the SSA locals tk2..tk7 and the stage states the SSA arrays yt2..yt6 (the
// per-component loops are fixed loops over independent elements, mirrored backwards). hydro_rhs is called on values
// in the forward sweep and hydro_rhs_adj at the mirrored position (composite call, §4); its array arguments are the
// plain-T value views ytNv / y1v (inputs) and kNv / dv (outputs, R7, forward sweep only, no mirror); the element-wise
// assignments kN[i] = kNv[i] (dydt_out[i] = dv[i]) are the array form of `ad<T> u = g(a.v, ...)`, so the call and
// those assignments together are mirrored by the single hydro_rhs_adj call.
#pragma once
#include <aad/aad.hpp>
#include "src/forward/tierC/hydro_rhs.hpp"
#include "src/forward/tierC/magrathea_params.hpp"
#include "src/adjoint/hydro_rhs_adj.hpp"

template <class T>
AAD_HD void rkf45_step_adj(aad::ad<T>& t, aad::ad<T>& h, aad::ad<T> (&y)[3], aad::ad<T> (&k1)[3], aad::ad<T>& Mtot,
                           aad::ad<T>& rho_guess, int dir, int phase, aad::ad<T> (&y1)[3], T (&err)[3],
                           aad::ad<T> (&dydt_out)[3], aad::ad<T>& out) {
    // TBR: ah0..ec6 (stmt 1) R7 constexpr constants; g[0] (stmt 2) live; yt2[i] (stmt 3) stored per component, live; tk2 (stmt 4) live; yt2v, k2v (stmt 5) plain-T value views (R7), read in the forward sweep only; k2[i], rho2 (stmt 5) live; b2 (stmt 6) recorded once (R4); g[1] (stmt 7) live; yt3[i] (stmt 8) stored per component, live; tk3 (stmt 9) live; yt3v, k3v (stmt 10) plain-T value views (R7), forward sweep only; k3[i], rho3 (stmt 10) live; b3 (stmt 11) recorded once (R4); g[2] (stmt 12) live; yt4[i] (stmt 13) stored per component, live; tk4 (stmt 14) live; yt4v, k4v (stmt 15) plain-T value views (R7), forward sweep only; k4[i], rho4 (stmt 15) live; b4 (stmt 16) recorded once (R4); g[3] (stmt 17) live; yt5[i] (stmt 18) stored per component, live; tk5 (stmt 19) live; yt5v, k5v (stmt 20) plain-T value views (R7), forward sweep only; k5[i], rho5 (stmt 20) live; b5 (stmt 21) recorded once (R4); g[4] (stmt 22) live; yt6[i] (stmt 23) stored per component, live; tk6 (stmt 24) live; yt6v, k6v (stmt 25) plain-T value views (R7), forward sweep only; k6[i], rho6 (stmt 25) live; b6 (stmt 26) recorded once (R4); g[5] (stmt 27) live; y1[i] (stmt 28) output slots written once, read by stmt 30, live; tk7 (stmt 29) live; y1v, dv (stmt 30) plain-T value views (R7), forward sweep only; dydt_out[i] (stmt 30) output slots written once, never read; rho7 (stmt 30) live; b7 (stmt 31) recorded once (R4); g[6] (stmt 32) live; err[i] (stmt 33) R7 non-differentiated output from .v, no reverse statement; no external state updated in place, no snapshot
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
    aad::ad<T> g[7];
    aad::ad<T> yt2[3];
    aad::ad<T> k2[3];
    aad::ad<T> yt3[3];
    aad::ad<T> k3[3];
    aad::ad<T> yt4[3];
    aad::ad<T> k4[3];
    aad::ad<T> yt5[3];
    aad::ad<T> k5[3];
    aad::ad<T> yt6[3];
    aad::ad<T> k6[3];
    g[0] = +rho_guess;
    for (int i = 0; i < 3; i++) { yt2[i] = y[i] + T(ah0) * h * k1[i]; }
    aad::ad<T> tk2 = t + T(ah0) * h;
    const T yt2v[3] = {yt2[0].v, yt2[1].v, yt2[2].v};
    T k2v[3];
    aad::ad<T> rho2 = hydro_rhs(tk2.v, yt2v, Mtot.v, g[0].v, dir, phase, k2v);
    for (int i = 0; i < 3; i++) { k2[i] = k2v[i]; }
    const bool b2 = magrathea_finite(rho2.v);
    if (b2) { g[1] = +rho2; } else { g[1] = +g[0]; }
    for (int i = 0; i < 3; i++) { yt3[i] = y[i] + h * (T(b3_0) * k1[i] + T(b3_1) * k2[i]); }
    aad::ad<T> tk3 = t + T(ah1) * h;
    const T yt3v[3] = {yt3[0].v, yt3[1].v, yt3[2].v};
    T k3v[3];
    aad::ad<T> rho3 = hydro_rhs(tk3.v, yt3v, Mtot.v, g[1].v, dir, phase, k3v);
    for (int i = 0; i < 3; i++) { k3[i] = k3v[i]; }
    const bool b3 = magrathea_finite(rho3.v);
    if (b3) { g[2] = +rho3; } else { g[2] = +g[1]; }
    for (int i = 0; i < 3; i++) { yt4[i] = y[i] + h * (T(b4_0) * k1[i] + T(b4_1) * k2[i] + T(b4_2) * k3[i]); }
    aad::ad<T> tk4 = t + T(ah2) * h;
    const T yt4v[3] = {yt4[0].v, yt4[1].v, yt4[2].v};
    T k4v[3];
    aad::ad<T> rho4 = hydro_rhs(tk4.v, yt4v, Mtot.v, g[2].v, dir, phase, k4v);
    for (int i = 0; i < 3; i++) { k4[i] = k4v[i]; }
    const bool b4 = magrathea_finite(rho4.v);
    if (b4) { g[3] = +rho4; } else { g[3] = +g[2]; }
    for (int i = 0; i < 3; i++) {
        yt5[i] = y[i] + h * (T(b5_0) * k1[i] + T(b5_1) * k2[i] + T(b5_2) * k3[i] + T(b5_3) * k4[i]);
    }
    aad::ad<T> tk5 = t + T(ah3) * h;
    const T yt5v[3] = {yt5[0].v, yt5[1].v, yt5[2].v};
    T k5v[3];
    aad::ad<T> rho5 = hydro_rhs(tk5.v, yt5v, Mtot.v, g[3].v, dir, phase, k5v);
    for (int i = 0; i < 3; i++) { k5[i] = k5v[i]; }
    const bool b5 = magrathea_finite(rho5.v);
    if (b5) { g[4] = +rho5; } else { g[4] = +g[3]; }
    for (int i = 0; i < 3; i++) {
        yt6[i] = y[i] + h * (T(b6_0) * k1[i] + T(b6_1) * k2[i] + T(b6_2) * k3[i] + T(b6_3) * k4[i]
                             + T(b6_4) * k5[i]);
    }
    aad::ad<T> tk6 = t + T(ah4) * h;
    const T yt6v[3] = {yt6[0].v, yt6[1].v, yt6[2].v};
    T k6v[3];
    aad::ad<T> rho6 = hydro_rhs(tk6.v, yt6v, Mtot.v, g[4].v, dir, phase, k6v);
    for (int i = 0; i < 3; i++) { k6[i] = k6v[i]; }
    const bool b6 = magrathea_finite(rho6.v);
    if (b6) { g[5] = +rho6; } else { g[5] = +g[4]; }
    for (int i = 0; i < 3; i++) {
        y1[i] = y[i] + h * (T(c1) * k1[i] + T(c3) * k3[i] + T(c4) * k4[i] + T(c5) * k5[i] + T(c6) * k6[i]);
    }
    aad::ad<T> tk7 = t + h;
    const T y1v[3] = {y1[0].v, y1[1].v, y1[2].v};
    T dv[3];
    aad::ad<T> rho7 = hydro_rhs(tk7.v, y1v, Mtot.v, g[5].v, dir, phase, dv);
    for (int i = 0; i < 3; i++) { dydt_out[i] = dv[i]; }
    const bool b7 = magrathea_finite(rho7.v);
    if (b7) { g[6] = +rho7; } else { g[6] = +g[5]; }
    for (int i = 0; i < 3; i++) {
        err[i] = h.v * (T(ec1) * k1[i].v + T(ec3) * k3[i].v + T(ec4) * k4[i].v + T(ec5) * k5[i].v + T(ec6) * k6[i].v);
    }
    out = +g[6];
    // ---- reverse sweep ----
    adj(out) = +g[6];
    if (b7) { adj(g[6]) = +rho7; } else { adj(g[6]) = +g[5]; }
    hydro_rhs_adj(tk7, y1, Mtot, g[5], dir, phase, dydt_out, rho7);
    adj(tk7) = t + h;
    for (int i = 2; i >= 0; i--) {
        adj(y1[i]) = y[i] + h * (T(c1) * k1[i] + T(c3) * k3[i] + T(c4) * k4[i] + T(c5) * k5[i] + T(c6) * k6[i]);
    }
    if (b6) { adj(g[5]) = +rho6; } else { adj(g[5]) = +g[4]; }
    hydro_rhs_adj(tk6, yt6, Mtot, g[4], dir, phase, k6, rho6);
    adj(tk6) = t + T(ah4) * h;
    for (int i = 2; i >= 0; i--) {
        adj(yt6[i]) = y[i] + h * (T(b6_0) * k1[i] + T(b6_1) * k2[i] + T(b6_2) * k3[i] + T(b6_3) * k4[i]
                                  + T(b6_4) * k5[i]);
    }
    if (b5) { adj(g[4]) = +rho5; } else { adj(g[4]) = +g[3]; }
    hydro_rhs_adj(tk5, yt5, Mtot, g[3], dir, phase, k5, rho5);
    adj(tk5) = t + T(ah3) * h;
    for (int i = 2; i >= 0; i--) {
        adj(yt5[i]) = y[i] + h * (T(b5_0) * k1[i] + T(b5_1) * k2[i] + T(b5_2) * k3[i] + T(b5_3) * k4[i]);
    }
    if (b4) { adj(g[3]) = +rho4; } else { adj(g[3]) = +g[2]; }
    hydro_rhs_adj(tk4, yt4, Mtot, g[2], dir, phase, k4, rho4);
    adj(tk4) = t + T(ah2) * h;
    for (int i = 2; i >= 0; i--) { adj(yt4[i]) = y[i] + h * (T(b4_0) * k1[i] + T(b4_1) * k2[i] + T(b4_2) * k3[i]); }
    if (b3) { adj(g[2]) = +rho3; } else { adj(g[2]) = +g[1]; }
    hydro_rhs_adj(tk3, yt3, Mtot, g[1], dir, phase, k3, rho3);
    adj(tk3) = t + T(ah1) * h;
    for (int i = 2; i >= 0; i--) { adj(yt3[i]) = y[i] + h * (T(b3_0) * k1[i] + T(b3_1) * k2[i]); }
    if (b2) { adj(g[1]) = +rho2; } else { adj(g[1]) = +g[0]; }
    hydro_rhs_adj(tk2, yt2, Mtot, g[0], dir, phase, k2, rho2);
    adj(tk2) = t + T(ah0) * h;
    for (int i = 2; i >= 0; i--) { adj(yt2[i]) = y[i] + T(ah0) * h * k1[i]; }
    adj(g[0]) = +rho_guess;
}
