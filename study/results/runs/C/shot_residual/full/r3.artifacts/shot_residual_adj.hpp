// src/adjoint/shot_residual_adj.hpp — adjoint of src/forward/tierC/shot_residual.hpp::shot_residual (derived via
// derive-adjoint). Host only (AAD_HOST, registry profile = "host"): it calls integrate_layer_adj. Rp, Pc, Tc, M and fc are
// differentiated inputs; Tsurf, P0 and ode_tol keep their forward type and position (R7). F[0..2] are pure output slots
// (§4 array parameter), each written once on every path. The forward's early returns (F left NaN) are a chain of guards
// g1..g13 recorded once from values (R4); every stage after a return is a block under its guard, its locals declared
// ahead, and F is NaN in the else arm of the last guard. The forward's overwritten mi/Ri/Pi/Ti and mo/Ro/Po/To are SSA
// phis (value copies +x, R8) of the integrate_layer output arrays oi0/oi1 and oo0/oo1, and the extrapolated values are
// Ri2/Pi2/Ti2 and Ro2/Po2/To2. The phase ids and the phase table (mmol, V0, gamma0, beta, gammainf; every switch arm,
// default included, assigns each once) are R7. rho1 and rho_surf only decide a finiteness guard: plain T (R7), their
// eos_density calls have no mirror. integrate_layer's ctl outputs (ci0, ci1, co0, co1) are non-differentiated (§4, R7);
// Mprev/Tprev and Mnext/Pnext/Tnext are plain T read from them. eos_density's start guess S(-1) and the outside-in start
// state (P0, Tsurf) and density enter callees whose adjoints take ad<T>&, so they are ad<T> locals holding constants
// (rg_c, rg_i0, rg_i1, rg_o1, yo[1], yo[2], rs_o0), their mirrors consume the adjoint. Composite calls (§4):
// eos_density, eos_dP, integrate_layer on values in the forward sweep (plain-T value views for the array arguments,
// precedent integrate_layer_adj), their _adj on the ad<T> objects at the mirrored positions.
#pragma once
#include <aad/aad.hpp>
#include "src/forward/tierC/eos_dP.hpp"
#include "src/forward/tierC/eos_density.hpp"
#include "src/forward/tierC/integrate_layer.hpp"
#include "src/forward/tierC/magrathea_params.hpp"
#include "src/adjoint/eos_dP_adj.hpp"
#include "src/adjoint/eos_density_adj.hpp"
#include "src/adjoint/integrate_layer_adj.hpp"

#include <cmath>   // NAN

template <class T>
AAD_HOST void shot_residual_adj(aad::ad<T>& Rp, aad::ad<T>& Pc, aad::ad<T>& Tc, aad::ad<T>& M, aad::ad<T>& fc, T Tsurf,
                                T P0, T ode_tol, aad::ad<T> (&F)[3]) {
    // TBR: pi (stmt 1) R7 constant; G (stmt 2) R7 constant; ME (stmt 3) R7 constant; P_max (stmt 4) R7 constant; mFe (stmt 5) R7 constant; Mc (stmt 6) live; Mm (stmt 7) live; Mtot (stmt 8) live; Mfit0 (stmt 9) live; bf (stmt 10) recorded once (R4); Mfit (stmt 11) live; ph_c (stmt 12) R7 control integer; g1 (stmt 13) recorded once (R4); mmol (stmt 14) R7 constant; V0 (stmt 14) R7 constant; gamma0 (stmt 14) R7 constant; beta (stmt 14) R7 constant; gammainf (stmt 14) R7 constant; rg_c (stmt 15) live; rho_c (stmt 16) live; g2 (stmt 17) recorded once (R4); M1 (stmt 18) live; r1 (stmt 19) live; P1 (stmt 20) live; bg (stmt 21) recorded once (R4); rho_g (stmt 22) live; Pc_GPa (stmt 23) live; Pc_b (stmt 24) live; rho_s (stmt 25) live; Vc (stmt 26) live; gam (stmt 27) live; dTdV (stmt 28) live; dPs (stmt 29) live; dTdP (stmt 30) live; T1 (stmt 31) live; rho1 (stmt 32) R7, read in the forward sweep only; g3 (stmt 33) recorded once (R4); yi[k] (stmt 34) live; ph_i0 (stmt 35) R7 control integer; g4 (stmt 36) recorded once (R4); rg_i0 (stmt 37) live; rs_i0 (stmt 38) live; h_i0 (stmt 39) live; me_i0 (stmt 40) live; oi0[k] (stmt 41) live; ci0[k] (stmt 41) R7 non-differentiated output; g5 (stmt 42) recorded once (R4); bm (stmt 43) recorded once (R4); ym[k] (stmt 44) live; ph_i1 (stmt 45) R7 control integer; g6 (stmt 46) recorded once (R4); rg_i1 (stmt 47) live; rs_i1 (stmt 48) live; h_i1 (stmt 49) live; me_i1 (stmt 50) live; oi1[k] (stmt 51) live; ci1[k] (stmt 51) R7 non-differentiated output; g7 (stmt 52) recorded once (R4); mi (stmt 53) live; Ri (stmt 53) live; Pi (stmt 53) live; Ti (stmt 53) live; Mprev (stmt 54) R7; Tprev (stmt 55) R7; be (stmt 56) recorded once (R4); Mlast_i (stmt 57) live; rlast_i (stmt 58) live; Ri2 (stmt 59) live; Pi2 (stmt 60) live; Ti2 (stmt 61) live; ph_s (stmt 62) R7 control integer; g8 (stmt 63) recorded once (R4); rho_surf (stmt 64) R7, read in the forward sweep only; g9 (stmt 65) recorded once (R4); yo[k] (stmt 66) live; mo0 (stmt 67) live; h_o0 (stmt 68) live; ph_o0 (stmt 69) R7 control integer; g10 (stmt 70) recorded once (R4); rs_o0 (stmt 71) live; me_o0 (stmt 72) live; oo0[k] (stmt 73) live; co0[k] (stmt 73) R7 non-differentiated output; g11 (stmt 74) recorded once (R4); bc (stmt 75) recorded once (R4); yc[k] (stmt 76) live; ph_o1 (stmt 77) R7 control integer; g12 (stmt 78) recorded once (R4); rg_o1 (stmt 79) live; rs_o1 (stmt 80) live; h_o1 (stmt 81) live; me_o1 (stmt 82) live; oo1[k] (stmt 83) live; co1[k] (stmt 83) R7 non-differentiated output; g13 (stmt 84) recorded once (R4); mo (stmt 85) live; Ro (stmt 85) live; Po (stmt 85) live; To (stmt 85) live; Mnext (stmt 86) R7; Pnext (stmt 87) R7; Tnext (stmt 88) R7; bx (stmt 89) recorded once (R4); Mlast_o (stmt 90) live; Ro2 (stmt 91) live; Po2 (stmt 92) live; To2 (stmt 93) live
    // ARGS: Rp private; Pc private; Tc private; M private; fc private; F private
    // ---- forward sweep ----
    constexpr double pi = 3.14159265359;
    constexpr double G = 6.67384E-8;
    constexpr double ME = 5.9722E27;
    constexpr double P_max = 1E15;
    constexpr double mFe = 55.845;
    aad::ad<T> Mc = fc * M;
    aad::ad<T> Mm = (T(1) - fc) * M;
    aad::ad<T> Mtot = (Mc + Mm) * T(ME);
    aad::ad<T> Mfit0 = T(0.2) * Mtot;
    const bool bf = (aad::abs(Mc.v * T(ME) - Mfit0.v) / Mtot.v < T(1E-4) && Mm.v * T(ME) > T(5E-4) * Mtot.v);
    aad::ad<T> Mfit;
    if (bf) {
        Mfit = Mfit0 + T(2E-4) * Mtot;
    } else {
        Mfit = +Mfit0;
    }
    const int ph_c = magrathea_find_phase(0, Pc.v, Tc.v);
    const bool g1 = (ph_c >= 0);
    double mmol, V0, gamma0, beta, gammainf;
    switch (ph_c) {
    case 0: mmol = mFe; V0 = mFe / 8.43; gamma0 = 2.09; beta = 1.01; gammainf = 0.0500; break;
    case 1: mmol = mFe; V0 = 7.957; gamma0 = 2.033; beta = 1.168; gammainf = 0; break;
    default: mmol = NAN; V0 = NAN; gamma0 = NAN; beta = NAN; gammainf = NAN; break;
    }
    aad::ad<T> rg_c;
    aad::ad<T> rho_c;
    if (g1) {
        rg_c = T(-1);
        rho_c = eos_density(Pc.v, Tc.v, rg_c.v, ph_c);
    }
    const bool g2 = (g1 && magrathea_finite(rho_c.v));
    aad::ad<T> M1, r1, P1, rho_g, Pc_GPa, Pc_b, rho_s, Vc, gam, dTdV, dPs, dTdP, T1;
    bool bg;
    if (g2) {
        M1 = aad::min(T(1E14), T(0.9) * Mc * T(ME));
        r1 = aad::cbrt(T(3) * M1 / (T(4 * pi) * rho_c));
        P1 = Pc - T(2 * pi * G) * ((rho_c * r1) * (rho_c * r1)) / T(3.);
        bg = (rho_c.v < T(0.01) || !magrathea_finite(rho_c.v));
        if (bg) {
            rho_g = T(mmol / V0) + P1 / T(1E13);
        } else {
            rho_g = +rho_c;
        }
        Pc_GPa = Pc / T(1E10);
        Pc_b = Pc_GPa * T(1E10);
        rho_s = eos_density(Pc_b.v, Tc.v, rho_g.v, ph_c);
        Vc = T(mmol) / rho_s;
        gam = T(gammainf) + T(gamma0 - gammainf) * aad::pow(Vc / T(V0), T(beta));
        dTdV = -gam * Tc / Vc;
        dPs = eos_dP(rho_s.v, Tc.v, ph_c, 0);
        dTdP = -Vc * dTdV / (rho_s * dPs);
        T1 = Tc + dTdP * (P1 / T(1E10) - Pc / T(1E10));
    }
    const T rho1 = g2 ? eos_density(P1.v, T1.v, rho_s.v, ph_c) : T(NAN);
    const bool g3 = (g2 && magrathea_finite(rho1) && magrathea_finite(T1.v));
    aad::ad<T> yi[3];
    if (g3) {
        yi[0] = +r1;
        yi[1] = +P1;
        yi[2] = +T1;
    }
    const int ph_i0 = g3 ? magrathea_find_phase(0, P1.v, T1.v) : -1;
    const bool g4 = (g3 && ph_i0 >= 0);
    aad::ad<T> rg_i0, rs_i0, h_i0, me_i0;
    aad::ad<T> oi0[4];
    T ci0[4];
    if (g4) {
        rg_i0 = T(-1);
        rs_i0 = eos_density(P1.v, T1.v, rg_i0.v, ph_i0);
        h_i0 = T(0.25) * M1;
        me_i0 = aad::min(Mfit, Mc * T(ME));
        T yi_v[3];
        T oi0_v[4];
        for (int k = 0; k < 3; ++k) { yi_v[k] = yi[k].v; }
        integrate_layer(M1.v, yi_v, h_i0.v, rs_i0.v, me_i0.v, Mtot.v, P0, ode_tol, 1, 0, ph_i0, oi0_v, ci0);
        for (int k = 0; k < 4; ++k) { oi0[k] = oi0_v[k]; }
    }
    const bool g5 = (g4 && magrathea_finite(oi0[0].v));
    const bool bm = (g5 && !(oi0[0].v > T(1 - 1E-15) * Mfit.v || oi0[2].v <= P0));
    aad::ad<T> ym[3];
    if (bm) {
        ym[0] = +oi0[1];
        ym[1] = +oi0[2];
        ym[2] = +oi0[3];
    }
    const int ph_i1 = bm ? magrathea_find_phase(1, oi0[2].v, oi0[3].v) : -1;
    const bool g6 = (bm && ph_i1 >= 0);
    aad::ad<T> rg_i1, rs_i1, h_i1, me_i1;
    aad::ad<T> oi1[4];
    T ci1[4];
    if (g6) {
        rg_i1 = T(-1);
        rs_i1 = eos_density(oi0[2].v, T1.v, rg_i1.v, ph_i1);
        h_i1 = aad::pow(oi0[1], T(4)) * oi0[2] / (T(1000 * G) * oi0[0]);
        me_i1 = aad::min(Mfit, (Mc + Mm) * T(ME));
        T ym_v[3];
        T oi1_v[4];
        for (int k = 0; k < 3; ++k) { ym_v[k] = ym[k].v; }
        integrate_layer(oi0[0].v, ym_v, h_i1.v, rs_i1.v, me_i1.v, Mtot.v, P0, ode_tol, 1, 1, ph_i1, oi1_v, ci1);
        for (int k = 0; k < 4; ++k) { oi1[k] = oi1_v[k]; }
    }
    const bool g7 = (g5 && (!bm || (g6 && magrathea_finite(oi1[0].v))));
    aad::ad<T> mi, Ri, Pi, Ti;
    if (g7) {
        if (bm) {
            mi = +oi1[0];
            Ri = +oi1[1];
            Pi = +oi1[2];
            Ti = +oi1[3];
        } else {
            mi = +oi0[0];
            Ri = +oi0[1];
            Pi = +oi0[2];
            Ti = +oi0[3];
        }
    }
    const T Mprev = g7 ? (bm ? ci1[1] : ci0[1]) : T(NAN);
    const T Tprev = g7 ? (bm ? ci1[3] : ci0[3]) : T(NAN);
    const bool be = (g7 && mi.v < T(0.999) * Mfit.v && Pi.v <= P0);
    aad::ad<T> Mlast_i, rlast_i, Ri2, Pi2, Ti2;
    if (g7) {
        if (be) {
            Mlast_i = +mi;
            rlast_i = +Ri;
            Ri2 = Ri * aad::cbrt(Mfit / Mlast_i);
            Pi2 = Pi - (Mfit - Mlast_i) * T(G) * Mlast_i / (T(4 * pi) * aad::pow(rlast_i, T(4)));
            Ti2 = (Tprev * (Mlast_i - Mfit) + Ti * (Mfit - Mprev)) / (Mlast_i - Mprev);
        } else {
            Ri2 = +Ri;
            Pi2 = +Pi;
            Ti2 = +Ti;
        }
    }
    const int ph_s = g7 ? magrathea_find_phase(1, P0, Tsurf) : -1;
    const bool g8 = (g7 && ph_s >= 0);
    const T rho_surf = g8 ? eos_density(P0, Tsurf, T(-1), ph_s) : T(NAN);
    const bool g9 = (g8 && magrathea_finite(rho_surf));
    aad::ad<T> yo[3];
    aad::ad<T> mo0, h_o0;
    if (g9) {
        yo[0] = +Rp;
        yo[1] = P0;
        yo[2] = Tsurf;
        mo0 = Mtot - Mtot;
        h_o0 = P0 * aad::pow(Rp, T(4)) / (T(1000 * G) * Mtot);
    }
    const int ph_o0 = g9 ? magrathea_find_phase(1, P0, Tsurf) : -1;
    const bool g10 = (g9 && ph_o0 >= 0);
    aad::ad<T> rs_o0, me_o0;
    aad::ad<T> oo0[4];
    T co0[4];
    if (g10) {
        rs_o0 = eos_density(P0, Tsurf, T(-1), ph_o0);
        me_o0 = aad::min(Mtot - Mfit, Mm * T(ME));
        T yo_v[3];
        T oo0_v[4];
        for (int k = 0; k < 3; ++k) { yo_v[k] = yo[k].v; }
        integrate_layer(mo0.v, yo_v, h_o0.v, rs_o0.v, me_o0.v, Mtot.v, T(P_max), ode_tol, -1, 1, ph_o0, oo0_v, co0);
        for (int k = 0; k < 4; ++k) { oo0[k] = oo0_v[k]; }
    }
    const bool g11 = (g10 && magrathea_finite(oo0[0].v));
    const bool bc = (g11 && !(oo0[0].v > T(1 - 1E-15) * (Mtot.v - Mfit.v) || oo0[2].v >= T(P_max)));
    aad::ad<T> yc[3];
    if (bc) {
        yc[0] = +oo0[1];
        yc[1] = +oo0[2];
        yc[2] = +oo0[3];
    }
    const int ph_o1 = bc ? magrathea_find_phase(0, oo0[2].v, oo0[3].v) : -1;
    const bool g12 = (bc && ph_o1 >= 0);
    aad::ad<T> rg_o1, rs_o1, h_o1, me_o1;
    aad::ad<T> oo1[4];
    T co1[4];
    if (g12) {
        rg_o1 = T(-1);
        rs_o1 = eos_density(oo0[2].v, oo0[3].v, rg_o1.v, ph_o1);
        h_o1 = aad::pow(oo0[1], T(4)) * oo0[2] / (T(1000 * G) * (Mtot - oo0[0]));
        me_o1 = aad::min(Mtot - Mfit, Mtot);
        T yc_v[3];
        T oo1_v[4];
        for (int k = 0; k < 3; ++k) { yc_v[k] = yc[k].v; }
        integrate_layer(oo0[0].v, yc_v, h_o1.v, rs_o1.v, me_o1.v, Mtot.v, T(P_max), ode_tol, -1, 0, ph_o1, oo1_v, co1);
        for (int k = 0; k < 4; ++k) { oo1[k] = oo1_v[k]; }
    }
    const bool g13 = (g11 && (!bc || (g12 && magrathea_finite(oo1[0].v))));
    aad::ad<T> mo, Ro, Po, To;
    if (g13) {
        if (bc) {
            mo = +oo1[0];
            Ro = +oo1[1];
            Po = +oo1[2];
            To = +oo1[3];
        } else {
            mo = +oo0[0];
            Ro = +oo0[1];
            Po = +oo0[2];
            To = +oo0[3];
        }
    }
    const T Mnext = g13 ? (bc ? co1[1] : co0[1]) : T(NAN);
    const T Pnext = g13 ? (bc ? co1[2] : co0[2]) : T(NAN);
    const T Tnext = g13 ? (bc ? co1[3] : co0[3]) : T(NAN);
    const bool bx = (g13 && mo.v < T(0.999) * (Mtot.v - Mfit.v) && Po.v > T(9E14));
    aad::ad<T> Mlast_o, Ro2, Po2, To2;
    if (g13) {
        if (bx) {
            Mlast_o = Mtot - mo;
            Ro2 = aad::cbrt(aad::pow(Ro, T(3)) - T(3) * (Mtot - mo - Mfit) / T(4 * pi));
            Po2 = (Pnext * (Mlast_o - Mfit) + Po * (Mfit - Mnext)) / (Mlast_o - Mnext);
            To2 = (Tnext * (Mlast_o - Mfit) + To * (Mfit - Mnext)) / (Mlast_o - Mnext);
        } else {
            Ro2 = +Ro;
            Po2 = +Po;
            To2 = +To;
        }
    }
    if (g13) {
        F[0] = (Ri2 - Ro2) / (Ri2 + Ro2);
        F[1] = (Pi2 - Po2) / (Pi2 + Po2);
        F[2] = (Ti2 - To2) / (Ti2 + To2);
    } else {
        F[0] = T(NAN);
        F[1] = T(NAN);
        F[2] = T(NAN);
    }
    // ---- reverse sweep ----
    if (g13) {
        adj(F[2]) = (Ti2 - To2) / (Ti2 + To2);
        adj(F[1]) = (Pi2 - Po2) / (Pi2 + Po2);
        adj(F[0]) = (Ri2 - Ro2) / (Ri2 + Ro2);
    } else {
        adj(F[2]) = T(NAN);
        adj(F[1]) = T(NAN);
        adj(F[0]) = T(NAN);
    }
    if (g13) {
        if (bx) {
            adj(To2) = (Tnext * (Mlast_o - Mfit) + To * (Mfit - Mnext)) / (Mlast_o - Mnext);
            adj(Po2) = (Pnext * (Mlast_o - Mfit) + Po * (Mfit - Mnext)) / (Mlast_o - Mnext);
            adj(Ro2) = aad::cbrt(aad::pow(Ro, T(3)) - T(3) * (Mtot - mo - Mfit) / T(4 * pi));
            adj(Mlast_o) = Mtot - mo;
        } else {
            adj(To2) = +To;
            adj(Po2) = +Po;
            adj(Ro2) = +Ro;
        }
    }
    if (g13) {
        if (bc) {
            adj(To) = +oo1[3];
            adj(Po) = +oo1[2];
            adj(Ro) = +oo1[1];
            adj(mo) = +oo1[0];
        } else {
            adj(To) = +oo0[3];
            adj(Po) = +oo0[2];
            adj(Ro) = +oo0[1];
            adj(mo) = +oo0[0];
        }
    }
    if (g12) {
        integrate_layer_adj(oo0[0], yc, h_o1, rs_o1, me_o1, Mtot, T(P_max), ode_tol, -1, 0, ph_o1, oo1, co1);
        adj(me_o1) = aad::min(Mtot - Mfit, Mtot);
        adj(h_o1) = aad::pow(oo0[1], T(4)) * oo0[2] / (T(1000 * G) * (Mtot - oo0[0]));
        eos_density_adj(oo0[2], oo0[3], rg_o1, ph_o1, rs_o1);
        adj(rg_o1) = T(-1);
    }
    if (bc) {
        adj(yc[2]) = +oo0[3];
        adj(yc[1]) = +oo0[2];
        adj(yc[0]) = +oo0[1];
    }
    if (g10) {
        integrate_layer_adj(mo0, yo, h_o0, rs_o0, me_o0, Mtot, T(P_max), ode_tol, -1, 1, ph_o0, oo0, co0);
        adj(me_o0) = aad::min(Mtot - Mfit, Mm * T(ME));
        adj(rs_o0) = eos_density(P0, Tsurf, T(-1), ph_o0);
    }
    if (g9) {
        adj(h_o0) = P0 * aad::pow(Rp, T(4)) / (T(1000 * G) * Mtot);
        adj(mo0) = Mtot - Mtot;
        adj(yo[2]) = Tsurf;
        adj(yo[1]) = P0;
        adj(yo[0]) = +Rp;
    }
    if (g7) {
        if (be) {
            adj(Ti2) = (Tprev * (Mlast_i - Mfit) + Ti * (Mfit - Mprev)) / (Mlast_i - Mprev);
            adj(Pi2) = Pi - (Mfit - Mlast_i) * T(G) * Mlast_i / (T(4 * pi) * aad::pow(rlast_i, T(4)));
            adj(Ri2) = Ri * aad::cbrt(Mfit / Mlast_i);
            adj(rlast_i) = +Ri;
            adj(Mlast_i) = +mi;
        } else {
            adj(Ti2) = +Ti;
            adj(Pi2) = +Pi;
            adj(Ri2) = +Ri;
        }
    }
    if (g7) {
        if (bm) {
            adj(Ti) = +oi1[3];
            adj(Pi) = +oi1[2];
            adj(Ri) = +oi1[1];
            adj(mi) = +oi1[0];
        } else {
            adj(Ti) = +oi0[3];
            adj(Pi) = +oi0[2];
            adj(Ri) = +oi0[1];
            adj(mi) = +oi0[0];
        }
    }
    if (g6) {
        integrate_layer_adj(oi0[0], ym, h_i1, rs_i1, me_i1, Mtot, P0, ode_tol, 1, 1, ph_i1, oi1, ci1);
        adj(me_i1) = aad::min(Mfit, (Mc + Mm) * T(ME));
        adj(h_i1) = aad::pow(oi0[1], T(4)) * oi0[2] / (T(1000 * G) * oi0[0]);
        eos_density_adj(oi0[2], T1, rg_i1, ph_i1, rs_i1);
        adj(rg_i1) = T(-1);
    }
    if (bm) {
        adj(ym[2]) = +oi0[3];
        adj(ym[1]) = +oi0[2];
        adj(ym[0]) = +oi0[1];
    }
    if (g4) {
        integrate_layer_adj(M1, yi, h_i0, rs_i0, me_i0, Mtot, P0, ode_tol, 1, 0, ph_i0, oi0, ci0);
        adj(me_i0) = aad::min(Mfit, Mc * T(ME));
        adj(h_i0) = T(0.25) * M1;
        eos_density_adj(P1, T1, rg_i0, ph_i0, rs_i0);
        adj(rg_i0) = T(-1);
    }
    if (g3) {
        adj(yi[2]) = +T1;
        adj(yi[1]) = +P1;
        adj(yi[0]) = +r1;
    }
    if (g2) {
        adj(T1) = Tc + dTdP * (P1 / T(1E10) - Pc / T(1E10));
        adj(dTdP) = -Vc * dTdV / (rho_s * dPs);
        eos_dP_adj(rho_s, Tc, ph_c, 0, dPs);
        adj(dTdV) = -gam * Tc / Vc;
        adj(gam) = T(gammainf) + T(gamma0 - gammainf) * aad::pow(Vc / T(V0), T(beta));
        adj(Vc) = T(mmol) / rho_s;
        eos_density_adj(Pc_b, Tc, rho_g, ph_c, rho_s);
        adj(Pc_b) = Pc_GPa * T(1E10);
        adj(Pc_GPa) = Pc / T(1E10);
        if (bg) {
            adj(rho_g) = T(mmol / V0) + P1 / T(1E13);
        } else {
            adj(rho_g) = +rho_c;
        }
        adj(P1) = Pc - T(2 * pi * G) * ((rho_c * r1) * (rho_c * r1)) / T(3.);
        adj(r1) = aad::cbrt(T(3) * M1 / (T(4 * pi) * rho_c));
        adj(M1) = aad::min(T(1E14), T(0.9) * Mc * T(ME));
    }
    if (g1) {
        eos_density_adj(Pc, Tc, rg_c, ph_c, rho_c);
        adj(rg_c) = T(-1);
    }
    if (bf) {
        adj(Mfit) = Mfit0 + T(2E-4) * Mtot;
    } else {
        adj(Mfit) = +Mfit0;
    }
    adj(Mfit0) = T(0.2) * Mtot;
    adj(Mtot) = (Mc + Mm) * T(ME);
    adj(Mm) = (T(1) - fc) * M;
    adj(Mc) = fc * M;
}
