// src/adjoint/shot_residual_adj.hpp — adjoint of src/forward/tierC/shot_residual.hpp::shot_residual (derived via
// derive-adjoint). Host only (AAD_HOST, registry profile = "host"): it calls integrate_layer_adj. Rp, Pc, Tc, M and fc are
// differentiated inputs; Tsurf, P0 and ode_tol are R7 constants (plain T) in their forward positions; F[0..2] are pure
// output slots (§4 array parameter), each written once on every path (the forward's initial NaN fill is the failure arm
// of the final block, R1). No loops in the body (R5 n/a: the loops live in the callees).
// SSA. Overwritten forward locals are renamed: Mfit0/Mfit1 (fitting mass before/after the fitting_method shift),
// rho_g0/rho_g1 (density guess), mi1/Ri1/Pi1/Ti1 after the core call, mi2/Ri2/Pi2/Ti2 after the optional mantle call (value
// copies +x on the arm that skips it), Ri3/Pi3/Ti3 after the optional extrapolation; outside-in mo1/Ro1/Po1/To1,
// mo2/Ro2/Po2/To2, Ro3/Po3/To3 likewise; the block-local Mlast/rlast become Mlast_i, rlast_i, Mlast_o. Each integrate_layer
// call has its own output slots oi0, oi1, oo0, oo1 and non-differentiated outputs ci0, ci1, co0, co1 (plain T, R7);
// Mprev*/Tprev*/Mnext*/Pnext*/Tnext* are plain T (R7), as the forward's S(ctl[k]) carries no derivative. Argument
// expressions of composite calls are SSA locals (Pc_P, h_i0, me_i0, h_i1, me_i1, h_o0, me_o0, h_o1, me_o1); the constant
// density guess S(-1) and the outside-in start state (P0, Tsurf, rs_o0) are ad<T> locals with a dead adjoint, forced by the
// callees' ad<T>& parameters (cm1a..cm1d, yo[1], yo[2], rs_o0; integrate_layer_adj precedent ha[i] = T(hn[i])), assigned
// from plain T and mirrored as adj(x) = <same plain T>. rho_surf and rs_o0_v are plain T (R7): computed on constants only;
// rho1_v (the adiabatic-step density) is plain T (R7): it feeds only the finiteness predicate b3, so its adjoint is zero.
// Early returns: each guard is a cumulative recorded bool (b1..b13, R4) and the rest of the body runs in blocks guarded by
// them; the mantle/core second-layer branches are bm/bk and bc/bl (taken / skipped, both implying the guard before), the
// extrapolations bx/by, the Mfit shift bf, the density-guess reset bg. Composite calls (§4): eos_density, eos_dP and
// integrate_layer on values in the forward sweep (integrate_layer with plain-T value views of its array arguments, R7,
// forward sweep only, no mirror; rkf45_step_adj precedent), their _adj on the ad<T> objects at the mirrored positions.
// magrathea_find_phase and magrathea_finite are control functions on values (R7), never mirrored.
#pragma once
#include <cmath>
#include <aad/aad.hpp>
#include "src/forward/tierC/eos_dP.hpp"
#include "src/forward/tierC/eos_density.hpp"
#include "src/forward/tierC/integrate_layer.hpp"
#include "src/forward/tierC/magrathea_params.hpp"
#include "src/adjoint/eos_dP_adj.hpp"
#include "src/adjoint/eos_density_adj.hpp"
#include "src/adjoint/integrate_layer_adj.hpp"

template <class T>
AAD_HOST void shot_residual_adj(aad::ad<T>& Rp, aad::ad<T>& Pc, aad::ad<T>& Tc, aad::ad<T>& M, aad::ad<T>& fc, T Tsurf,
                                T P0, T ode_tol, aad::ad<T> (&F)[3]) {
    // TBR: Mc (stmt 1) live; Mm (stmt 2) live; Mtot (stmt 3) live; Mfit0 (stmt 4) live; bf recorded once (R4); Mfit1 (stmt 5) live; ph_c control integer (R7); b1 recorded once (R4); mmol plain-T R7 constant; V0 plain-T R7 constant; gamma0 plain-T R7 constant; beta plain-T R7 constant; gammainf plain-T R7 constant; cm1a (stmt 6) live, dead adjoint; rho_c (stmt 7) live, recomputed identically by eos_density_adj; b2 recorded once (R4); M1 (stmt 8) live; r1 (stmt 9) live; P1 (stmt 10) live; rho_g0 (stmt 11) live; bg recorded once (R4); rho_g1 (stmt 12) live; Pc_GPa (stmt 13) live; Pc_P (stmt 14) live; rho_s (stmt 15) live, recomputed identically by eos_density_adj; Vc (stmt 16) live; gam (stmt 17) live; dTdV (stmt 18) live; dPs (stmt 19) live, recomputed identically by eos_dP_adj; dTdP (stmt 20) live; T1 (stmt 21) live; rho1_v plain-T R7, predicate only; b3 recorded once (R4); yi[j] (stmt 22) live; ph_i0 control integer (R7); b4 recorded once (R4); cm1b (stmt 23) live, dead adjoint; rs_i0 (stmt 24) live, recomputed identically by eos_density_adj; h_i0 (stmt 25) live; me_i0 (stmt 26) live; yi_v[j] plain-T value view (R7), forward sweep only; oi0_v[j] plain-T value view (R7), forward sweep only; oi0[j] (stmt 27) live, recomputed identically by integrate_layer_adj; ci0[j] plain-T R7, not differentiated; mi1 (stmt 28) live; Ri1 (stmt 28) live; Pi1 (stmt 28) live; Ti1 (stmt 28) live; Mprev1 plain-T R7; Tprev1 plain-T R7; b5 recorded once (R4); bm recorded once (R4); bk recorded once (R4); ym[j] (stmt 29) live; ph_i1 control integer (R7); b6 recorded once (R4); cm1c (stmt 30) live, dead adjoint; rs_i1 (stmt 31) live, recomputed identically by eos_density_adj; h_i1 (stmt 32) live; me_i1 (stmt 33) live; ym_v[j] plain-T value view (R7), forward sweep only; oi1_v[j] plain-T value view (R7), forward sweep only; oi1[j] (stmt 34) live, recomputed identically by integrate_layer_adj; ci1[j] plain-T R7, not differentiated; mi2 (stmts 35, 36) live; Ri2 (stmts 35, 36) live; Pi2 (stmts 35, 36) live; Ti2 (stmts 35, 36) live; Mprev2 plain-T R7; Tprev2 plain-T R7; b7 recorded once (R4); bx recorded once (R4); Mlast_i (stmt 37) live; rlast_i (stmt 38) live; Ri3 (stmts 39, 42) live; Pi3 (stmts 40, 43) live; Ti3 (stmts 41, 44) live; ph_s control integer (R7); b8 recorded once (R4); rho_surf plain-T R7, predicate only; b9 recorded once (R4); yo[j] (stmt 45) live, yo[1] and yo[2] dead adjoint; mo0 (stmt 46) live; h_o0 (stmt 47) live; ph_o0 control integer (R7); b10 recorded once (R4); rs_o0_v plain-T R7; rs_o0 (stmt 48) live, dead adjoint; me_o0 (stmt 49) live; yo_v[j] plain-T value view (R7), forward sweep only; oo0_v[j] plain-T value view (R7), forward sweep only; oo0[j] (stmt 50) live, recomputed identically by integrate_layer_adj; co0[j] plain-T R7, not differentiated; mo1 (stmt 51) live; Ro1 (stmt 51) live; Po1 (stmt 51) live; To1 (stmt 51) live; Mnext1 plain-T R7; Pnext1 plain-T R7; Tnext1 plain-T R7; b11 recorded once (R4); bc recorded once (R4); bl recorded once (R4); yc[j] (stmt 52) live; ph_o1 control integer (R7); b12 recorded once (R4); cm1d (stmt 53) live, dead adjoint; rs_o1 (stmt 54) live, recomputed identically by eos_density_adj; h_o1 (stmt 55) live; me_o1 (stmt 56) live; yc_v[j] plain-T value view (R7), forward sweep only; oo1_v[j] plain-T value view (R7), forward sweep only; oo1[j] (stmt 57) live, recomputed identically by integrate_layer_adj; co1[j] plain-T R7, not differentiated; mo2 (stmts 58, 59) live; Ro2 (stmts 58, 59) live; Po2 (stmts 58, 59) live; To2 (stmts 58, 59) live; Mnext2 plain-T R7; Pnext2 plain-T R7; Tnext2 plain-T R7; b13 recorded once (R4); by recorded once (R4); Mlast_o (stmt 60) live; Ro3 (stmts 61, 64) live; Po3 (stmts 62, 65) live; To3 (stmts 63, 66) live
    // ARGS: Rp private; Pc private; Tc private; M private; fc private; F private
    // ---- forward sweep ----
    constexpr double pi = 3.14159265359;   // MAGRATHEA define.h
    constexpr double G = 6.67384E-8;       // cgs
    constexpr double ME = 5.9722E27;       // Earth mass, g
    constexpr double P_max = 1E15;         // outside-in stop pressure, microbar
    constexpr double mFe = 55.845;         // molar mass, g/mol
    aad::ad<T> Mc, Mm, Mtot, Mfit0, Mfit1;
    aad::ad<T> cm1a, rho_c, M1, r1, P1, rho_g0, rho_g1, Pc_GPa, Pc_P, rho_s, Vc, gam, dTdV, dPs, dTdP, T1;
    aad::ad<T> yi[3], cm1b, rs_i0, h_i0, me_i0, oi0[4], mi1, Ri1, Pi1, Ti1;
    aad::ad<T> ym[3], cm1c, rs_i1, h_i1, me_i1, oi1[4], mi2, Ri2, Pi2, Ti2;
    aad::ad<T> Mlast_i, rlast_i, Ri3, Pi3, Ti3;
    aad::ad<T> yo[3], mo0, h_o0, rs_o0, me_o0, oo0[4], mo1, Ro1, Po1, To1;
    aad::ad<T> yc[3], cm1d, rs_o1, h_o1, me_o1, oo1[4], mo2, Ro2, Po2, To2;
    aad::ad<T> Mlast_o, Ro3, Po3, To3;
    T yi_v[3], ym_v[3], yo_v[3], yc_v[3];
    T oi0_v[4], oi1_v[4], oo0_v[4], oo1_v[4];
    T ci0[4], ci1[4], co0[4], co1[4];
    T Mprev1 = T(0), Tprev1 = T(0), Mprev2 = T(0), Tprev2 = T(0);
    T Mnext1 = T(0), Pnext1 = T(0), Tnext1 = T(0), Mnext2 = T(0), Pnext2 = T(0), Tnext2 = T(0);
    T rho1_v = T(0), rho_surf = T(0), rs_o0_v = T(0);
    int ph_c = -1, ph_i0 = -1, ph_i1 = -1, ph_s = -1, ph_o0 = -1, ph_o1 = -1;
    double mmol, V0, gamma0, beta, gammainf;   // core phases (EOSlist.cpp)
    // layer masses and fitting mass (fitting_method)
    Mc = fc * M;
    Mm = (T(1) - fc) * M;
    Mtot = (Mc + Mm) * T(ME);
    Mfit0 = T(0.2) * Mtot;
    const bool bf = (aad::abs(Mc.v * T(ME) - Mfit0.v) / Mtot.v < T(1E-4) && Mm.v * T(ME) > T(5E-4) * Mtot.v);
    if (bf) { Mfit1 = Mfit0 + T(2E-4) * Mtot; } else { Mfit1 = +Mfit0; }
    // ---- inside-out: centre and central ball ----
    ph_c = magrathea_find_phase(0, Pc.v, Tc.v);
    const bool b1 = (ph_c >= 0);
    if (b1) {
        switch (ph_c) {
        case 0: mmol = mFe; V0 = mFe / 8.43; gamma0 = 2.09; beta = 1.01; gammainf = 0.0500; break;   // Fe hcp (Smith)
        case 1: mmol = mFe; V0 = 7.957; gamma0 = 2.033; beta = 1.168; gammainf = 0; break;          // Fe liquid (Dorogokupets)
        default: mmol = NAN; V0 = NAN; gamma0 = NAN; beta = NAN; gammainf = NAN; break;
        }
        cm1a = T(-1);
        rho_c = eos_density(Pc.v, Tc.v, cm1a.v, ph_c);
    }
    const bool b2 = b1 && magrathea_finite(rho_c.v);
    const bool bg = b2 && (rho_c.v < T(0.01) || !magrathea_finite(rho_c.v));
    if (b2) {
        M1 = aad::min(T(1E14), T(0.9) * Mc * T(ME));
        r1 = aad::cbrt(T(3) * M1 / (T(4 * pi) * rho_c));
        P1 = Pc - T(2 * pi * G) * ((rho_c * r1) * (rho_c * r1)) / T(3.);
        rho_g0 = +rho_c;
        if (bg) { rho_g1 = T(mmol / V0) + P1 / T(1E13); } else { rho_g1 = +rho_g0; }
        Pc_GPa = Pc / T(1E10);
        Pc_P = Pc_GPa * T(1E10);
        rho_s = eos_density(Pc_P.v, Tc.v, rho_g1.v, ph_c);
        Vc = T(mmol) / rho_s;
        gam = T(gammainf) + T(gamma0 - gammainf) * aad::pow(Vc / T(V0), T(beta));
        dTdV = -gam * Tc / Vc;
        dPs = eos_dP(rho_s.v, Tc.v, ph_c, 0);
        dTdP = -Vc * dTdV / (rho_s * dPs);
        T1 = Tc + dTdP * (P1 / T(1E10) - Pc / T(1E10));
        rho1_v = eos_density(P1.v, T1.v, rho_s.v, ph_c);
    }
    const bool b3 = b2 && magrathea_finite(rho1_v) && magrathea_finite(T1.v);
    // ---- inside-out: core, then the mantle if the fitting mass lies there ----
    if (b3) {
        yi[0] = +r1;
        yi[1] = +P1;
        yi[2] = +T1;
        ph_i0 = magrathea_find_phase(0, P1.v, T1.v);
    }
    const bool b4 = b3 && (ph_i0 >= 0);
    if (b4) {
        cm1b = T(-1);
        rs_i0 = eos_density(P1.v, T1.v, cm1b.v, ph_i0);
        h_i0 = T(0.25) * M1;
        me_i0 = aad::min(Mfit1, Mc * T(ME));
        for (int j = 0; j < 3; ++j) { yi_v[j] = yi[j].v; }
        integrate_layer(M1.v, yi_v, h_i0.v, rs_i0.v, me_i0.v, Mtot.v, P0, ode_tol, 1, 0, ph_i0, oi0_v, ci0);
        for (int j = 0; j < 4; ++j) { oi0[j] = oi0_v[j]; }
        mi1 = +oi0[0];
        Ri1 = +oi0[1];
        Pi1 = +oi0[2];
        Ti1 = +oi0[3];
        Mprev1 = ci0[1];
        Tprev1 = ci0[3];
    }
    const bool b5 = b4 && magrathea_finite(mi1.v);
    const bool bm = b5 && !(mi1.v > T(1 - 1E-15) * Mfit1.v || Pi1.v <= P0);
    const bool bk = b5 && !bm;
    if (bm) {
        ym[0] = +Ri1;
        ym[1] = +Pi1;
        ym[2] = +Ti1;
        ph_i1 = magrathea_find_phase(1, Pi1.v, Ti1.v);
    }
    const bool b6 = bm && (ph_i1 >= 0);
    if (b6) {
        // MAGRATHEA starts this density at the temperature of the central ball, not at Ti
        cm1c = T(-1);
        rs_i1 = eos_density(Pi1.v, T1.v, cm1c.v, ph_i1);
        h_i1 = aad::pow(Ri1, T(4)) * Pi1 / (T(1000 * G) * mi1);
        me_i1 = aad::min(Mfit1, (Mc + Mm) * T(ME));
        for (int j = 0; j < 3; ++j) { ym_v[j] = ym[j].v; }
        integrate_layer(mi1.v, ym_v, h_i1.v, rs_i1.v, me_i1.v, Mtot.v, P0, ode_tol, 1, 1, ph_i1, oi1_v, ci1);
        for (int j = 0; j < 4; ++j) { oi1[j] = oi1_v[j]; }
        mi2 = +oi1[0];
        Ri2 = +oi1[1];
        Pi2 = +oi1[2];
        Ti2 = +oi1[3];
        Mprev2 = ci1[1];
        Tprev2 = ci1[3];
    }
    if (bk) {
        mi2 = +mi1;
        Ri2 = +Ri1;
        Pi2 = +Pi1;
        Ti2 = +Ti1;
        Mprev2 = Mprev1;
        Tprev2 = Tprev1;
    }
    const bool b7 = bk || (b6 && magrathea_finite(mi2.v));
    const bool bx = b7 && (mi2.v < T(0.999) * Mfit1.v && Pi2.v <= P0);
    if (b7) {
        if (bx) {
            // pressure reached P0 before the fitting mass: extrapolate to it
            Mlast_i = +mi2;
            rlast_i = +Ri2;
            Ri3 = Ri2 * aad::cbrt(Mfit1 / Mlast_i);
            Pi3 = Pi2 - (Mfit1 - Mlast_i) * T(G) * Mlast_i / (T(4 * pi) * aad::pow(rlast_i, T(4)));
            Ti3 = (Tprev2 * (Mlast_i - Mfit1) + Ti2 * (Mfit1 - Mprev2)) / (Mlast_i - Mprev2);
        } else {
            Ri3 = +Ri2;
            Pi3 = +Pi2;
            Ti3 = +Ti2;
        }
        // ---- outside-in: surface, mantle, then the core if the fitting mass lies there ----
        ph_s = magrathea_find_phase(1, P0, Tsurf);
    }
    const bool b8 = b7 && (ph_s >= 0);
    if (b8) { rho_surf = eos_density(P0, Tsurf, T(-1), ph_s); }
    const bool b9 = b8 && magrathea_finite(rho_surf);
    if (b9) {
        yo[0] = +Rp;
        yo[1] = P0;
        yo[2] = Tsurf;
        mo0 = Mtot - Mtot;
        h_o0 = P0 * aad::pow(Rp, T(4)) / (T(1000 * G) * Mtot);
        ph_o0 = magrathea_find_phase(1, P0, Tsurf);
    }
    const bool b10 = b9 && (ph_o0 >= 0);
    if (b10) {
        rs_o0_v = eos_density(P0, Tsurf, T(-1), ph_o0);
        rs_o0 = rs_o0_v;
        me_o0 = aad::min(Mtot - Mfit1, Mm * T(ME));
        for (int j = 0; j < 3; ++j) { yo_v[j] = yo[j].v; }
        integrate_layer(mo0.v, yo_v, h_o0.v, rs_o0.v, me_o0.v, Mtot.v, T(P_max), ode_tol, -1, 1, ph_o0, oo0_v, co0);
        for (int j = 0; j < 4; ++j) { oo0[j] = oo0_v[j]; }
        mo1 = +oo0[0];
        Ro1 = +oo0[1];
        Po1 = +oo0[2];
        To1 = +oo0[3];
        Mnext1 = co0[1];
        Pnext1 = co0[2];
        Tnext1 = co0[3];
    }
    const bool b11 = b10 && magrathea_finite(mo1.v);
    const bool bc = b11 && !(mo1.v > T(1 - 1E-15) * (Mtot.v - Mfit1.v) || Po1.v >= T(P_max));
    const bool bl = b11 && !bc;
    if (bc) {
        yc[0] = +Ro1;
        yc[1] = +Po1;
        yc[2] = +To1;
        ph_o1 = magrathea_find_phase(0, Po1.v, To1.v);
    }
    const bool b12 = bc && (ph_o1 >= 0);
    if (b12) {
        cm1d = T(-1);
        rs_o1 = eos_density(Po1.v, To1.v, cm1d.v, ph_o1);
        h_o1 = aad::pow(Ro1, T(4)) * Po1 / (T(1000 * G) * (Mtot - mo1));
        me_o1 = aad::min(Mtot - Mfit1, Mtot);
        for (int j = 0; j < 3; ++j) { yc_v[j] = yc[j].v; }
        integrate_layer(mo1.v, yc_v, h_o1.v, rs_o1.v, me_o1.v, Mtot.v, T(P_max), ode_tol, -1, 0, ph_o1, oo1_v, co1);
        for (int j = 0; j < 4; ++j) { oo1[j] = oo1_v[j]; }
        mo2 = +oo1[0];
        Ro2 = +oo1[1];
        Po2 = +oo1[2];
        To2 = +oo1[3];
        Mnext2 = co1[1];
        Pnext2 = co1[2];
        Tnext2 = co1[3];
    }
    if (bl) {
        mo2 = +mo1;
        Ro2 = +Ro1;
        Po2 = +Po1;
        To2 = +To1;
        Mnext2 = Mnext1;
        Pnext2 = Pnext1;
        Tnext2 = Tnext1;
    }
    const bool b13 = bl || (b12 && magrathea_finite(mo2.v));
    const bool by = b13 && (mo2.v < T(0.999) * (Mtot.v - Mfit1.v) && Po2.v > T(9E14));
    if (b13) {
        if (by) {
            // radius reached 0 before the fitting mass: extrapolate to it
            Mlast_o = Mtot - mo2;   // enclosed mass of the last grid point, as MAGRATHEA stores it
            Ro3 = aad::cbrt(aad::pow(Ro2, T(3)) - T(3) * (Mtot - mo2 - Mfit1) / T(4 * pi));
            Po3 = (Pnext2 * (Mlast_o - Mfit1) + Po2 * (Mfit1 - Mnext2)) / (Mlast_o - Mnext2);
            To3 = (Tnext2 * (Mlast_o - Mfit1) + To2 * (Mfit1 - Mnext2)) / (Mlast_o - Mnext2);
        } else {
            Ro3 = +Ro2;
            Po3 = +Po2;
            To3 = +To2;
        }
        F[0] = (Ri3 - Ro3) / (Ri3 + Ro3);
        F[1] = (Pi3 - Po3) / (Pi3 + Po3);
        F[2] = (Ti3 - To3) / (Ti3 + To3);
    } else {
        for (int j = 0; j < 3; ++j) { F[j] = T(NAN); }
    }
    // ---- reverse sweep ----
    if (b13) {
        adj(F[2]) = (Ti3 - To3) / (Ti3 + To3);
        adj(F[1]) = (Pi3 - Po3) / (Pi3 + Po3);
        adj(F[0]) = (Ri3 - Ro3) / (Ri3 + Ro3);
        if (by) {
            adj(To3) = (Tnext2 * (Mlast_o - Mfit1) + To2 * (Mfit1 - Mnext2)) / (Mlast_o - Mnext2);
            adj(Po3) = (Pnext2 * (Mlast_o - Mfit1) + Po2 * (Mfit1 - Mnext2)) / (Mlast_o - Mnext2);
            adj(Ro3) = aad::cbrt(aad::pow(Ro2, T(3)) - T(3) * (Mtot - mo2 - Mfit1) / T(4 * pi));
            adj(Mlast_o) = Mtot - mo2;
        } else {
            adj(To3) = +To2;
            adj(Po3) = +Po2;
            adj(Ro3) = +Ro2;
        }
    } else {
        for (int j = 2; j >= 0; --j) { adj(F[j]) = T(NAN); }
    }
    if (bl) {
        adj(To2) = +To1;
        adj(Po2) = +Po1;
        adj(Ro2) = +Ro1;
        adj(mo2) = +mo1;
    }
    if (b12) {
        adj(To2) = +oo1[3];
        adj(Po2) = +oo1[2];
        adj(Ro2) = +oo1[1];
        adj(mo2) = +oo1[0];
        integrate_layer_adj(mo1, yc, h_o1, rs_o1, me_o1, Mtot, T(P_max), ode_tol, -1, 0, ph_o1, oo1, co1);
        adj(me_o1) = aad::min(Mtot - Mfit1, Mtot);
        adj(h_o1) = aad::pow(Ro1, T(4)) * Po1 / (T(1000 * G) * (Mtot - mo1));
        eos_density_adj(Po1, To1, cm1d, ph_o1, rs_o1);
        adj(cm1d) = T(-1);
    }
    if (bc) {
        adj(yc[2]) = +To1;
        adj(yc[1]) = +Po1;
        adj(yc[0]) = +Ro1;
    }
    if (b10) {
        adj(To1) = +oo0[3];
        adj(Po1) = +oo0[2];
        adj(Ro1) = +oo0[1];
        adj(mo1) = +oo0[0];
        integrate_layer_adj(mo0, yo, h_o0, rs_o0, me_o0, Mtot, T(P_max), ode_tol, -1, 1, ph_o0, oo0, co0);
        adj(me_o0) = aad::min(Mtot - Mfit1, Mm * T(ME));
        adj(rs_o0) = rs_o0_v;
    }
    if (b9) {
        adj(h_o0) = P0 * aad::pow(Rp, T(4)) / (T(1000 * G) * Mtot);
        adj(mo0) = Mtot - Mtot;
        adj(yo[2]) = Tsurf;
        adj(yo[1]) = P0;
        adj(yo[0]) = +Rp;
    }
    if (b7) {
        if (bx) {
            adj(Ti3) = (Tprev2 * (Mlast_i - Mfit1) + Ti2 * (Mfit1 - Mprev2)) / (Mlast_i - Mprev2);
            adj(Pi3) = Pi2 - (Mfit1 - Mlast_i) * T(G) * Mlast_i / (T(4 * pi) * aad::pow(rlast_i, T(4)));
            adj(Ri3) = Ri2 * aad::cbrt(Mfit1 / Mlast_i);
            adj(rlast_i) = +Ri2;
            adj(Mlast_i) = +mi2;
        } else {
            adj(Ti3) = +Ti2;
            adj(Pi3) = +Pi2;
            adj(Ri3) = +Ri2;
        }
    }
    if (bk) {
        adj(Ti2) = +Ti1;
        adj(Pi2) = +Pi1;
        adj(Ri2) = +Ri1;
        adj(mi2) = +mi1;
    }
    if (b6) {
        adj(Ti2) = +oi1[3];
        adj(Pi2) = +oi1[2];
        adj(Ri2) = +oi1[1];
        adj(mi2) = +oi1[0];
        integrate_layer_adj(mi1, ym, h_i1, rs_i1, me_i1, Mtot, P0, ode_tol, 1, 1, ph_i1, oi1, ci1);
        adj(me_i1) = aad::min(Mfit1, (Mc + Mm) * T(ME));
        adj(h_i1) = aad::pow(Ri1, T(4)) * Pi1 / (T(1000 * G) * mi1);
        eos_density_adj(Pi1, T1, cm1c, ph_i1, rs_i1);
        adj(cm1c) = T(-1);
    }
    if (bm) {
        adj(ym[2]) = +Ti1;
        adj(ym[1]) = +Pi1;
        adj(ym[0]) = +Ri1;
    }
    if (b4) {
        adj(Ti1) = +oi0[3];
        adj(Pi1) = +oi0[2];
        adj(Ri1) = +oi0[1];
        adj(mi1) = +oi0[0];
        integrate_layer_adj(M1, yi, h_i0, rs_i0, me_i0, Mtot, P0, ode_tol, 1, 0, ph_i0, oi0, ci0);
        adj(me_i0) = aad::min(Mfit1, Mc * T(ME));
        adj(h_i0) = T(0.25) * M1;
        eos_density_adj(P1, T1, cm1b, ph_i0, rs_i0);
        adj(cm1b) = T(-1);
    }
    if (b3) {
        adj(yi[2]) = +T1;
        adj(yi[1]) = +P1;
        adj(yi[0]) = +r1;
    }
    if (b2) {
        adj(T1) = Tc + dTdP * (P1 / T(1E10) - Pc / T(1E10));
        adj(dTdP) = -Vc * dTdV / (rho_s * dPs);
        eos_dP_adj(rho_s, Tc, ph_c, 0, dPs);
        adj(dTdV) = -gam * Tc / Vc;
        adj(gam) = T(gammainf) + T(gamma0 - gammainf) * aad::pow(Vc / T(V0), T(beta));
        adj(Vc) = T(mmol) / rho_s;
        eos_density_adj(Pc_P, Tc, rho_g1, ph_c, rho_s);
        adj(Pc_P) = Pc_GPa * T(1E10);
        adj(Pc_GPa) = Pc / T(1E10);
        if (bg) { adj(rho_g1) = T(mmol / V0) + P1 / T(1E13); } else { adj(rho_g1) = +rho_g0; }
        adj(rho_g0) = +rho_c;
        adj(P1) = Pc - T(2 * pi * G) * ((rho_c * r1) * (rho_c * r1)) / T(3.);
        adj(r1) = aad::cbrt(T(3) * M1 / (T(4 * pi) * rho_c));
        adj(M1) = aad::min(T(1E14), T(0.9) * Mc * T(ME));
    }
    if (b1) {
        eos_density_adj(Pc, Tc, cm1a, ph_c, rho_c);
        adj(cm1a) = T(-1);
    }
    if (bf) { adj(Mfit1) = Mfit0 + T(2E-4) * Mtot; } else { adj(Mfit1) = +Mfit0; }
    adj(Mfit0) = T(0.2) * Mtot;
    adj(Mtot) = (Mc + Mm) * T(ME);
    adj(Mm) = (T(1) - fc) * M;
    adj(Mc) = fc * M;
}
