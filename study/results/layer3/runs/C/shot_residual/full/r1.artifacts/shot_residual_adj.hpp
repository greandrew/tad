// src/adjoint/shot_residual_adj.hpp — adjoint of src/forward/tierC/shot_residual.hpp::shot_residual (derived via
// derive-adjoint). Host only (AAD_HOST, registry profile = "host"): it calls the host-only integrate_layer. Rp, Pc, Tc,
// M, fc are differentiated inputs; Tsurf, P0, ode_tol are R7 constants (plain T) in their forward positions. F[0..2]
// are pure output slots (DESIGN §4), each written exactly once on every path: the forward's initial F[i] = NaN and its
// thirteen early returns are normalised into the recorded alive bools a1 … a13 (R4), the statements after each return
// placed in `if (aK) { … }` blocks in forward order, and one final branch on a13 writing the residuals or NaN. The
// forward's two conditional layer calls with an implicit "unchanged" arm are the pairs of blocks a6 / bnm (inside-out
// mantle) and a12 / bnc (outside-in core), each assigning the merged SSA locals mi1 … Ti1 and mo2 … To2 once; the
// extrapolation branches bxi, bxo assign Ri2 … Ti2 and Ro3 … To3 with +x copies in the other arm (R8). Composite calls
// (§4): eos_density, eos_dP and integrate_layer run on values in the forward sweep (plain-T value views of the array
// arguments, forward sweep only, integrate_layer_adj precedent), their _adj on the ad<T> objects at the mirrored
// positions with the same argument lists; integrate_layer's ctl outputs are plain T (R7) and passed to the callee
// adjoint unchanged. eos_density's S(-1) guess and the outside-in start (P0, Tsurf) and density rs_o0 (a function of
// constants only) sit in ad<T> slots only because the callee adjoints take ad<T>&; they are assigned constants and
// their adjoints are dead. rho1 and rho_surf feed only finiteness tests and the phase ids only control: plain T / int
// (R7), no mirror. The forward's `S Mprev = S(ctl[1])` etc. are plain T (R7): not differentiated, as the forward states.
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
    // TBR: rg (stmt 0) constant slot, live; Mc (stmt 1) live; Mm (stmt 2) live; Mtot (stmt 3) live; Mfit0 (stmt 4) live; bfit recorded once (R4); Mfit (stmt 5) live; ph_c control integer (R7); mmol R7 phase-table constant; V0 R7 phase-table constant; gamma0 R7 phase-table constant; beta R7 phase-table constant; gammainf R7 phase-table constant; a1 recorded once (R4); rho_c (stmt 6) live, value recomputed identically by eos_density_adj; a2 recorded once (R4); bg recorded once (R4); M1 (stmt 7) live; r1 (stmt 8) live; P1 (stmt 9) live; rho_g (stmt 10) live; Pc_GPa (stmt 11) live; Pcs (stmt 12) live; rho_s (stmt 13) live, recomputed identically by eos_density_adj; Vc (stmt 14) live; gam (stmt 15) live; dTdV (stmt 16) live; dPs (stmt 17) live, recomputed identically by eos_dP_adj; dTdP (stmt 18) live; T1 (stmt 19) live; rho1 plain T (R7), forward sweep only; a3 recorded once (R4); yi[j] (stmt 20) live; ph_i0 control integer (R7); a4 recorded once (R4); rs_i0 (stmt 21) live, recomputed identically by eos_density_adj; h_i0 (stmt 22) live; me_i0 (stmt 23) live; yi_v[j] plain-T value view (R7), forward sweep only; oi0_v[j] plain-T value view (R7), forward sweep only; oi0[j] (stmt 24) live, recomputed identically by integrate_layer_adj; ctl_i0[j] plain T (R7), rewritten identically by integrate_layer_adj; mi0 (stmt 25) live; Ri0 (stmt 25) live; Pi0 (stmt 25) live; Ti0 (stmt 25) live; Mprev0 plain T (R7); Tprev0 plain T (R7); a5 recorded once (R4); bml recorded once (R4); ym[j] (stmt 26) live; ph_i1 control integer (R7); a6 recorded once (R4); rs_i1 (stmt 27) live, recomputed identically by eos_density_adj; h_i1 (stmt 28) live; me_i1 (stmt 29) live; ym_v[j] plain-T value view (R7), forward sweep only; oi1_v[j] plain-T value view (R7), forward sweep only; oi1[j] (stmt 30) live, recomputed identically by integrate_layer_adj; ctl_i1[j] plain T (R7), rewritten identically by integrate_layer_adj; bnm recorded once (R4); mi1 (stmt 31) live; Ri1 (stmt 31) live; Pi1 (stmt 31) live; Ti1 (stmt 31) live; Mprev1 plain T (R7); Tprev1 plain T (R7); a7 recorded once (R4); bxi recorded once (R4); Mlast_i (stmt 32) live; rlast (stmt 33) live; Ri2 (stmt 34) live; Pi2 (stmt 35) live; Ti2 (stmt 36) live; ph_s control integer (R7); a8 recorded once (R4); rho_surf plain T (R7), forward sweep only; a9 recorded once (R4); yo[j] (stmt 37) live, yo[1] and yo[2] constant slots; mo0 (stmt 38) live; h_o0 (stmt 39) live; ph_o0 control integer (R7); a10 recorded once (R4); rso_v plain T (R7); rs_o0 (stmt 40) constant slot, live; me_o0 (stmt 41) live; yo_v[j] plain-T value view (R7), forward sweep only; oo0_v[j] plain-T value view (R7), forward sweep only; oo0[j] (stmt 42) live, recomputed identically by integrate_layer_adj; ctl_o0[j] plain T (R7), rewritten identically by integrate_layer_adj; mo1 (stmt 43) live; Ro1 (stmt 43) live; Po1 (stmt 43) live; To1 (stmt 43) live; Mnext1 plain T (R7); Pnext1 plain T (R7); Tnext1 plain T (R7); a11 recorded once (R4); bco recorded once (R4); yc[j] (stmt 44) live; ph_o1 control integer (R7); a12 recorded once (R4); rs_o1 (stmt 45) live, recomputed identically by eos_density_adj; h_o1 (stmt 46) live; me_o1 (stmt 47) live; yc_v[j] plain-T value view (R7), forward sweep only; oo1_v[j] plain-T value view (R7), forward sweep only; oo1[j] (stmt 48) live, recomputed identically by integrate_layer_adj; ctl_o1[j] plain T (R7), rewritten identically by integrate_layer_adj; bnc recorded once (R4); mo2 (stmt 49) live; Ro2 (stmt 49) live; Po2 (stmt 49) live; To2 (stmt 49) live; Mnext2 plain T (R7); Pnext2 plain T (R7); Tnext2 plain T (R7); a13 recorded once (R4); bxo recorded once (R4); Mlast_o (stmt 50) live; Ro3 (stmt 51) live; Po3 (stmt 52) live; To3 (stmt 53) live; no external state updated in place, no snapshot
    // ARGS: Rp private; Pc private; Tc private; M private; fc private; F private
    // ---- forward sweep ----
    constexpr double pi = 3.14159265359;   // MAGRATHEA define.h
    constexpr double G = 6.67384E-8;       // cgs
    constexpr double ME = 5.9722E27;       // Earth mass, g
    constexpr double P_max = 1E15;         // outside-in stop pressure, microbar
    constexpr double mFe = 55.845;         // molar mass, g/mol
    aad::ad<T> rg, Mc, Mm, Mtot, Mfit0, Mfit, rho_c, M1, r1, P1, rho_g, Pc_GPa, Pcs, rho_s, Vc, gam, dTdV, dPs, dTdP, T1;
    aad::ad<T> yi[3], rs_i0, h_i0, me_i0, oi0[4], mi0, Ri0, Pi0, Ti0;
    aad::ad<T> ym[3], rs_i1, h_i1, me_i1, oi1[4], mi1, Ri1, Pi1, Ti1, Mlast_i, rlast, Ri2, Pi2, Ti2;
    aad::ad<T> yo[3], mo0, h_o0, rs_o0, me_o0, oo0[4], mo1, Ro1, Po1, To1;
    aad::ad<T> yc[3], rs_o1, h_o1, me_o1, oo1[4], mo2, Ro2, Po2, To2, Mlast_o, Ro3, Po3, To3;
    T rho1 = T(NAN), rho_surf = T(NAN), rso_v = T(NAN);
    T ctl_i0[4] = {T(NAN), T(NAN), T(NAN), T(NAN)};
    T ctl_i1[4] = {T(NAN), T(NAN), T(NAN), T(NAN)};
    T ctl_o0[4] = {T(NAN), T(NAN), T(NAN), T(NAN)};
    T ctl_o1[4] = {T(NAN), T(NAN), T(NAN), T(NAN)};
    T Mprev0 = T(NAN), Tprev0 = T(NAN), Mprev1 = T(NAN), Tprev1 = T(NAN);
    T Mnext1 = T(NAN), Pnext1 = T(NAN), Tnext1 = T(NAN), Mnext2 = T(NAN), Pnext2 = T(NAN), Tnext2 = T(NAN);
    int ph_i0 = -1, ph_i1 = -1, ph_s = -1, ph_o0 = -1, ph_o1 = -1;
    rg = T(-1);
    Mc = fc * M;
    Mm = (T(1) - fc) * M;
    Mtot = (Mc + Mm) * T(ME);
    Mfit0 = T(0.2) * Mtot;
    const bool bfit = (aad::abs(Mc.v * T(ME) - Mfit0.v) / Mtot.v < T(1E-4) && Mm.v * T(ME) > T(5E-4) * Mtot.v);
    if (bfit) { Mfit = Mfit0 + T(2E-4) * Mtot; } else { Mfit = +Mfit0; }
    const int ph_c = magrathea_find_phase(0, Pc.v, Tc.v);
    double mmol, V0, gamma0, beta, gammainf;   // core phases (EOSlist.cpp), R7
    switch (ph_c) {
    case 0: mmol = mFe; V0 = mFe / 8.43; gamma0 = 2.09; beta = 1.01; gammainf = 0.0500; break;
    case 1: mmol = mFe; V0 = 7.957; gamma0 = 2.033; beta = 1.168; gammainf = 0; break;
    default: mmol = NAN; V0 = NAN; gamma0 = NAN; beta = NAN; gammainf = NAN; break;
    }
    const bool a1 = (ph_c >= 0);
    if (a1) {
        rho_c = eos_density(Pc.v, Tc.v, rg.v, ph_c);
    }
    const bool a2 = a1 && magrathea_finite(rho_c.v);
    const bool bg = (rho_c.v < T(0.01) || !magrathea_finite(rho_c.v));
    if (a2) {
        M1 = aad::min(T(1E14), T(0.9) * Mc * T(ME));
        r1 = aad::cbrt(T(3) * M1 / (T(4 * pi) * rho_c));
        P1 = Pc - T(2 * pi * G) * ((rho_c * r1) * (rho_c * r1)) / T(3.);
        if (bg) { rho_g = T(mmol / V0) + P1 / T(1E13); } else { rho_g = +rho_c; }
        Pc_GPa = Pc / T(1E10);
        Pcs = Pc_GPa * T(1E10);
        rho_s = eos_density(Pcs.v, Tc.v, rho_g.v, ph_c);
        Vc = T(mmol) / rho_s;
        gam = T(gammainf) + T(gamma0 - gammainf) * aad::pow(Vc / T(V0), T(beta));
        dTdV = -gam * Tc / Vc;
        dPs = eos_dP(rho_s.v, Tc.v, ph_c, 0);
        dTdP = -Vc * dTdV / (rho_s * dPs);
        T1 = Tc + dTdP * (P1 / T(1E10) - Pc / T(1E10));
        rho1 = eos_density(P1.v, T1.v, rho_s.v, ph_c);
    }
    const bool a3 = a2 && magrathea_finite(rho1) && magrathea_finite(T1.v);
    if (a3) {
        yi[0] = +r1;
        yi[1] = +P1;
        yi[2] = +T1;
        ph_i0 = magrathea_find_phase(0, P1.v, T1.v);
    }
    const bool a4 = a3 && (ph_i0 >= 0);
    if (a4) {
        rs_i0 = eos_density(P1.v, T1.v, rg.v, ph_i0);
        h_i0 = T(0.25) * M1;
        me_i0 = aad::min(Mfit, Mc * T(ME));
        const T yi_v[3] = {yi[0].v, yi[1].v, yi[2].v};
        T oi0_v[4];
        integrate_layer(M1.v, yi_v, h_i0.v, rs_i0.v, me_i0.v, Mtot.v, P0, ode_tol, 1, 0, ph_i0, oi0_v, ctl_i0);
        for (int j = 0; j < 4; ++j) { oi0[j] = oi0_v[j]; }
        mi0 = +oi0[0];
        Ri0 = +oi0[1];
        Pi0 = +oi0[2];
        Ti0 = +oi0[3];
        Mprev0 = ctl_i0[1];
        Tprev0 = ctl_i0[3];
    }
    const bool a5 = a4 && magrathea_finite(mi0.v);
    const bool bml = a5 && !(mi0.v > T(1 - 1E-15) * Mfit.v || Pi0.v <= P0);
    if (bml) {
        ym[0] = +Ri0;
        ym[1] = +Pi0;
        ym[2] = +Ti0;
        ph_i1 = magrathea_find_phase(1, Pi0.v, Ti0.v);
    }
    const bool a6 = bml && (ph_i1 >= 0);
    if (a6) {
        rs_i1 = eos_density(Pi0.v, T1.v, rg.v, ph_i1);
        h_i1 = aad::pow(Ri0, T(4)) * Pi0 / (T(1000 * G) * mi0);
        me_i1 = aad::min(Mfit, (Mc + Mm) * T(ME));
        const T ym_v[3] = {ym[0].v, ym[1].v, ym[2].v};
        T oi1_v[4];
        integrate_layer(mi0.v, ym_v, h_i1.v, rs_i1.v, me_i1.v, Mtot.v, P0, ode_tol, 1, 1, ph_i1, oi1_v, ctl_i1);
        for (int j = 0; j < 4; ++j) { oi1[j] = oi1_v[j]; }
        mi1 = +oi1[0];
        Ri1 = +oi1[1];
        Pi1 = +oi1[2];
        Ti1 = +oi1[3];
        Mprev1 = ctl_i1[1];
        Tprev1 = ctl_i1[3];
    }
    const bool bnm = a5 && !bml;
    if (bnm) {
        mi1 = +mi0;
        Ri1 = +Ri0;
        Pi1 = +Pi0;
        Ti1 = +Ti0;
        Mprev1 = Mprev0;
        Tprev1 = Tprev0;
    }
    const bool a7 = bnm || (a6 && magrathea_finite(mi1.v));
    const bool bxi = (mi1.v < T(0.999) * Mfit.v && Pi1.v <= P0);
    if (a7) {
        if (bxi) {
            Mlast_i = +mi1;
            rlast = +Ri1;
            Ri2 = Ri1 * aad::cbrt(Mfit / Mlast_i);
            Pi2 = Pi1 - (Mfit - Mlast_i) * T(G) * Mlast_i / (T(4 * pi) * aad::pow(rlast, T(4)));
            Ti2 = (Tprev1 * (Mlast_i - Mfit) + Ti1 * (Mfit - Mprev1)) / (Mlast_i - Mprev1);
        } else {
            Ri2 = +Ri1;
            Pi2 = +Pi1;
            Ti2 = +Ti1;
        }
        ph_s = magrathea_find_phase(1, P0, Tsurf);
    }
    const bool a8 = a7 && (ph_s >= 0);
    if (a8) {
        rho_surf = eos_density(P0, Tsurf, T(-1), ph_s);
    }
    const bool a9 = a8 && magrathea_finite(rho_surf);
    if (a9) {
        yo[0] = +Rp;
        yo[1] = P0;
        yo[2] = Tsurf;
        mo0 = Mtot - Mtot;
        h_o0 = P0 * aad::pow(Rp, T(4)) / (T(1000 * G) * Mtot);
        ph_o0 = magrathea_find_phase(1, P0, Tsurf);
    }
    const bool a10 = a9 && (ph_o0 >= 0);
    if (a10) {
        rso_v = eos_density(P0, Tsurf, T(-1), ph_o0);
        rs_o0 = rso_v;
        me_o0 = aad::min(Mtot - Mfit, Mm * T(ME));
        const T yo_v[3] = {yo[0].v, yo[1].v, yo[2].v};
        T oo0_v[4];
        integrate_layer(mo0.v, yo_v, h_o0.v, rs_o0.v, me_o0.v, Mtot.v, T(P_max), ode_tol, -1, 1, ph_o0, oo0_v, ctl_o0);
        for (int j = 0; j < 4; ++j) { oo0[j] = oo0_v[j]; }
        mo1 = +oo0[0];
        Ro1 = +oo0[1];
        Po1 = +oo0[2];
        To1 = +oo0[3];
        Mnext1 = ctl_o0[1];
        Pnext1 = ctl_o0[2];
        Tnext1 = ctl_o0[3];
    }
    const bool a11 = a10 && magrathea_finite(mo1.v);
    const bool bco = a11 && !(mo1.v > T(1 - 1E-15) * (Mtot.v - Mfit.v) || Po1.v >= T(P_max));
    if (bco) {
        yc[0] = +Ro1;
        yc[1] = +Po1;
        yc[2] = +To1;
        ph_o1 = magrathea_find_phase(0, Po1.v, To1.v);
    }
    const bool a12 = bco && (ph_o1 >= 0);
    if (a12) {
        rs_o1 = eos_density(Po1.v, To1.v, rg.v, ph_o1);
        h_o1 = aad::pow(Ro1, T(4)) * Po1 / (T(1000 * G) * (Mtot - mo1));
        me_o1 = aad::min(Mtot - Mfit, Mtot);
        const T yc_v[3] = {yc[0].v, yc[1].v, yc[2].v};
        T oo1_v[4];
        integrate_layer(mo1.v, yc_v, h_o1.v, rs_o1.v, me_o1.v, Mtot.v, T(P_max), ode_tol, -1, 0, ph_o1, oo1_v, ctl_o1);
        for (int j = 0; j < 4; ++j) { oo1[j] = oo1_v[j]; }
        mo2 = +oo1[0];
        Ro2 = +oo1[1];
        Po2 = +oo1[2];
        To2 = +oo1[3];
        Mnext2 = ctl_o1[1];
        Pnext2 = ctl_o1[2];
        Tnext2 = ctl_o1[3];
    }
    const bool bnc = a11 && !bco;
    if (bnc) {
        mo2 = +mo1;
        Ro2 = +Ro1;
        Po2 = +Po1;
        To2 = +To1;
        Mnext2 = Mnext1;
        Pnext2 = Pnext1;
        Tnext2 = Tnext1;
    }
    const bool a13 = bnc || (a12 && magrathea_finite(mo2.v));
    const bool bxo = (mo2.v < T(0.999) * (Mtot.v - Mfit.v) && Po2.v > T(9E14));
    if (a13) {
        if (bxo) {
            Mlast_o = Mtot - mo2;
            Ro3 = aad::cbrt(aad::pow(Ro2, T(3)) - T(3) * (Mtot - mo2 - Mfit) / T(4 * pi));
            Po3 = (Pnext2 * (Mlast_o - Mfit) + Po2 * (Mfit - Mnext2)) / (Mlast_o - Mnext2);
            To3 = (Tnext2 * (Mlast_o - Mfit) + To2 * (Mfit - Mnext2)) / (Mlast_o - Mnext2);
        } else {
            Ro3 = +Ro2;
            Po3 = +Po2;
            To3 = +To2;
        }
        F[0] = (Ri2 - Ro3) / (Ri2 + Ro3);
        F[1] = (Pi2 - Po3) / (Pi2 + Po3);
        F[2] = (Ti2 - To3) / (Ti2 + To3);
    } else {
        for (int j = 0; j < 3; ++j) { F[j] = T(NAN); }
    }
    // ---- reverse sweep ----
    if (a13) {
        adj(F[2]) = (Ti2 - To3) / (Ti2 + To3);
        adj(F[1]) = (Pi2 - Po3) / (Pi2 + Po3);
        adj(F[0]) = (Ri2 - Ro3) / (Ri2 + Ro3);
        if (bxo) {
            adj(To3) = (Tnext2 * (Mlast_o - Mfit) + To2 * (Mfit - Mnext2)) / (Mlast_o - Mnext2);
            adj(Po3) = (Pnext2 * (Mlast_o - Mfit) + Po2 * (Mfit - Mnext2)) / (Mlast_o - Mnext2);
            adj(Ro3) = aad::cbrt(aad::pow(Ro2, T(3)) - T(3) * (Mtot - mo2 - Mfit) / T(4 * pi));
            adj(Mlast_o) = Mtot - mo2;
        } else {
            adj(To3) = +To2;
            adj(Po3) = +Po2;
            adj(Ro3) = +Ro2;
        }
    } else {
        for (int j = 2; j >= 0; --j) { adj(F[j]) = T(NAN); }
    }
    if (bnc) {
        adj(To2) = +To1;
        adj(Po2) = +Po1;
        adj(Ro2) = +Ro1;
        adj(mo2) = +mo1;
    }
    if (a12) {
        adj(To2) = +oo1[3];
        adj(Po2) = +oo1[2];
        adj(Ro2) = +oo1[1];
        adj(mo2) = +oo1[0];
        integrate_layer_adj(mo1, yc, h_o1, rs_o1, me_o1, Mtot, T(P_max), ode_tol, -1, 0, ph_o1, oo1, ctl_o1);
        adj(me_o1) = aad::min(Mtot - Mfit, Mtot);
        adj(h_o1) = aad::pow(Ro1, T(4)) * Po1 / (T(1000 * G) * (Mtot - mo1));
        eos_density_adj(Po1, To1, rg, ph_o1, rs_o1);
    }
    if (bco) {
        adj(yc[2]) = +To1;
        adj(yc[1]) = +Po1;
        adj(yc[0]) = +Ro1;
    }
    if (a10) {
        adj(To1) = +oo0[3];
        adj(Po1) = +oo0[2];
        adj(Ro1) = +oo0[1];
        adj(mo1) = +oo0[0];
        integrate_layer_adj(mo0, yo, h_o0, rs_o0, me_o0, Mtot, T(P_max), ode_tol, -1, 1, ph_o0, oo0, ctl_o0);
        adj(me_o0) = aad::min(Mtot - Mfit, Mm * T(ME));
        adj(rs_o0) = rso_v;
    }
    if (a9) {
        adj(h_o0) = P0 * aad::pow(Rp, T(4)) / (T(1000 * G) * Mtot);
        adj(mo0) = Mtot - Mtot;
        adj(yo[2]) = Tsurf;
        adj(yo[1]) = P0;
        adj(yo[0]) = +Rp;
    }
    if (a7) {
        if (bxi) {
            adj(Ti2) = (Tprev1 * (Mlast_i - Mfit) + Ti1 * (Mfit - Mprev1)) / (Mlast_i - Mprev1);
            adj(Pi2) = Pi1 - (Mfit - Mlast_i) * T(G) * Mlast_i / (T(4 * pi) * aad::pow(rlast, T(4)));
            adj(Ri2) = Ri1 * aad::cbrt(Mfit / Mlast_i);
            adj(rlast) = +Ri1;
            adj(Mlast_i) = +mi1;
        } else {
            adj(Ti2) = +Ti1;
            adj(Pi2) = +Pi1;
            adj(Ri2) = +Ri1;
        }
    }
    if (bnm) {
        adj(Ti1) = +Ti0;
        adj(Pi1) = +Pi0;
        adj(Ri1) = +Ri0;
        adj(mi1) = +mi0;
    }
    if (a6) {
        adj(Ti1) = +oi1[3];
        adj(Pi1) = +oi1[2];
        adj(Ri1) = +oi1[1];
        adj(mi1) = +oi1[0];
        integrate_layer_adj(mi0, ym, h_i1, rs_i1, me_i1, Mtot, P0, ode_tol, 1, 1, ph_i1, oi1, ctl_i1);
        adj(me_i1) = aad::min(Mfit, (Mc + Mm) * T(ME));
        adj(h_i1) = aad::pow(Ri0, T(4)) * Pi0 / (T(1000 * G) * mi0);
        eos_density_adj(Pi0, T1, rg, ph_i1, rs_i1);
    }
    if (bml) {
        adj(ym[2]) = +Ti0;
        adj(ym[1]) = +Pi0;
        adj(ym[0]) = +Ri0;
    }
    if (a4) {
        adj(Ti0) = +oi0[3];
        adj(Pi0) = +oi0[2];
        adj(Ri0) = +oi0[1];
        adj(mi0) = +oi0[0];
        integrate_layer_adj(M1, yi, h_i0, rs_i0, me_i0, Mtot, P0, ode_tol, 1, 0, ph_i0, oi0, ctl_i0);
        adj(me_i0) = aad::min(Mfit, Mc * T(ME));
        adj(h_i0) = T(0.25) * M1;
        eos_density_adj(P1, T1, rg, ph_i0, rs_i0);
    }
    if (a3) {
        adj(yi[2]) = +T1;
        adj(yi[1]) = +P1;
        adj(yi[0]) = +r1;
    }
    if (a2) {
        adj(T1) = Tc + dTdP * (P1 / T(1E10) - Pc / T(1E10));
        adj(dTdP) = -Vc * dTdV / (rho_s * dPs);
        eos_dP_adj(rho_s, Tc, ph_c, 0, dPs);
        adj(dTdV) = -gam * Tc / Vc;
        adj(gam) = T(gammainf) + T(gamma0 - gammainf) * aad::pow(Vc / T(V0), T(beta));
        adj(Vc) = T(mmol) / rho_s;
        eos_density_adj(Pcs, Tc, rho_g, ph_c, rho_s);
        adj(Pcs) = Pc_GPa * T(1E10);
        adj(Pc_GPa) = Pc / T(1E10);
        if (bg) { adj(rho_g) = T(mmol / V0) + P1 / T(1E13); } else { adj(rho_g) = +rho_c; }
        adj(P1) = Pc - T(2 * pi * G) * ((rho_c * r1) * (rho_c * r1)) / T(3.);
        adj(r1) = aad::cbrt(T(3) * M1 / (T(4 * pi) * rho_c));
        adj(M1) = aad::min(T(1E14), T(0.9) * Mc * T(ME));
    }
    if (a1) {
        eos_density_adj(Pc, Tc, rg, ph_c, rho_c);
    }
    if (bfit) { adj(Mfit) = Mfit0 + T(2E-4) * Mtot; } else { adj(Mfit) = +Mfit0; }
    adj(Mfit0) = T(0.2) * Mtot;
    adj(Mtot) = (Mc + Mm) * T(ME);
    adj(Mm) = (T(1) - fc) * M;
    adj(Mc) = fc * M;
    adj(rg) = T(-1);
}
