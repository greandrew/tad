// src/adjoint/shot_residual_adj.hpp — adjoint of src/forward/tierC/shot_residual.hpp::shot_residual (derived via
// derive-adjoint). Host only (AAD_HOST, registry profile = "host"): it calls integrate_layer_adj. Rp, Pc, Tc, M and fc are
// differentiated inputs; Tsurf, P0 and ode_tol are R7 constants (plain T) in their forward positions. F[0..2] are pure
// output slots (§4 array parameter), each written once on every path: the forward's `F[i] = NAN` followed by early
// returns is one final if / else on the recorded guard ok13 (else arm: T(NAN), mirrored as a constant).
// The forward's early returns are the recorded guard chain ok1 … ok13 (R4): each ok<k> is ok<k-1> && the negation of the
// k-th return test, decided on values; the statements between two returns form one block guarded by the preceding
// ok<k>, and a return test inside the mantle / core arm reads `!bml || …` / `!bco || …` as in the forward. The arms'
// branches (bfit, bg, bml, bex, bco, bex2) are recorded once, each conjoined with its enclosing guard.
// SSA renaming: the inside-out state after the core call is mi1, Ri1, Pi1, Ti1, after the mantle arm mi2 … Ti2, after
// the extrapolation Ri3, Pi3, Ti3; outside-in mo1 … To1, mo2 … To2, Ro3, Po3, To3; the fitting mass Mfit0 → Mfit. The
// forward's `S(-1)` density guesses and the constant outside-in start state (yo[1] = P0, yo[2] = Tsurf, rs_o0) are passed
// to callees whose adjoint parameters are ad<T>&, so they are ad<T> locals assigned a plain-T value and mirrored as
// constants (integrate_layer_adj precedent: dy[0] = T(0), ha[i] = T(hn[i])). rho1 and rho_surf only decide a return
// test, so they are plain T (R7) and their eos_density calls have no mirror (eos_density_adj precedent: d_guess).
// Composite calls (§4): eos_density, eos_dP, integrate_layer on values in the forward sweep, with plain-T value views of
// the integrate_layer arrays (R7, forward sweep only, no mirror; rkf45_step_adj precedent); their _adj on the ad<T>
// objects at the mirrored positions. integrate_layer's ctl is its non-differentiated output: plain T, no reverse
// statement; Mprev, Tprev, Mnext, Pnext, Tnext read from it are plain T (R7).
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
AAD_HOST void shot_residual_adj(aad::ad<T>& Rp, aad::ad<T>& Pc, aad::ad<T>& Tc, aad::ad<T>& M, aad::ad<T>& fc, T Tsurf, T P0,
                                T ode_tol, aad::ad<T> (&F)[3]) {
    // TBR: pi R7 constant; G R7 constant; ME R7 constant; P_max R7 constant; mFe R7 constant; Mc (stmt 1) live; Mm (stmt 2) live; Mtot (stmt 3) live; Mfit0 (stmt 4) live; bfit recorded once (R4); Mfit (stmt 5) live; ph_c control integer (R7); ok1 recorded once (R4); mmol R7 constant; V0 R7 constant; gamma0 R7 constant; beta R7 constant; gammainf R7 constant; rg_c (stmt 6) live, constant value; rho_c (stmt 7) live, value recomputed identically by eos_density_adj; ok2 recorded once (R4); M1 (stmt 8) live; r1 (stmt 9) live; P1 (stmt 10) live; bg recorded once (R4); rho_g (stmt 11) live; Pc_GPa (stmt 12) live; Pc_s (stmt 13) live; rho_s (stmt 14) live, value recomputed identically by eos_density_adj; Vc (stmt 15) live; gam (stmt 16) live; dTdV (stmt 17) live; dP_s (stmt 18) live, value recomputed identically by eos_dP_adj; dTdP (stmt 19) live; T1 (stmt 20) live; rho1 plain T (R7), forward sweep only; ok3 recorded once (R4); yi[j] (stmt 21) live per element; ph_i0 control integer (R7); ok4 recorded once (R4); rg_i0 (stmt 22) live, constant value; rs_i0 (stmt 23) live, value recomputed identically by eos_density_adj; h_i0 (stmt 24) live; me_i0 (stmt 25) live; yi_v[j] plain-T value view (R7), forward sweep only; oi0_v[j] plain-T value view (R7), forward sweep only; oi0[j] (stmt 26) live per element, values recomputed identically by integrate_layer_adj; ctli0[j] non-differentiated output of integrate_layer (R7), no reverse statement; mi1 (stmt 27) live; Ri1 (stmt 27) live; Pi1 (stmt 27) live; Ti1 (stmt 27) live; Mprev1 plain T (R7); Tprev1 plain T (R7); ok5 recorded once (R4); bml recorded once (R4); ym[j] (stmt 28) live per element; ph_i1 control integer (R7); ok6 recorded once (R4); rg_i1 (stmt 29) live, constant value; rs_i1 (stmt 30) live, value recomputed identically by eos_density_adj; h_i1 (stmt 31) live; me_i1 (stmt 32) live; ym_v[j] plain-T value view (R7), forward sweep only; oi1_v[j] plain-T value view (R7), forward sweep only; oi1[j] (stmt 33) live per element, values recomputed identically by integrate_layer_adj; ctli1[j] non-differentiated output of integrate_layer (R7), no reverse statement; mi2 (stmt 34) live; Ri2 (stmt 34) live; Pi2 (stmt 34) live; Ti2 (stmt 34) live; Mprev2 plain T (R7); Tprev2 plain T (R7); ok7 recorded once (R4); bex recorded once (R4); Mlast_i (stmt 35) live; rlast_i (stmt 36) live; Ri3 (stmt 37) live; Pi3 (stmt 38) live; Ti3 (stmt 39) live; ph_s control integer (R7); ok8 recorded once (R4); rho_surf plain T (R7), forward sweep only; ok9 recorded once (R4); yo[j] (stmt 40) live per element; mo0 (stmt 41) live; h_o0 (stmt 42) live; ph_o0 control integer (R7); ok10 recorded once (R4); rs_o0v plain T (R7), forward sweep only; rs_o0 (stmt 43) live, constant value; me_o0 (stmt 44) live; yo_v[j] plain-T value view (R7), forward sweep only; oo0_v[j] plain-T value view (R7), forward sweep only; oo0[j] (stmt 45) live per element, values recomputed identically by integrate_layer_adj; ctlo0[j] non-differentiated output of integrate_layer (R7), no reverse statement; mo1 (stmt 46) live; Ro1 (stmt 46) live; Po1 (stmt 46) live; To1 (stmt 46) live; Mnext1 plain T (R7); Pnext1 plain T (R7); Tnext1 plain T (R7); ok11 recorded once (R4); bco recorded once (R4); yc[j] (stmt 47) live per element; ph_o1 control integer (R7); ok12 recorded once (R4); rg_o1 (stmt 48) live, constant value; rs_o1 (stmt 49) live, value recomputed identically by eos_density_adj; h_o1 (stmt 50) live; me_o1 (stmt 51) live; yc_v[j] plain-T value view (R7), forward sweep only; oo1_v[j] plain-T value view (R7), forward sweep only; oo1[j] (stmt 52) live per element, values recomputed identically by integrate_layer_adj; ctlo1[j] non-differentiated output of integrate_layer (R7), no reverse statement; mo2 (stmt 53) live; Ro2 (stmt 53) live; Po2 (stmt 53) live; To2 (stmt 53) live; Mnext2 plain T (R7); Pnext2 plain T (R7); Tnext2 plain T (R7); ok13 recorded once (R4); bex2 recorded once (R4); Mlast_o (stmt 54) live; Ro3 (stmt 55) live; Po3 (stmt 56) live; To3 (stmt 57) live
    // ARGS: Rp private; Pc private; Tc private; M private; fc private; F private
    // ---- forward sweep ----
    constexpr double pi = 3.14159265359;   // MAGRATHEA define.h
    constexpr double G = 6.67384E-8;       // cgs
    constexpr double ME = 5.9722E27;       // Earth mass, g
    constexpr double P_max = 1E15;         // outside-in stop pressure, microbar
    constexpr double mFe = 55.845;         // molar mass, g/mol
    aad::ad<T> Mfit;
    aad::ad<T> rg_c;
    aad::ad<T> rho_c;
    aad::ad<T> M1;
    aad::ad<T> r1;
    aad::ad<T> P1;
    aad::ad<T> rho_g;
    aad::ad<T> Pc_GPa;
    aad::ad<T> Pc_s;
    aad::ad<T> rho_s;
    aad::ad<T> Vc;
    aad::ad<T> gam;
    aad::ad<T> dTdV;
    aad::ad<T> dP_s;
    aad::ad<T> dTdP;
    aad::ad<T> T1;
    T rho1;
    aad::ad<T> yi[3];
    int ph_i0;
    aad::ad<T> rg_i0;
    aad::ad<T> rs_i0;
    aad::ad<T> h_i0;
    aad::ad<T> me_i0;
    T yi_v[3];
    T oi0_v[4];
    aad::ad<T> oi0[4];
    T ctli0[4];
    aad::ad<T> mi1;
    aad::ad<T> Ri1;
    aad::ad<T> Pi1;
    aad::ad<T> Ti1;
    T Mprev1;
    T Tprev1;
    aad::ad<T> ym[3];
    int ph_i1;
    aad::ad<T> rg_i1;
    aad::ad<T> rs_i1;
    aad::ad<T> h_i1;
    aad::ad<T> me_i1;
    T ym_v[3];
    T oi1_v[4];
    aad::ad<T> oi1[4];
    T ctli1[4];
    aad::ad<T> mi2;
    aad::ad<T> Ri2;
    aad::ad<T> Pi2;
    aad::ad<T> Ti2;
    T Mprev2;
    T Tprev2;
    aad::ad<T> Mlast_i;
    aad::ad<T> rlast_i;
    aad::ad<T> Ri3;
    aad::ad<T> Pi3;
    aad::ad<T> Ti3;
    int ph_s;
    T rho_surf;
    aad::ad<T> yo[3];
    aad::ad<T> mo0;
    aad::ad<T> h_o0;
    int ph_o0;
    T rs_o0v;
    aad::ad<T> rs_o0;
    aad::ad<T> me_o0;
    T yo_v[3];
    T oo0_v[4];
    aad::ad<T> oo0[4];
    T ctlo0[4];
    aad::ad<T> mo1;
    aad::ad<T> Ro1;
    aad::ad<T> Po1;
    aad::ad<T> To1;
    T Mnext1;
    T Pnext1;
    T Tnext1;
    aad::ad<T> yc[3];
    int ph_o1;
    aad::ad<T> rg_o1;
    aad::ad<T> rs_o1;
    aad::ad<T> h_o1;
    aad::ad<T> me_o1;
    T yc_v[3];
    T oo1_v[4];
    aad::ad<T> oo1[4];
    T ctlo1[4];
    aad::ad<T> mo2;
    aad::ad<T> Ro2;
    aad::ad<T> Po2;
    aad::ad<T> To2;
    T Mnext2;
    T Pnext2;
    T Tnext2;
    aad::ad<T> Mlast_o;
    aad::ad<T> Ro3;
    aad::ad<T> Po3;
    aad::ad<T> To3;
    // layer masses and fitting mass (fitting_method)
    aad::ad<T> Mc = fc * M;
    aad::ad<T> Mm = (T(1) - fc) * M;
    aad::ad<T> Mtot = (Mc + Mm) * T(ME);
    aad::ad<T> Mfit0 = T(0.2) * Mtot;
    const bool bfit = (aad::abs(Mc.v * T(ME) - Mfit0.v) / Mtot.v < T(1E-4) && Mm.v * T(ME) > T(5E-4) * Mtot.v);
    if (bfit) { Mfit = Mfit0 + T(2E-4) * Mtot; } else { Mfit = +Mfit0; }
    // ---- inside-out: centre and central ball ----
    const int ph_c = magrathea_find_phase(0, Pc.v, Tc.v);
    const bool ok1 = !(ph_c < 0);
    T mmol, V0, gamma0, beta, gammainf;   // core phases (EOSlist.cpp)
    switch (ph_c) {
    case 0: mmol = T(mFe); V0 = T(mFe / 8.43); gamma0 = T(2.09); beta = T(1.01); gammainf = T(0.0500); break;
    case 1: mmol = T(mFe); V0 = T(7.957); gamma0 = T(2.033); beta = T(1.168); gammainf = T(0); break;
    default: mmol = T(NAN); V0 = T(NAN); gamma0 = T(NAN); beta = T(NAN); gammainf = T(NAN); break;
    }
    if (ok1) {
        rg_c = T(-1);
        rho_c = eos_density(Pc.v, Tc.v, rg_c.v, ph_c);
    }
    const bool ok2 = ok1 && !(!magrathea_finite(rho_c.v));
    const bool bg = ok2 && (rho_c.v < T(0.01) || !magrathea_finite(rho_c.v));
    if (ok2) {
        M1 = aad::min(T(1E14), T(0.9) * Mc * T(ME));
        r1 = aad::cbrt(T(3) * M1 / (T(4 * pi) * rho_c));
        P1 = Pc - T(2 * pi * G) * ((rho_c * r1) * (rho_c * r1)) / T(3.);
        if (bg) { rho_g = T(mmol / V0) + P1 / T(1E13); } else { rho_g = +rho_c; }
        Pc_GPa = Pc / T(1E10);
        Pc_s = Pc_GPa * T(1E10);
        rho_s = eos_density(Pc_s.v, Tc.v, rho_g.v, ph_c);
        Vc = T(mmol) / rho_s;
        gam = T(gammainf) + T(gamma0 - gammainf) * aad::pow(Vc / T(V0), T(beta));
        dTdV = -gam * Tc / Vc;
        dP_s = eos_dP(rho_s.v, Tc.v, ph_c, 0);
        dTdP = -Vc * dTdV / (rho_s * dP_s);
        T1 = Tc + dTdP * (P1 / T(1E10) - Pc / T(1E10));
        rho1 = eos_density(P1.v, T1.v, rho_s.v, ph_c);
    }
    const bool ok3 = ok2 && !(!magrathea_finite(rho1) || !magrathea_finite(T1.v));
    // ---- inside-out: core, then the mantle if the fitting mass lies there ----
    if (ok3) {
        yi[0] = +r1;
        yi[1] = +P1;
        yi[2] = +T1;
        ph_i0 = magrathea_find_phase(0, P1.v, T1.v);
    }
    const bool ok4 = ok3 && !(ph_i0 < 0);
    if (ok4) {
        rg_i0 = T(-1);
        rs_i0 = eos_density(P1.v, T1.v, rg_i0.v, ph_i0);
        h_i0 = T(0.25) * M1;
        me_i0 = aad::min(Mfit, Mc * T(ME));
        for (int j = 0; j < 3; ++j) { yi_v[j] = yi[j].v; }
        integrate_layer(M1.v, yi_v, h_i0.v, rs_i0.v, me_i0.v, Mtot.v, P0, ode_tol, 1, 0, ph_i0, oi0_v, ctli0);
        for (int j = 0; j < 4; ++j) { oi0[j] = oi0_v[j]; }
        mi1 = +oi0[0];
        Ri1 = +oi0[1];
        Pi1 = +oi0[2];
        Ti1 = +oi0[3];
        Mprev1 = ctli0[1];
        Tprev1 = ctli0[3];
    }
    const bool ok5 = ok4 && !(!magrathea_finite(mi1.v));
    const bool bml = ok5 && !(mi1.v > T(1 - 1E-15) * Mfit.v || Pi1.v <= P0);
    if (bml) {
        ym[0] = +Ri1;
        ym[1] = +Pi1;
        ym[2] = +Ti1;
        ph_i1 = magrathea_find_phase(1, Pi1.v, Ti1.v);
    }
    const bool ok6 = ok5 && !(bml && ph_i1 < 0);
    if (ok6) {
        if (bml) {
            rg_i1 = T(-1);
            rs_i1 = eos_density(Pi1.v, T1.v, rg_i1.v, ph_i1);
            h_i1 = aad::pow(Ri1, T(4)) * Pi1 / (T(1000 * G) * mi1);
            me_i1 = aad::min(Mfit, (Mc + Mm) * T(ME));
            for (int j = 0; j < 3; ++j) { ym_v[j] = ym[j].v; }
            integrate_layer(mi1.v, ym_v, h_i1.v, rs_i1.v, me_i1.v, Mtot.v, P0, ode_tol, 1, 1, ph_i1, oi1_v, ctli1);
            for (int j = 0; j < 4; ++j) { oi1[j] = oi1_v[j]; }
            mi2 = +oi1[0];
            Ri2 = +oi1[1];
            Pi2 = +oi1[2];
            Ti2 = +oi1[3];
            Mprev2 = ctli1[1];
            Tprev2 = ctli1[3];
        } else {
            mi2 = +mi1;
            Ri2 = +Ri1;
            Pi2 = +Pi1;
            Ti2 = +Ti1;
            Mprev2 = Mprev1;
            Tprev2 = Tprev1;
        }
    }
    const bool ok7 = ok6 && !(bml && !magrathea_finite(mi2.v));
    const bool bex = ok7 && (mi2.v < T(0.999) * Mfit.v && Pi2.v <= P0);
    if (ok7) {
        if (bex) {
            // pressure reached P0 before the fitting mass: extrapolate to it
            Mlast_i = +mi2;
            rlast_i = +Ri2;
            Ri3 = Ri2 * aad::cbrt(Mfit / Mlast_i);
            Pi3 = Pi2 - (Mfit - Mlast_i) * T(G) * Mlast_i / (T(4 * pi) * aad::pow(rlast_i, T(4)));
            Ti3 = (Tprev2 * (Mlast_i - Mfit) + Ti2 * (Mfit - Mprev2)) / (Mlast_i - Mprev2);
        } else {
            Ri3 = +Ri2;
            Pi3 = +Pi2;
            Ti3 = +Ti2;
        }
        // ---- outside-in: surface, mantle, then the core if the fitting mass lies there ----
        ph_s = magrathea_find_phase(1, P0, Tsurf);
    }
    const bool ok8 = ok7 && !(ph_s < 0);
    if (ok8) {
        rho_surf = eos_density(P0, Tsurf, T(-1), ph_s);
    }
    const bool ok9 = ok8 && !(!magrathea_finite(rho_surf));
    if (ok9) {
        yo[0] = +Rp;
        yo[1] = P0;
        yo[2] = Tsurf;
        mo0 = Mtot - Mtot;
        h_o0 = P0 * aad::pow(Rp, T(4)) / (T(1000 * G) * Mtot);
        ph_o0 = magrathea_find_phase(1, P0, Tsurf);
    }
    const bool ok10 = ok9 && !(ph_o0 < 0);
    if (ok10) {
        rs_o0v = eos_density(P0, Tsurf, T(-1), ph_o0);
        rs_o0 = rs_o0v;
        me_o0 = aad::min(Mtot - Mfit, Mm * T(ME));
        for (int j = 0; j < 3; ++j) { yo_v[j] = yo[j].v; }
        integrate_layer(mo0.v, yo_v, h_o0.v, rs_o0.v, me_o0.v, Mtot.v, T(P_max), ode_tol, -1, 1, ph_o0, oo0_v, ctlo0);
        for (int j = 0; j < 4; ++j) { oo0[j] = oo0_v[j]; }
        mo1 = +oo0[0];
        Ro1 = +oo0[1];
        Po1 = +oo0[2];
        To1 = +oo0[3];
        Mnext1 = ctlo0[1];
        Pnext1 = ctlo0[2];
        Tnext1 = ctlo0[3];
    }
    const bool ok11 = ok10 && !(!magrathea_finite(mo1.v));
    const bool bco = ok11 && !(mo1.v > T(1 - 1E-15) * (Mtot.v - Mfit.v) || Po1.v >= T(P_max));
    if (bco) {
        yc[0] = +Ro1;
        yc[1] = +Po1;
        yc[2] = +To1;
        ph_o1 = magrathea_find_phase(0, Po1.v, To1.v);
    }
    const bool ok12 = ok11 && !(bco && ph_o1 < 0);
    if (ok12) {
        if (bco) {
            rg_o1 = T(-1);
            rs_o1 = eos_density(Po1.v, To1.v, rg_o1.v, ph_o1);
            h_o1 = aad::pow(Ro1, T(4)) * Po1 / (T(1000 * G) * (Mtot - mo1));
            me_o1 = aad::min(Mtot - Mfit, Mtot);
            for (int j = 0; j < 3; ++j) { yc_v[j] = yc[j].v; }
            integrate_layer(mo1.v, yc_v, h_o1.v, rs_o1.v, me_o1.v, Mtot.v, T(P_max), ode_tol, -1, 0, ph_o1, oo1_v, ctlo1);
            for (int j = 0; j < 4; ++j) { oo1[j] = oo1_v[j]; }
            mo2 = +oo1[0];
            Ro2 = +oo1[1];
            Po2 = +oo1[2];
            To2 = +oo1[3];
            Mnext2 = ctlo1[1];
            Pnext2 = ctlo1[2];
            Tnext2 = ctlo1[3];
        } else {
            mo2 = +mo1;
            Ro2 = +Ro1;
            Po2 = +Po1;
            To2 = +To1;
            Mnext2 = Mnext1;
            Pnext2 = Pnext1;
            Tnext2 = Tnext1;
        }
    }
    const bool ok13 = ok12 && !(bco && !magrathea_finite(mo2.v));
    const bool bex2 = ok13 && (mo2.v < T(0.999) * (Mtot.v - Mfit.v) && Po2.v > T(9E14));
    if (ok13) {
        if (bex2) {
            // radius reached 0 before the fitting mass: extrapolate to it
            Mlast_o = Mtot - mo2;
            Ro3 = aad::cbrt(aad::pow(Ro2, T(3)) - T(3) * (Mtot - mo2 - Mfit) / T(4 * pi));
            Po3 = (Pnext2 * (Mlast_o - Mfit) + Po2 * (Mfit - Mnext2)) / (Mlast_o - Mnext2);
            To3 = (Tnext2 * (Mlast_o - Mfit) + To2 * (Mfit - Mnext2)) / (Mlast_o - Mnext2);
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
    if (ok13) {
        adj(F[2]) = (Ti3 - To3) / (Ti3 + To3);
        adj(F[1]) = (Pi3 - Po3) / (Pi3 + Po3);
        adj(F[0]) = (Ri3 - Ro3) / (Ri3 + Ro3);
        if (bex2) {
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
    if (ok12) {
        if (bco) {
            adj(To2) = +oo1[3];
            adj(Po2) = +oo1[2];
            adj(Ro2) = +oo1[1];
            adj(mo2) = +oo1[0];
            integrate_layer_adj(mo1, yc, h_o1, rs_o1, me_o1, Mtot, T(P_max), ode_tol, -1, 0, ph_o1, oo1, ctlo1);
            adj(me_o1) = aad::min(Mtot - Mfit, Mtot);
            adj(h_o1) = aad::pow(Ro1, T(4)) * Po1 / (T(1000 * G) * (Mtot - mo1));
            eos_density_adj(Po1, To1, rg_o1, ph_o1, rs_o1);
            adj(rg_o1) = T(-1);
        } else {
            adj(To2) = +To1;
            adj(Po2) = +Po1;
            adj(Ro2) = +Ro1;
            adj(mo2) = +mo1;
        }
    }
    if (bco) {
        adj(yc[2]) = +To1;
        adj(yc[1]) = +Po1;
        adj(yc[0]) = +Ro1;
    }
    if (ok10) {
        adj(To1) = +oo0[3];
        adj(Po1) = +oo0[2];
        adj(Ro1) = +oo0[1];
        adj(mo1) = +oo0[0];
        integrate_layer_adj(mo0, yo, h_o0, rs_o0, me_o0, Mtot, T(P_max), ode_tol, -1, 1, ph_o0, oo0, ctlo0);
        adj(me_o0) = aad::min(Mtot - Mfit, Mm * T(ME));
        adj(rs_o0) = rs_o0v;
    }
    if (ok9) {
        adj(h_o0) = P0 * aad::pow(Rp, T(4)) / (T(1000 * G) * Mtot);
        adj(mo0) = Mtot - Mtot;
        adj(yo[2]) = Tsurf;
        adj(yo[1]) = P0;
        adj(yo[0]) = +Rp;
    }
    if (ok7) {
        if (bex) {
            adj(Ti3) = (Tprev2 * (Mlast_i - Mfit) + Ti2 * (Mfit - Mprev2)) / (Mlast_i - Mprev2);
            adj(Pi3) = Pi2 - (Mfit - Mlast_i) * T(G) * Mlast_i / (T(4 * pi) * aad::pow(rlast_i, T(4)));
            adj(Ri3) = Ri2 * aad::cbrt(Mfit / Mlast_i);
            adj(rlast_i) = +Ri2;
            adj(Mlast_i) = +mi2;
        } else {
            adj(Ti3) = +Ti2;
            adj(Pi3) = +Pi2;
            adj(Ri3) = +Ri2;
        }
    }
    if (ok6) {
        if (bml) {
            adj(Ti2) = +oi1[3];
            adj(Pi2) = +oi1[2];
            adj(Ri2) = +oi1[1];
            adj(mi2) = +oi1[0];
            integrate_layer_adj(mi1, ym, h_i1, rs_i1, me_i1, Mtot, P0, ode_tol, 1, 1, ph_i1, oi1, ctli1);
            adj(me_i1) = aad::min(Mfit, (Mc + Mm) * T(ME));
            adj(h_i1) = aad::pow(Ri1, T(4)) * Pi1 / (T(1000 * G) * mi1);
            eos_density_adj(Pi1, T1, rg_i1, ph_i1, rs_i1);
            adj(rg_i1) = T(-1);
        } else {
            adj(Ti2) = +Ti1;
            adj(Pi2) = +Pi1;
            adj(Ri2) = +Ri1;
            adj(mi2) = +mi1;
        }
    }
    if (bml) {
        adj(ym[2]) = +Ti1;
        adj(ym[1]) = +Pi1;
        adj(ym[0]) = +Ri1;
    }
    if (ok4) {
        adj(Ti1) = +oi0[3];
        adj(Pi1) = +oi0[2];
        adj(Ri1) = +oi0[1];
        adj(mi1) = +oi0[0];
        integrate_layer_adj(M1, yi, h_i0, rs_i0, me_i0, Mtot, P0, ode_tol, 1, 0, ph_i0, oi0, ctli0);
        adj(me_i0) = aad::min(Mfit, Mc * T(ME));
        adj(h_i0) = T(0.25) * M1;
        eos_density_adj(P1, T1, rg_i0, ph_i0, rs_i0);
        adj(rg_i0) = T(-1);
    }
    if (ok3) {
        adj(yi[2]) = +T1;
        adj(yi[1]) = +P1;
        adj(yi[0]) = +r1;
    }
    if (ok2) {
        adj(T1) = Tc + dTdP * (P1 / T(1E10) - Pc / T(1E10));
        adj(dTdP) = -Vc * dTdV / (rho_s * dP_s);
        eos_dP_adj(rho_s, Tc, ph_c, 0, dP_s);
        adj(dTdV) = -gam * Tc / Vc;
        adj(gam) = T(gammainf) + T(gamma0 - gammainf) * aad::pow(Vc / T(V0), T(beta));
        adj(Vc) = T(mmol) / rho_s;
        eos_density_adj(Pc_s, Tc, rho_g, ph_c, rho_s);
        adj(Pc_s) = Pc_GPa * T(1E10);
        adj(Pc_GPa) = Pc / T(1E10);
        if (bg) { adj(rho_g) = T(mmol / V0) + P1 / T(1E13); } else { adj(rho_g) = +rho_c; }
        adj(P1) = Pc - T(2 * pi * G) * ((rho_c * r1) * (rho_c * r1)) / T(3.);
        adj(r1) = aad::cbrt(T(3) * M1 / (T(4 * pi) * rho_c));
        adj(M1) = aad::min(T(1E14), T(0.9) * Mc * T(ME));
    }
    if (ok1) {
        eos_density_adj(Pc, Tc, rg_c, ph_c, rho_c);
        adj(rg_c) = T(-1);
    }
    if (bfit) { adj(Mfit) = Mfit0 + T(2E-4) * Mtot; } else { adj(Mfit) = +Mfit0; }
    adj(Mfit0) = T(0.2) * Mtot;
    adj(Mtot) = (Mc + Mm) * T(ME);
    adj(Mm) = (T(1) - fc) * M;
    adj(Mc) = fc * M;
}
