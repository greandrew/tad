// src/adjoint/shot_residual_adj.hpp — adjoint of src/forward/tierC/shot_residual.hpp::shot_residual (derived via
// derive-adjoint). Host only (AAD_HOST, registry profile = "host"): it calls integrate_layer, which is host-only. The body
// has no loop of its own (the `for k` loops run over independent array elements, no storage); every uncapped loop lives in
// integrate_layer_adj. Rp, Pc, Tc, M and fc are differentiated inputs; Tsurf, P0 and ode_tol keep their forward position
// as plain T (R7). F[0..2] are pure output slots (§4 array parameter), each written once: the forward's leading
// `F[i] = NaN` and its early returns become one assignment per path at the end (NaN on every failure path).
// SSA key (statement numbers of the TBR line): 1 Mc, 2 Mm, 3 Mtot, 4 Mfit0, 5 bfit, 6 Mfit, 7 ph_c/ok1, 8 phase table,
// 9 rg_c, 10 rho_c, 11 ok2/bg, 12 M1, 13 r1, 14 P1, 15 rho_g, 16 Pc_GPa, 17 Ps (the argument Pc_GPa·1e10), 18 rho_s,
// 19 Vc, 20 gam, 21 dTdV, 22 dPr (the eos_dP call), 23 dTdP, 24 T1, 25 rho1/ok3, 26 yi, 27 ph_i0/ok4, 28 rg_i0, 29 rs_i0,
// 30 h_i0, 31 me_i0, 32 oi0/ctl_i0 (core, inside-out), 33 ok5/bm, 34 ym, 35 ph_i1/ok6, 36 rg_i1, 37 rs_i1, 38 h_i1,
// 39 me_i1, 40 oi1/ctl_i1 (mantle, inside-out), 41 ok7, 42 mi, Ri, Pi, Ti, Mprev, Tprev (merge after the mantle branch),
// 43 bx, 44 Mlast_i, rlast_i, Rif, Pif, Tif (P0 extrapolation or copies), 45 ph_s/ok8/rho_surf/ok9, 46 yo, 47 mo0,
// 48 h_o0, 49 ph_o0/ok10, 50 rs_o0, 51 me_o0, 52 oo0/ctl_o0 (mantle, outside-in), 53 ok11/bo, 54 yc, 55 ph_o1/ok12,
// 56 rg_o1, 57 rs_o1, 58 h_o1, 59 me_o1, 60 oo1/ctl_o1 (core, outside-in), 61 ok13, 62 mo, Ro, Po, To, Mnext, Pnext,
// Tnext (merge after the core branch), 63 by, 64 Mlast_o, Rof, Pof, Tof (radius-0 extrapolation or copies), 65 F.
// Early returns: each `if (…) return;` is recorded once as the chain ok1 … ok13 (okK = ok(K-1) && the check), and each
// stretch of the forward between two checks is the block `if (okK) { … }`, mirrored as the same block in reverse order.
// Arguments that are expressions or constants become SSA locals: the density guess S(-1) of eos_density is an ad<T>
// constant (rg_*, eos_density_adj takes ad<T>&), P0 and Tsurf enter the outside-in start state yo as ad<T> constants and
// rs_o0 (eos_density on constants only) is an ad<T> holding a plain-T value, because integrate_layer_adj takes ad<T>&
// there (precedent: integrate_layer_adj's DY[0][k] = T(0)); their mirrors consume their adjoints. rho1 and rho_surf feed
// only finiteness checks: plain T (R7), forward sweep only. The fitting-point grid values Mprev, Tprev, Mnext, Pnext,
// Tnext come from integrate_layer's non-differentiated ctl output: plain T (R7), no reverse statement. Composite calls
// (§4): eos_density, eos_dP and integrate_layer on values in the forward sweep (integrate_layer with plain-T value views
// for its array arguments, precedent rkf45_step_adj), their _adj on the ad<T> objects at the mirrored positions;
// magrathea_find_phase and magrathea_finite on values only (control).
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
    // TBR: pi R7 constant; G R7 constant; ME R7 constant; P_max R7 constant; mFe R7 constant; Mc (stmt 1) live; Mm (stmt 2) live; Mtot (stmt 3) live; Mfit0 (stmt 4) live; bfit (stmt 5) recorded once (R4); Mfit (stmt 6) live; ph_c (stmt 7) control integer recorded once (R7); ok1 (stmt 7) recorded once (R4); mmol (stmt 8) R7 constant; V0 (stmt 8) R7 constant; gamma0 (stmt 8) R7 constant; beta (stmt 8) R7 constant; gammainf (stmt 8) R7 constant; rg_c (stmt 9) live; rho_c (stmt 10) live; ok2 (stmt 11) recorded once (R4); bg (stmt 11) recorded once (R4); M1 (stmt 12) live; r1 (stmt 13) live; P1 (stmt 14) live; rho_g (stmt 15) live; Pc_GPa (stmt 16) live; Ps (stmt 17) live; rho_s (stmt 18) live; Vc (stmt 19) live; gam (stmt 20) live; dTdV (stmt 21) live; dPr (stmt 22) live; dTdP (stmt 23) live; T1 (stmt 24) live; rho1 (stmt 25) plain T (R7), forward sweep only; ok3 (stmt 25) recorded once (R4); yi[k] (stmt 26) live per element; ph_i0 (stmt 27) control integer recorded once (R7); ok4 (stmt 27) recorded once (R4); rg_i0 (stmt 28) live; rs_i0 (stmt 29) live; h_i0 (stmt 30) live; me_i0 (stmt 31) live; yi_v[k] plain-T value view (R7), forward sweep only; oi0_v[k] plain-T value view (R7), forward sweep only; oi0[k] (stmt 32) live per element; ctl_i0[k] (stmt 32) non-differentiated output (R7), no reverse statement; ok5 (stmt 33) recorded once (R4); bm (stmt 33) recorded once (R4); ym[k] (stmt 34) live per element; ph_i1 (stmt 35) control integer recorded once (R7); ok6 (stmt 35) recorded once (R4); rg_i1 (stmt 36) live; rs_i1 (stmt 37) live; h_i1 (stmt 38) live; me_i1 (stmt 39) live; ym_v[k] plain-T value view (R7), forward sweep only; oi1_v[k] plain-T value view (R7), forward sweep only; oi1[k] (stmt 40) live per element; ctl_i1[k] (stmt 40) non-differentiated output (R7), no reverse statement; ok7 (stmt 41) recorded once (R4); mi (stmt 42) live; Ri (stmt 42) live; Pi (stmt 42) live; Ti (stmt 42) live; Mprev (stmt 42) plain T (R7), no reverse statement; Tprev (stmt 42) plain T (R7), no reverse statement; bx (stmt 43) recorded once (R4); Mlast_i (stmt 44) live; rlast_i (stmt 44) live; Rif (stmt 44) live; Pif (stmt 44) live; Tif (stmt 44) live; ph_s (stmt 45) control integer recorded once (R7); ok8 (stmt 45) recorded once (R4); rho_surf (stmt 45) plain T (R7), forward sweep only; ok9 (stmt 45) recorded once (R4); yo[k] (stmt 46) live per element; mo0 (stmt 47) live; h_o0 (stmt 48) live; ph_o0 (stmt 49) control integer recorded once (R7); ok10 (stmt 49) recorded once (R4); rs_o0 (stmt 50) live; me_o0 (stmt 51) live; yo_v[k] plain-T value view (R7), forward sweep only; oo0_v[k] plain-T value view (R7), forward sweep only; oo0[k] (stmt 52) live per element; ctl_o0[k] (stmt 52) non-differentiated output (R7), no reverse statement; ok11 (stmt 53) recorded once (R4); bo (stmt 53) recorded once (R4); yc[k] (stmt 54) live per element; ph_o1 (stmt 55) control integer recorded once (R7); ok12 (stmt 55) recorded once (R4); rg_o1 (stmt 56) live; rs_o1 (stmt 57) live; h_o1 (stmt 58) live; me_o1 (stmt 59) live; yc_v[k] plain-T value view (R7), forward sweep only; oo1_v[k] plain-T value view (R7), forward sweep only; oo1[k] (stmt 60) live per element; ctl_o1[k] (stmt 60) non-differentiated output (R7), no reverse statement; ok13 (stmt 61) recorded once (R4); mo (stmt 62) live; Ro (stmt 62) live; Po (stmt 62) live; To (stmt 62) live; Mnext (stmt 62) plain T (R7), no reverse statement; Pnext (stmt 62) plain T (R7), no reverse statement; Tnext (stmt 62) plain T (R7), no reverse statement; by (stmt 63) recorded once (R4); Mlast_o (stmt 64) live; Rof (stmt 64) live; Pof (stmt 64) live; Tof (stmt 64) live
    // ARGS: Rp private; Pc private; Tc private; M private; fc private; F private
    // ---- forward sweep ----
    constexpr double pi = 3.14159265359;
    constexpr double G = 6.67384E-8;
    constexpr double ME = 5.9722E27;
    constexpr double P_max = 1E15;
    constexpr double mFe = 55.845;
    aad::ad<T> Mfit;
    aad::ad<T> rg_c;
    aad::ad<T> rho_c;
    aad::ad<T> M1;
    aad::ad<T> r1;
    aad::ad<T> P1;
    aad::ad<T> rho_g;
    aad::ad<T> Pc_GPa;
    aad::ad<T> Ps;
    aad::ad<T> rho_s;
    aad::ad<T> Vc;
    aad::ad<T> gam;
    aad::ad<T> dTdV;
    aad::ad<T> dPr;
    aad::ad<T> dTdP;
    aad::ad<T> T1;
    aad::ad<T> yi[3];
    aad::ad<T> rg_i0;
    aad::ad<T> rs_i0;
    aad::ad<T> h_i0;
    aad::ad<T> me_i0;
    aad::ad<T> oi0[4];
    aad::ad<T> ym[3];
    aad::ad<T> rg_i1;
    aad::ad<T> rs_i1;
    aad::ad<T> h_i1;
    aad::ad<T> me_i1;
    aad::ad<T> oi1[4];
    aad::ad<T> mi;
    aad::ad<T> Ri;
    aad::ad<T> Pi;
    aad::ad<T> Ti;
    aad::ad<T> Mlast_i;
    aad::ad<T> rlast_i;
    aad::ad<T> Rif;
    aad::ad<T> Pif;
    aad::ad<T> Tif;
    aad::ad<T> yo[3];
    aad::ad<T> mo0;
    aad::ad<T> h_o0;
    aad::ad<T> rs_o0;
    aad::ad<T> me_o0;
    aad::ad<T> oo0[4];
    aad::ad<T> yc[3];
    aad::ad<T> rg_o1;
    aad::ad<T> rs_o1;
    aad::ad<T> h_o1;
    aad::ad<T> me_o1;
    aad::ad<T> oo1[4];
    aad::ad<T> mo;
    aad::ad<T> Ro;
    aad::ad<T> Po;
    aad::ad<T> To;
    aad::ad<T> Mlast_o;
    aad::ad<T> Rof;
    aad::ad<T> Pof;
    aad::ad<T> Tof;
    T yi_v[3];
    T ym_v[3];
    T yo_v[3];
    T yc_v[3];
    T oi0_v[4];
    T oi1_v[4];
    T oo0_v[4];
    T oo1_v[4];
    T ctl_i0[4];
    T ctl_i1[4];
    T ctl_o0[4];
    T ctl_o1[4];
    T Mprev;
    T Tprev;
    T Mnext;
    T Pnext;
    T Tnext;
    aad::ad<T> Mc = fc * M;
    aad::ad<T> Mm = (T(1) - fc) * M;
    aad::ad<T> Mtot = (Mc + Mm) * T(ME);
    aad::ad<T> Mfit0 = T(0.2) * Mtot;
    const bool bfit = (aad::abs(Mc.v * T(ME) - Mfit0.v) / Mtot.v < T(1E-4) && Mm.v * T(ME) > T(5E-4) * Mtot.v);
    if (bfit) { Mfit = Mfit0 + T(2E-4) * Mtot; } else { Mfit = +Mfit0; }
    const int ph_c = magrathea_find_phase(0, Pc.v, Tc.v);
    const bool ok1 = (ph_c >= 0);
    double mmol, V0, gamma0, beta, gammainf;
    switch (ph_c) {
    case 0: mmol = mFe; V0 = mFe / 8.43; gamma0 = 2.09; beta = 1.01; gammainf = 0.0500; break;
    case 1: mmol = mFe; V0 = 7.957; gamma0 = 2.033; beta = 1.168; gammainf = 0; break;
    default: mmol = NAN; V0 = NAN; gamma0 = NAN; beta = NAN; gammainf = NAN; break;
    }
    if (ok1) {
        rg_c = T(-1);
        rho_c = eos_density(Pc.v, Tc.v, rg_c.v, ph_c);
    }
    const bool ok2 = ok1 && magrathea_finite(rho_c.v);
    const bool bg = (rho_c.v < T(0.01) || !magrathea_finite(rho_c.v));
    if (ok2) {
        M1 = aad::min(T(1E14), T(0.9) * Mc * T(ME));
        r1 = aad::cbrt(T(3) * M1 / (T(4 * pi) * rho_c));
        P1 = Pc - T(2 * pi * G) * ((rho_c * r1) * (rho_c * r1)) / T(3.);
        if (bg) { rho_g = T(mmol / V0) + P1 / T(1E13); } else { rho_g = +rho_c; }
        Pc_GPa = Pc / T(1E10);
        Ps = Pc_GPa * T(1E10);
        rho_s = eos_density(Ps.v, Tc.v, rho_g.v, ph_c);
        Vc = T(mmol) / rho_s;
        gam = T(gammainf) + T(gamma0 - gammainf) * aad::pow(Vc / T(V0), T(beta));
        dTdV = -gam * Tc / Vc;
        dPr = eos_dP(rho_s.v, Tc.v, ph_c, 0);
        dTdP = -Vc * dTdV / (rho_s * dPr);
        T1 = Tc + dTdP * (P1 / T(1E10) - Pc / T(1E10));
    }
    const T rho1 = ok2 ? eos_density(P1.v, T1.v, rho_s.v, ph_c) : T(NAN);
    const bool ok3 = ok2 && magrathea_finite(rho1) && magrathea_finite(T1.v);
    if (ok3) {
        yi[0] = +r1;
        yi[1] = +P1;
        yi[2] = +T1;
    }
    const int ph_i0 = ok3 ? magrathea_find_phase(0, P1.v, T1.v) : -1;
    const bool ok4 = ok3 && (ph_i0 >= 0);
    if (ok4) {
        rg_i0 = T(-1);
        rs_i0 = eos_density(P1.v, T1.v, rg_i0.v, ph_i0);
        h_i0 = T(0.25) * M1;
        me_i0 = aad::min(Mfit, Mc * T(ME));
        for (int k = 0; k < 3; ++k) { yi_v[k] = yi[k].v; }
        integrate_layer(M1.v, yi_v, h_i0.v, rs_i0.v, me_i0.v, Mtot.v, P0, ode_tol, 1, 0, ph_i0, oi0_v, ctl_i0);
        for (int k = 0; k < 4; ++k) { oi0[k] = oi0_v[k]; }
    }
    const bool ok5 = ok4 && magrathea_finite(oi0[0].v);
    const bool bm = ok5 && !(oi0[0].v > T(1 - 1E-15) * Mfit.v || oi0[2].v <= P0);
    if (bm) {
        for (int k = 0; k < 3; ++k) { ym[k] = +oi0[k + 1]; }
    }
    const int ph_i1 = bm ? magrathea_find_phase(1, oi0[2].v, oi0[3].v) : -1;
    const bool ok6 = ok5 && (!bm || ph_i1 >= 0);
    if (ok6 && bm) {
        rg_i1 = T(-1);
        rs_i1 = eos_density(oi0[2].v, T1.v, rg_i1.v, ph_i1);
        h_i1 = aad::pow(oi0[1], T(4)) * oi0[2] / (T(1000 * G) * oi0[0]);
        me_i1 = aad::min(Mfit, (Mc + Mm) * T(ME));
        for (int k = 0; k < 3; ++k) { ym_v[k] = ym[k].v; }
        integrate_layer(oi0[0].v, ym_v, h_i1.v, rs_i1.v, me_i1.v, Mtot.v, P0, ode_tol, 1, 1, ph_i1, oi1_v, ctl_i1);
        for (int k = 0; k < 4; ++k) { oi1[k] = oi1_v[k]; }
    }
    const bool ok7 = ok6 && (!bm || magrathea_finite(oi1[0].v));
    if (ok7) {
        if (bm) {
            mi = +oi1[0];
            Ri = +oi1[1];
            Pi = +oi1[2];
            Ti = +oi1[3];
            Mprev = ctl_i1[1];
            Tprev = ctl_i1[3];
        } else {
            mi = +oi0[0];
            Ri = +oi0[1];
            Pi = +oi0[2];
            Ti = +oi0[3];
            Mprev = ctl_i0[1];
            Tprev = ctl_i0[3];
        }
    }
    const bool bx = ok7 && (mi.v < T(0.999) * Mfit.v && Pi.v <= P0);
    if (ok7) {
        if (bx) {
            Mlast_i = +mi;
            rlast_i = +Ri;
            Rif = Ri * aad::cbrt(Mfit / Mlast_i);
            Pif = Pi - (Mfit - Mlast_i) * T(G) * Mlast_i / (T(4 * pi) * aad::pow(rlast_i, T(4)));
            Tif = (Tprev * (Mlast_i - Mfit) + Ti * (Mfit - Mprev)) / (Mlast_i - Mprev);
        } else {
            Rif = +Ri;
            Pif = +Pi;
            Tif = +Ti;
        }
    }
    const int ph_s = ok7 ? magrathea_find_phase(1, P0, Tsurf) : -1;
    const bool ok8 = ok7 && (ph_s >= 0);
    const T rho_surf = ok8 ? eos_density(P0, Tsurf, T(-1), ph_s) : T(NAN);
    const bool ok9 = ok8 && magrathea_finite(rho_surf);
    if (ok9) {
        yo[0] = +Rp;
        yo[1] = P0;
        yo[2] = Tsurf;
        mo0 = Mtot - Mtot;
        h_o0 = P0 * aad::pow(Rp, T(4)) / (T(1000 * G) * Mtot);
    }
    const int ph_o0 = ok9 ? magrathea_find_phase(1, P0, Tsurf) : -1;
    const bool ok10 = ok9 && (ph_o0 >= 0);
    if (ok10) {
        rs_o0 = eos_density(P0, Tsurf, T(-1), ph_o0);
        me_o0 = aad::min(Mtot - Mfit, Mm * T(ME));
        for (int k = 0; k < 3; ++k) { yo_v[k] = yo[k].v; }
        integrate_layer(mo0.v, yo_v, h_o0.v, rs_o0.v, me_o0.v, Mtot.v, T(P_max), ode_tol, -1, 1, ph_o0, oo0_v, ctl_o0);
        for (int k = 0; k < 4; ++k) { oo0[k] = oo0_v[k]; }
    }
    const bool ok11 = ok10 && magrathea_finite(oo0[0].v);
    const bool bo = ok11 && !(oo0[0].v > T(1 - 1E-15) * (Mtot.v - Mfit.v) || oo0[2].v >= T(P_max));
    if (bo) {
        for (int k = 0; k < 3; ++k) { yc[k] = +oo0[k + 1]; }
    }
    const int ph_o1 = bo ? magrathea_find_phase(0, oo0[2].v, oo0[3].v) : -1;
    const bool ok12 = ok11 && (!bo || ph_o1 >= 0);
    if (ok12 && bo) {
        rg_o1 = T(-1);
        rs_o1 = eos_density(oo0[2].v, oo0[3].v, rg_o1.v, ph_o1);
        h_o1 = aad::pow(oo0[1], T(4)) * oo0[2] / (T(1000 * G) * (Mtot - oo0[0]));
        me_o1 = aad::min(Mtot - Mfit, Mtot);
        for (int k = 0; k < 3; ++k) { yc_v[k] = yc[k].v; }
        integrate_layer(oo0[0].v, yc_v, h_o1.v, rs_o1.v, me_o1.v, Mtot.v, T(P_max), ode_tol, -1, 0, ph_o1, oo1_v, ctl_o1);
        for (int k = 0; k < 4; ++k) { oo1[k] = oo1_v[k]; }
    }
    const bool ok13 = ok12 && (!bo || magrathea_finite(oo1[0].v));
    if (ok13) {
        if (bo) {
            mo = +oo1[0];
            Ro = +oo1[1];
            Po = +oo1[2];
            To = +oo1[3];
            Mnext = ctl_o1[1];
            Pnext = ctl_o1[2];
            Tnext = ctl_o1[3];
        } else {
            mo = +oo0[0];
            Ro = +oo0[1];
            Po = +oo0[2];
            To = +oo0[3];
            Mnext = ctl_o0[1];
            Pnext = ctl_o0[2];
            Tnext = ctl_o0[3];
        }
    }
    const bool by = ok13 && (mo.v < T(0.999) * (Mtot.v - Mfit.v) && Po.v > T(9E14));
    if (ok13) {
        if (by) {
            Mlast_o = Mtot - mo;
            Rof = aad::cbrt(aad::pow(Ro, T(3)) - T(3) * (Mtot - mo - Mfit) / T(4 * pi));
            Pof = (Pnext * (Mlast_o - Mfit) + Po * (Mfit - Mnext)) / (Mlast_o - Mnext);
            Tof = (Tnext * (Mlast_o - Mfit) + To * (Mfit - Mnext)) / (Mlast_o - Mnext);
        } else {
            Rof = +Ro;
            Pof = +Po;
            Tof = +To;
        }
        F[0] = (Rif - Rof) / (Rif + Rof);
        F[1] = (Pif - Pof) / (Pif + Pof);
        F[2] = (Tif - Tof) / (Tif + Tof);
    } else {
        for (int k = 0; k < 3; ++k) { F[k] = T(NAN); }
    }
    // ---- reverse sweep ----
    if (ok13) {
        adj(F[2]) = (Tif - Tof) / (Tif + Tof);
        adj(F[1]) = (Pif - Pof) / (Pif + Pof);
        adj(F[0]) = (Rif - Rof) / (Rif + Rof);
        if (by) {
            adj(Tof) = (Tnext * (Mlast_o - Mfit) + To * (Mfit - Mnext)) / (Mlast_o - Mnext);
            adj(Pof) = (Pnext * (Mlast_o - Mfit) + Po * (Mfit - Mnext)) / (Mlast_o - Mnext);
            adj(Rof) = aad::cbrt(aad::pow(Ro, T(3)) - T(3) * (Mtot - mo - Mfit) / T(4 * pi));
            adj(Mlast_o) = Mtot - mo;
        } else {
            adj(Tof) = +To;
            adj(Pof) = +Po;
            adj(Rof) = +Ro;
        }
    } else {
        for (int k = 2; k >= 0; --k) { adj(F[k]) = T(NAN); }
    }
    if (ok13) {
        if (bo) {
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
    if (ok12 && bo) {
        integrate_layer_adj(oo0[0], yc, h_o1, rs_o1, me_o1, Mtot, T(P_max), ode_tol, -1, 0, ph_o1, oo1, ctl_o1);
        adj(me_o1) = aad::min(Mtot - Mfit, Mtot);
        adj(h_o1) = aad::pow(oo0[1], T(4)) * oo0[2] / (T(1000 * G) * (Mtot - oo0[0]));
        eos_density_adj(oo0[2], oo0[3], rg_o1, ph_o1, rs_o1);
        adj(rg_o1) = T(-1);
    }
    if (bo) {
        for (int k = 2; k >= 0; --k) { adj(yc[k]) = +oo0[k + 1]; }
    }
    if (ok10) {
        integrate_layer_adj(mo0, yo, h_o0, rs_o0, me_o0, Mtot, T(P_max), ode_tol, -1, 1, ph_o0, oo0, ctl_o0);
        adj(me_o0) = aad::min(Mtot - Mfit, Mm * T(ME));
        adj(rs_o0) = eos_density(P0, Tsurf, T(-1), ph_o0);
    }
    if (ok9) {
        adj(h_o0) = P0 * aad::pow(Rp, T(4)) / (T(1000 * G) * Mtot);
        adj(mo0) = Mtot - Mtot;
        adj(yo[2]) = Tsurf;
        adj(yo[1]) = P0;
        adj(yo[0]) = +Rp;
    }
    if (ok7) {
        if (bx) {
            adj(Tif) = (Tprev * (Mlast_i - Mfit) + Ti * (Mfit - Mprev)) / (Mlast_i - Mprev);
            adj(Pif) = Pi - (Mfit - Mlast_i) * T(G) * Mlast_i / (T(4 * pi) * aad::pow(rlast_i, T(4)));
            adj(Rif) = Ri * aad::cbrt(Mfit / Mlast_i);
            adj(rlast_i) = +Ri;
            adj(Mlast_i) = +mi;
        } else {
            adj(Tif) = +Ti;
            adj(Pif) = +Pi;
            adj(Rif) = +Ri;
        }
    }
    if (ok7) {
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
    if (ok6 && bm) {
        integrate_layer_adj(oi0[0], ym, h_i1, rs_i1, me_i1, Mtot, P0, ode_tol, 1, 1, ph_i1, oi1, ctl_i1);
        adj(me_i1) = aad::min(Mfit, (Mc + Mm) * T(ME));
        adj(h_i1) = aad::pow(oi0[1], T(4)) * oi0[2] / (T(1000 * G) * oi0[0]);
        eos_density_adj(oi0[2], T1, rg_i1, ph_i1, rs_i1);
        adj(rg_i1) = T(-1);
    }
    if (bm) {
        for (int k = 2; k >= 0; --k) { adj(ym[k]) = +oi0[k + 1]; }
    }
    if (ok4) {
        integrate_layer_adj(M1, yi, h_i0, rs_i0, me_i0, Mtot, P0, ode_tol, 1, 0, ph_i0, oi0, ctl_i0);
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
        adj(dTdP) = -Vc * dTdV / (rho_s * dPr);
        eos_dP_adj(rho_s, Tc, ph_c, 0, dPr);
        adj(dTdV) = -gam * Tc / Vc;
        adj(gam) = T(gammainf) + T(gamma0 - gammainf) * aad::pow(Vc / T(V0), T(beta));
        adj(Vc) = T(mmol) / rho_s;
        eos_density_adj(Ps, Tc, rho_g, ph_c, rho_s);
        adj(Ps) = Pc_GPa * T(1E10);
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
