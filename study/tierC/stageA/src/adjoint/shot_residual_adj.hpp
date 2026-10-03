// src/adjoint/shot_residual_adj.hpp — adjoint of src/forward/tierC/shot_residual.hpp::shot_residual (derived via
// derive-adjoint). Host only (AAD_HOST, registry profile = "host"): it calls integrate_layer_adj. Rp, Pc, Tc, M and fc are
// differentiated inputs; Tsurf, P0 and ode_tol keep their forward type and position (R7). F[0..2] are pure output slots
// (§4 array parameter), each written once: the forward's NaN pre-fill and its early returns are the recorded guard chain
// sA .. sM (R4, each guard the conjunction of the previous one and the forward's test), and the final assignment of F has
// one arm per outcome (sM: the residuals; else NaN, whose mirror consumes the seed and pushes nothing).
// SSA key: Mfit0 -> Mfit (bf, fitting_method); gc, gi0, gi1, go1 are the S(-1) density guesses of the eos_density calls,
// held in ad<T> locals because eos_density_adj takes the guess as ad<T>& (a constant local, mirrored adj(x) = T(-1);
// precedent DY[0][k] = T(0) in integrate_layer_adj); Pcx = Pc_GPa * 1e10 and dPs = eos_dP(...) are the call-argument
// locals of the adiabatic step; yi, ym, yo, yc are the forward's state arrays (+x value copies; yo[1] = P0, yo[2] = Tsurf
// are constants in integrate_layer_adj's ad<T> slots); hi0, hi1, ho0, ho1 the first steps, ei0, ei1, eo0, eo1 the
// m_end arguments; oi0, oi1, oo0, oo1 the out slots of the four integrate_layer calls and ci0, ci1, co0, co1 their
// non-differentiated ctl outputs (plain T, recomputed identically by integrate_layer_adj); mi0.. / mo1.. the copies of
// out, mi1.. / mo2.. their phi over the second leg (bm, bc), Ri2.. / Ro3.. the phi over the corrections (bxi, bxo).
// Mprev, Tprev, Mnext, Pnext, Tnext are the forward's S(ctl[k]) constants (plain T, R7). rho_surf depends on R7
// constants only (plain T, forward sweep only); rho1 is used only in the sC finiteness test (plain T from .v values,
// forward sweep only, R7); rs_o0 is the same constant in integrate_layer_adj's ad<T>& rho0 slot, its
// mirror the identical constant expression. The phase table (mmol, V0, gamma0, beta, gammainf) is R7 in single-
// assignment form. Composite calls (§4): eos_density, eos_dP, integrate_layer on values in the forward sweep (plain-T
// value views for integrate_layer's array arguments, precedent rkf45_step_adj), their _adj at the mirrored positions;
// magrathea_find_phase on values only (R7 control integers).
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
AAD_HOST void shot_residual_adj(aad::ad<T>& Rp, aad::ad<T>& Pc, aad::ad<T>& Tc, aad::ad<T>& M, aad::ad<T>& fc, T Tsurf, T P0,
                                T ode_tol, aad::ad<T> (&F)[3]) {
    // TBR: pi R7 constant; G R7 constant; ME R7 constant; P_max R7 constant; mFe R7 constant; Mc (stmt 1) live; Mm (stmt 2) live; Mtot (stmt 3) live; Mfit0 (stmt 4) live; bf recorded once (R4); Mfit (stmt 5) live; ph_c R7 control integer; sA recorded once (R4); mmol R7 constant; V0 R7 constant; gamma0 R7 constant; beta R7 constant; gammainf R7 constant; gc (stmt 6) live; rho_c (stmt 7) live; sB recorded once (R4); bg recorded once (R4); M1 (stmt 8) live; r1 (stmt 9) live; P1 (stmt 10) live; rho_g (stmt 11) live; Pc_GPa (stmt 12) live; Pcx (stmt 13) live; rho_s (stmt 14) live; Vc (stmt 15) live; gam (stmt 16) live; dTdV (stmt 17) live; dPs (stmt 18) live; dTdP (stmt 19) live; T1 (stmt 20) live; rho1 plain T (R7); sC recorded once (R4); yi[k] (stmt 22) live; ph_i0 R7 control integer; sD recorded once (R4); gi0 (stmt 23) live; rs_i0 (stmt 24) live; hi0 (stmt 25) live; ei0 (stmt 26) live; yi_v[k] plain-T value view (R7); oi0_v[k] plain-T value view (R7); oi0[k] (stmt 27) live; ci0[k] plain-T non-differentiated output (R7); mi0 (stmt 28) live; Ri0 (stmt 28) live; Pi0 (stmt 28) live; Ti0 (stmt 28) live; sE recorded once (R4); bm recorded once (R4); ym[k] (stmt 29) live; ph_i1 R7 control integer; sF recorded once (R4); gi1 (stmt 30) live; rs_i1 (stmt 31) live; hi1 (stmt 32) live; ei1 (stmt 33) live; ym_v[k] plain-T value view (R7); oi1_v[k] plain-T value view (R7); oi1[k] (stmt 34) live; ci1[k] plain-T non-differentiated output (R7); sG recorded once (R4); Mprev plain T (R7); Tprev plain T (R7); mi1 (stmt 35) live; Ri1 (stmt 35) live; Pi1 (stmt 35) live; Ti1 (stmt 35) live; bxi recorded once (R4); Mlast_i (stmt 36) live; rlast_i (stmt 36) live; Ri2 (stmt 37) live; Pi2 (stmt 37) live; Ti2 (stmt 37) live; ph_s R7 control integer; sH recorded once (R4); rho_surf plain T (R7); sI recorded once (R4); yo[k] (stmt 38) live; mo0 (stmt 39) live; ho0 (stmt 40) live; ph_o0 R7 control integer; sJ recorded once (R4); rs_o0 (stmt 41) live; eo0 (stmt 42) live; yo_v[k] plain-T value view (R7); oo0_v[k] plain-T value view (R7); oo0[k] (stmt 43) live; co0[k] plain-T non-differentiated output (R7); mo1 (stmt 44) live; Ro1 (stmt 44) live; Po1 (stmt 44) live; To1 (stmt 44) live; sK recorded once (R4); bc recorded once (R4); yc[k] (stmt 45) live; ph_o1 R7 control integer; sL recorded once (R4); go1 (stmt 46) live; rs_o1 (stmt 47) live; ho1 (stmt 48) live; eo1 (stmt 49) live; yc_v[k] plain-T value view (R7); oo1_v[k] plain-T value view (R7); oo1[k] (stmt 50) live; co1[k] plain-T non-differentiated output (R7); sM recorded once (R4); Mnext plain T (R7); Pnext plain T (R7); Tnext plain T (R7); mo2 (stmt 51) live; Ro2 (stmt 51) live; Po2 (stmt 51) live; To2 (stmt 51) live; bxo recorded once (R4); Mlast_o (stmt 52) live; Ro3 (stmt 53) live; Po3 (stmt 53) live; To3 (stmt 53) live
    // ARGS: Rp private; Pc private; Tc private; M private; fc private; F private
    // ---- forward sweep ----
    constexpr double pi = 3.14159265359;
    constexpr double G = 6.67384E-8;
    constexpr double ME = 5.9722E27;
    constexpr double P_max = 1E15;
    constexpr double mFe = 55.845;
    aad::ad<T> Mfit;
    aad::ad<T> gc;
    aad::ad<T> rho_c;
    aad::ad<T> M1;
    aad::ad<T> r1;
    aad::ad<T> P1;
    aad::ad<T> rho_g;
    aad::ad<T> Pc_GPa;
    aad::ad<T> Pcx;
    aad::ad<T> rho_s;
    aad::ad<T> Vc;
    aad::ad<T> gam;
    aad::ad<T> dTdV;
    aad::ad<T> dPs;
    aad::ad<T> dTdP;
    aad::ad<T> T1;
    aad::ad<T> yi[3];
    aad::ad<T> gi0;
    aad::ad<T> rs_i0;
    aad::ad<T> hi0;
    aad::ad<T> ei0;
    aad::ad<T> oi0[4];
    T ci0[4];
    aad::ad<T> mi0;
    aad::ad<T> Ri0;
    aad::ad<T> Pi0;
    aad::ad<T> Ti0;
    aad::ad<T> ym[3];
    aad::ad<T> gi1;
    aad::ad<T> rs_i1;
    aad::ad<T> hi1;
    aad::ad<T> ei1;
    aad::ad<T> oi1[4];
    T ci1[4];
    aad::ad<T> mi1;
    aad::ad<T> Ri1;
    aad::ad<T> Pi1;
    aad::ad<T> Ti1;
    aad::ad<T> Mlast_i;
    aad::ad<T> rlast_i;
    aad::ad<T> Ri2;
    aad::ad<T> Pi2;
    aad::ad<T> Ti2;
    aad::ad<T> yo[3];
    aad::ad<T> mo0;
    aad::ad<T> ho0;
    aad::ad<T> rs_o0;
    aad::ad<T> eo0;
    aad::ad<T> oo0[4];
    T co0[4];
    aad::ad<T> mo1;
    aad::ad<T> Ro1;
    aad::ad<T> Po1;
    aad::ad<T> To1;
    aad::ad<T> yc[3];
    aad::ad<T> go1;
    aad::ad<T> rs_o1;
    aad::ad<T> ho1;
    aad::ad<T> eo1;
    aad::ad<T> oo1[4];
    T co1[4];
    aad::ad<T> mo2;
    aad::ad<T> Ro2;
    aad::ad<T> Po2;
    aad::ad<T> To2;
    aad::ad<T> Mlast_o;
    aad::ad<T> Ro3;
    aad::ad<T> Po3;
    aad::ad<T> To3;
    aad::ad<T> Mc = fc * M;
    aad::ad<T> Mm = (T(1) - fc) * M;
    aad::ad<T> Mtot = (Mc + Mm) * T(ME);
    aad::ad<T> Mfit0 = T(0.2) * Mtot;
    const bool bf = (aad::abs(Mc.v * T(ME) - Mfit0.v) / Mtot.v < T(1E-4) && Mm.v * T(ME) > T(5E-4) * Mtot.v);
    if (bf) { Mfit = Mfit0 + T(2E-4) * Mtot; } else { Mfit = +Mfit0; }
    const int ph_c = magrathea_find_phase(0, Pc.v, Tc.v);
    const bool sA = (ph_c >= 0);
    double mmol, V0, gamma0, beta, gammainf;
    switch (ph_c) {
    case 0: mmol = mFe; V0 = mFe / 8.43; gamma0 = 2.09; beta = 1.01; gammainf = 0.0500; break;
    case 1: mmol = mFe; V0 = 7.957; gamma0 = 2.033; beta = 1.168; gammainf = 0; break;
    default: mmol = NAN; V0 = NAN; gamma0 = NAN; beta = NAN; gammainf = NAN; break;
    }
    if (sA) {
        gc = T(-1);
        rho_c = eos_density(Pc.v, Tc.v, gc.v, ph_c);
    }
    const bool sB = (sA && magrathea_finite(rho_c.v));
    const bool bg = (rho_c.v < T(0.01) || !magrathea_finite(rho_c.v));
    if (sB) {
        M1 = aad::min(T(1E14), T(0.9) * Mc * T(ME));
        r1 = aad::cbrt(T(3) * M1 / (T(4 * pi) * rho_c));
        P1 = Pc - T(2 * pi * G) * ((rho_c * r1) * (rho_c * r1)) / T(3.);
        if (bg) { rho_g = T(mmol / V0) + P1 / T(1E13); } else { rho_g = +rho_c; }
        Pc_GPa = Pc / T(1E10);
        Pcx = Pc_GPa * T(1E10);
        rho_s = eos_density(Pcx.v, Tc.v, rho_g.v, ph_c);
        Vc = T(mmol) / rho_s;
        gam = T(gammainf) + T(gamma0 - gammainf) * aad::pow(Vc / T(V0), T(beta));
        dTdV = -gam * Tc / Vc;
        dPs = eos_dP(rho_s.v, Tc.v, ph_c, 0);
        dTdP = -Vc * dTdV / (rho_s * dPs);
        T1 = Tc + dTdP * (P1 / T(1E10) - Pc / T(1E10));
    }
    const T rho1 = sB ? eos_density(P1.v, T1.v, rho_s.v, ph_c) : T(NAN);
    const bool sC = (sB && magrathea_finite(rho1) && magrathea_finite(T1.v));
    if (sC) {
        yi[0] = +r1;
        yi[1] = +P1;
        yi[2] = +T1;
    }
    const int ph_i0 = sC ? magrathea_find_phase(0, P1.v, T1.v) : -1;
    const bool sD = (sC && ph_i0 >= 0);
    if (sD) {
        gi0 = T(-1);
        rs_i0 = eos_density(P1.v, T1.v, gi0.v, ph_i0);
        hi0 = T(0.25) * M1;
        ei0 = aad::min(Mfit, Mc * T(ME));
        const T yi_v[3] = {yi[0].v, yi[1].v, yi[2].v};
        T oi0_v[4];
        integrate_layer(M1.v, yi_v, hi0.v, rs_i0.v, ei0.v, Mtot.v, P0, ode_tol, 1, 0, ph_i0, oi0_v, ci0);
        for (int k = 0; k < 4; ++k) { oi0[k] = oi0_v[k]; }
        mi0 = +oi0[0];
        Ri0 = +oi0[1];
        Pi0 = +oi0[2];
        Ti0 = +oi0[3];
    }
    const bool sE = (sD && magrathea_finite(mi0.v));
    const bool bm = (sE && !(mi0.v > T(1 - 1E-15) * Mfit.v || Pi0.v <= P0));
    if (bm) {
        ym[0] = +Ri0;
        ym[1] = +Pi0;
        ym[2] = +Ti0;
    }
    const int ph_i1 = bm ? magrathea_find_phase(1, Pi0.v, Ti0.v) : -1;
    const bool sF = (bm && ph_i1 >= 0);
    if (sF) {
        gi1 = T(-1);
        rs_i1 = eos_density(Pi0.v, T1.v, gi1.v, ph_i1);
        hi1 = aad::pow(Ri0, T(4)) * Pi0 / (T(1000 * G) * mi0);
        ei1 = aad::min(Mfit, (Mc + Mm) * T(ME));
        const T ym_v[3] = {ym[0].v, ym[1].v, ym[2].v};
        T oi1_v[4];
        integrate_layer(mi0.v, ym_v, hi1.v, rs_i1.v, ei1.v, Mtot.v, P0, ode_tol, 1, 1, ph_i1, oi1_v, ci1);
        for (int k = 0; k < 4; ++k) { oi1[k] = oi1_v[k]; }
    }
    const bool sG = (sE && (!bm || (sF && magrathea_finite(oi1[0].v))));
    const T Mprev = sG ? (bm ? ci1[1] : ci0[1]) : T(NAN);
    const T Tprev = sG ? (bm ? ci1[3] : ci0[3]) : T(NAN);
    if (sG) {
        if (bm) {
            mi1 = +oi1[0];
            Ri1 = +oi1[1];
            Pi1 = +oi1[2];
            Ti1 = +oi1[3];
        } else {
            mi1 = +mi0;
            Ri1 = +Ri0;
            Pi1 = +Pi0;
            Ti1 = +Ti0;
        }
    }
    const bool bxi = (sG && mi1.v < T(0.999) * Mfit.v && Pi1.v <= P0);
    if (sG) {
        if (bxi) {
            Mlast_i = +mi1;
            rlast_i = +Ri1;
            Ri2 = Ri1 * aad::cbrt(Mfit / Mlast_i);
            Pi2 = Pi1 - (Mfit - Mlast_i) * T(G) * Mlast_i / (T(4 * pi) * aad::pow(rlast_i, T(4)));
            Ti2 = (Tprev * (Mlast_i - Mfit) + Ti1 * (Mfit - Mprev)) / (Mlast_i - Mprev);
        } else {
            Ri2 = +Ri1;
            Pi2 = +Pi1;
            Ti2 = +Ti1;
        }
    }
    const int ph_s = sG ? magrathea_find_phase(1, P0, Tsurf) : -1;
    const bool sH = (sG && ph_s >= 0);
    const T rho_surf = sH ? eos_density(P0, Tsurf, T(-1), ph_s) : T(NAN);
    const bool sI = (sH && magrathea_finite(rho_surf));
    if (sI) {
        yo[0] = +Rp;
        yo[1] = P0;
        yo[2] = Tsurf;
        mo0 = Mtot - Mtot;
        ho0 = P0 * aad::pow(Rp, T(4)) / (T(1000 * G) * Mtot);
    }
    const int ph_o0 = sI ? magrathea_find_phase(1, P0, Tsurf) : -1;
    const bool sJ = (sI && ph_o0 >= 0);
    if (sJ) {
        rs_o0 = eos_density(P0, Tsurf, T(-1), ph_o0);
        eo0 = aad::min(Mtot - Mfit, Mm * T(ME));
        const T yo_v[3] = {yo[0].v, yo[1].v, yo[2].v};
        T oo0_v[4];
        integrate_layer(mo0.v, yo_v, ho0.v, rs_o0.v, eo0.v, Mtot.v, T(P_max), ode_tol, -1, 1, ph_o0, oo0_v, co0);
        for (int k = 0; k < 4; ++k) { oo0[k] = oo0_v[k]; }
        mo1 = +oo0[0];
        Ro1 = +oo0[1];
        Po1 = +oo0[2];
        To1 = +oo0[3];
    }
    const bool sK = (sJ && magrathea_finite(mo1.v));
    const bool bc = (sK && !(mo1.v > T(1 - 1E-15) * (Mtot.v - Mfit.v) || Po1.v >= T(P_max)));
    if (bc) {
        yc[0] = +Ro1;
        yc[1] = +Po1;
        yc[2] = +To1;
    }
    const int ph_o1 = bc ? magrathea_find_phase(0, Po1.v, To1.v) : -1;
    const bool sL = (bc && ph_o1 >= 0);
    if (sL) {
        go1 = T(-1);
        rs_o1 = eos_density(Po1.v, To1.v, go1.v, ph_o1);
        ho1 = aad::pow(Ro1, T(4)) * Po1 / (T(1000 * G) * (Mtot - mo1));
        eo1 = aad::min(Mtot - Mfit, Mtot);
        const T yc_v[3] = {yc[0].v, yc[1].v, yc[2].v};
        T oo1_v[4];
        integrate_layer(mo1.v, yc_v, ho1.v, rs_o1.v, eo1.v, Mtot.v, T(P_max), ode_tol, -1, 0, ph_o1, oo1_v, co1);
        for (int k = 0; k < 4; ++k) { oo1[k] = oo1_v[k]; }
    }
    const bool sM = (sK && (!bc || (sL && magrathea_finite(oo1[0].v))));
    const T Mnext = sM ? (bc ? co1[1] : co0[1]) : T(NAN);
    const T Pnext = sM ? (bc ? co1[2] : co0[2]) : T(NAN);
    const T Tnext = sM ? (bc ? co1[3] : co0[3]) : T(NAN);
    if (sM) {
        if (bc) {
            mo2 = +oo1[0];
            Ro2 = +oo1[1];
            Po2 = +oo1[2];
            To2 = +oo1[3];
        } else {
            mo2 = +mo1;
            Ro2 = +Ro1;
            Po2 = +Po1;
            To2 = +To1;
        }
    }
    const bool bxo = (sM && mo2.v < T(0.999) * (Mtot.v - Mfit.v) && Po2.v > T(9E14));
    if (sM) {
        if (bxo) {
            Mlast_o = Mtot - mo2;
            Ro3 = aad::cbrt(aad::pow(Ro2, T(3)) - T(3) * (Mtot - mo2 - Mfit) / T(4 * pi));
            Po3 = (Pnext * (Mlast_o - Mfit) + Po2 * (Mfit - Mnext)) / (Mlast_o - Mnext);
            To3 = (Tnext * (Mlast_o - Mfit) + To2 * (Mfit - Mnext)) / (Mlast_o - Mnext);
        } else {
            Ro3 = +Ro2;
            Po3 = +Po2;
            To3 = +To2;
        }
    }
    if (sM) {
        F[0] = (Ri2 - Ro3) / (Ri2 + Ro3);
        F[1] = (Pi2 - Po3) / (Pi2 + Po3);
        F[2] = (Ti2 - To3) / (Ti2 + To3);
    } else {
        for (int k = 0; k < 3; ++k) { F[k] = T(NAN); }
    }
    // ---- reverse sweep ----
    if (sM) {
        adj(F[2]) = (Ti2 - To3) / (Ti2 + To3);
        adj(F[1]) = (Pi2 - Po3) / (Pi2 + Po3);
        adj(F[0]) = (Ri2 - Ro3) / (Ri2 + Ro3);
    } else {
        for (int k = 2; k >= 0; --k) { adj(F[k]) = T(NAN); }
    }
    if (sM) {
        if (bxo) {
            adj(To3) = (Tnext * (Mlast_o - Mfit) + To2 * (Mfit - Mnext)) / (Mlast_o - Mnext);
            adj(Po3) = (Pnext * (Mlast_o - Mfit) + Po2 * (Mfit - Mnext)) / (Mlast_o - Mnext);
            adj(Ro3) = aad::cbrt(aad::pow(Ro2, T(3)) - T(3) * (Mtot - mo2 - Mfit) / T(4 * pi));
            adj(Mlast_o) = Mtot - mo2;
        } else {
            adj(To3) = +To2;
            adj(Po3) = +Po2;
            adj(Ro3) = +Ro2;
        }
    }
    if (sM) {
        if (bc) {
            adj(To2) = +oo1[3];
            adj(Po2) = +oo1[2];
            adj(Ro2) = +oo1[1];
            adj(mo2) = +oo1[0];
        } else {
            adj(To2) = +To1;
            adj(Po2) = +Po1;
            adj(Ro2) = +Ro1;
            adj(mo2) = +mo1;
        }
    }
    if (sL) {
        integrate_layer_adj(mo1, yc, ho1, rs_o1, eo1, Mtot, T(P_max), ode_tol, -1, 0, ph_o1, oo1, co1);
        adj(eo1) = aad::min(Mtot - Mfit, Mtot);
        adj(ho1) = aad::pow(Ro1, T(4)) * Po1 / (T(1000 * G) * (Mtot - mo1));
        eos_density_adj(Po1, To1, go1, ph_o1, rs_o1);
        adj(go1) = T(-1);
    }
    if (bc) {
        adj(yc[2]) = +To1;
        adj(yc[1]) = +Po1;
        adj(yc[0]) = +Ro1;
    }
    if (sJ) {
        adj(To1) = +oo0[3];
        adj(Po1) = +oo0[2];
        adj(Ro1) = +oo0[1];
        adj(mo1) = +oo0[0];
        integrate_layer_adj(mo0, yo, ho0, rs_o0, eo0, Mtot, T(P_max), ode_tol, -1, 1, ph_o0, oo0, co0);
        adj(eo0) = aad::min(Mtot - Mfit, Mm * T(ME));
        adj(rs_o0) = eos_density(P0, Tsurf, T(-1), ph_o0);
    }
    if (sI) {
        adj(ho0) = P0 * aad::pow(Rp, T(4)) / (T(1000 * G) * Mtot);
        adj(mo0) = Mtot - Mtot;
        adj(yo[2]) = Tsurf;
        adj(yo[1]) = P0;
        adj(yo[0]) = +Rp;
    }
    if (sG) {
        if (bxi) {
            adj(Ti2) = (Tprev * (Mlast_i - Mfit) + Ti1 * (Mfit - Mprev)) / (Mlast_i - Mprev);
            adj(Pi2) = Pi1 - (Mfit - Mlast_i) * T(G) * Mlast_i / (T(4 * pi) * aad::pow(rlast_i, T(4)));
            adj(Ri2) = Ri1 * aad::cbrt(Mfit / Mlast_i);
            adj(rlast_i) = +Ri1;
            adj(Mlast_i) = +mi1;
        } else {
            adj(Ti2) = +Ti1;
            adj(Pi2) = +Pi1;
            adj(Ri2) = +Ri1;
        }
    }
    if (sG) {
        if (bm) {
            adj(Ti1) = +oi1[3];
            adj(Pi1) = +oi1[2];
            adj(Ri1) = +oi1[1];
            adj(mi1) = +oi1[0];
        } else {
            adj(Ti1) = +Ti0;
            adj(Pi1) = +Pi0;
            adj(Ri1) = +Ri0;
            adj(mi1) = +mi0;
        }
    }
    if (sF) {
        integrate_layer_adj(mi0, ym, hi1, rs_i1, ei1, Mtot, P0, ode_tol, 1, 1, ph_i1, oi1, ci1);
        adj(ei1) = aad::min(Mfit, (Mc + Mm) * T(ME));
        adj(hi1) = aad::pow(Ri0, T(4)) * Pi0 / (T(1000 * G) * mi0);
        eos_density_adj(Pi0, T1, gi1, ph_i1, rs_i1);
        adj(gi1) = T(-1);
    }
    if (bm) {
        adj(ym[2]) = +Ti0;
        adj(ym[1]) = +Pi0;
        adj(ym[0]) = +Ri0;
    }
    if (sD) {
        adj(Ti0) = +oi0[3];
        adj(Pi0) = +oi0[2];
        adj(Ri0) = +oi0[1];
        adj(mi0) = +oi0[0];
        integrate_layer_adj(M1, yi, hi0, rs_i0, ei0, Mtot, P0, ode_tol, 1, 0, ph_i0, oi0, ci0);
        adj(ei0) = aad::min(Mfit, Mc * T(ME));
        adj(hi0) = T(0.25) * M1;
        eos_density_adj(P1, T1, gi0, ph_i0, rs_i0);
        adj(gi0) = T(-1);
    }
    if (sC) {
        adj(yi[2]) = +T1;
        adj(yi[1]) = +P1;
        adj(yi[0]) = +r1;
    }
    if (sB) {
        adj(T1) = Tc + dTdP * (P1 / T(1E10) - Pc / T(1E10));
        adj(dTdP) = -Vc * dTdV / (rho_s * dPs);
        eos_dP_adj(rho_s, Tc, ph_c, 0, dPs);
        adj(dTdV) = -gam * Tc / Vc;
        adj(gam) = T(gammainf) + T(gamma0 - gammainf) * aad::pow(Vc / T(V0), T(beta));
        adj(Vc) = T(mmol) / rho_s;
        eos_density_adj(Pcx, Tc, rho_g, ph_c, rho_s);
        adj(Pcx) = Pc_GPa * T(1E10);
        adj(Pc_GPa) = Pc / T(1E10);
        if (bg) { adj(rho_g) = T(mmol / V0) + P1 / T(1E13); } else { adj(rho_g) = +rho_c; }
        adj(P1) = Pc - T(2 * pi * G) * ((rho_c * r1) * (rho_c * r1)) / T(3.);
        adj(r1) = aad::cbrt(T(3) * M1 / (T(4 * pi) * rho_c));
        adj(M1) = aad::min(T(1E14), T(0.9) * Mc * T(ME));
    }
    if (sA) {
        eos_density_adj(Pc, Tc, gc, ph_c, rho_c);
        adj(gc) = T(-1);
    }
    if (bf) { adj(Mfit) = Mfit0 + T(2E-4) * Mtot; } else { adj(Mfit) = +Mfit0; }
    adj(Mfit0) = T(0.2) * Mtot;
    adj(Mtot) = (Mc + Mm) * T(ME);
    adj(Mm) = (T(1) - fc) * M;
    adj(Mc) = fc * M;
}
