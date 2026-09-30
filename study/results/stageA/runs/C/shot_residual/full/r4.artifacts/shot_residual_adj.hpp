// src/adjoint/shot_residual_adj.hpp — adjoint of src/forward/tierC/shot_residual.hpp::shot_residual (derived via
// derive-adjoint). Host only (AAD_HOST, registry profile = "host"): it calls integrate_layer_adj. Rp, Pc, Tc, M and fc are
// differentiated inputs; Tsurf, P0 and ode_tol keep their forward position as plain T (R7). F[0..2] are pure output slots
// (§4 array parameter): the forward's NaN initialisation and its final assignment are one assignment per path (R1), the
// formula if every stage passed, NaN otherwise.
// Early returns: the forward's 13 `return`s become the recorded stage flags ok1 .. ok13 (R4), each decided once from values
// with short-circuit on the previous flag; stage k (the statements between return k and return k + 1) runs under ok<k>
// as one flat block, and the reverse sweep mirrors the blocks in reverse order under the same flags.
// SSA key (statement numbers used on the TBR line): 1 Mc, 2 Mm, 3 Mtot, 4 Mfit0, 5 b_fit, 6 Mfit, 7 ph_c; 8 core phase
// table (mmol, V0, gamma0, beta, gammainf; every switch arm assigns each once), 9 gc, 10 rho_c; 11 M1, 12 r1, 13 P1,
// 14 b_rg, 15 rho_g, 16 Pc_GPa, 17 Pcr (the forward's inline argument Pc_GPa * 1e10), 18 rho_s, 19 Vc, 20 gam, 21 dTdV,
// 22 dPc (the forward's inline eos_dP call), 23 dTdP, 24 T1, 25 rho1; 26 yi, 27 ph_i0; 28 gi0, 29 rs_i0, 30 h_i0 and
// 31 me_i0 (integrate_layer's inline arguments), 32 Oi1/Ci1 = integrate_layer, 33 mi1, Ri1, Pi1, Ti1 (the forward's
// mi, Ri, Pi, Ti = out[k]) and Mprev1, Tprev1 (ctl); 34 bm, 35 ym, 36 ph_i1; 37 gi1, 38 rs_i1, 39 h_i1, 40 me_i1,
// 41 Oi2/Ci2 = integrate_layer, 42 mi2, Ri2, Pi2, Ti2, Mprev2, Tprev2 (the forward's reassignment in the mantle arm; value
// copies of stmt 33 in the other arm); 43 be_i, 44 Mlast_i, 45 rlast_i, 46 Ri3, 47 Pi3, 48 Ti3 (copies when be_i is false);
// 49 ph_s; 50 rho_surf; 51 yo, 52 mo0, 53 h_o0, 54 ph_o0; 55 rs_o0, 56 me_o0, 57 Oo1/Co1 = integrate_layer, 58 mo1, Ro1,
// Po1, To1, Mnext1, Pnext1, Tnext1; 59 bc, 60 yc, 61 ph_o1; 62 go1, 63 rs_o1, 64 h_o1, 65 me_o1, 66 Oo2/Co2 =
// integrate_layer, 67 mo2, Ro2, Po2, To2, Mnext2, Pnext2, Tnext2; 68 be_o, 69 Mlast_o, 70 Ro3, 71 Po3, 72 To3; 73 F.
// Constants (R7): the density guess S(-1) is a constant ad<T> (gc, gi0, gi1, go1 = T(-1)) and yo[1], yo[2] hold the
// constants P0, Tsurf, because the callees' adjoints take ad<T>& there (integrate_layer_adj precedent, DY[0][k] = T(0));
// rs_o0 = eos_density(P0, Tsurf, -1, ph_o0) has only R7 arguments, so it is a constant ad<T> with no eos_density_adj
// (its mirror consumes the seed and pushes nothing); rho_surf only feeds a finiteness test, so it is a plain T. The ctl
// values (Mprev, Tprev, Mnext, Pnext, Tnext) are integrate_layer's non-differentiated outputs, plain T (§4, R7).
// Composite calls (§4): eos_density, eos_dP and integrate_layer on values in the forward sweep (plain-T value views for
// integrate_layer's arrays, forward sweep only, rkf45_step_adj precedent), their _adj at the mirrored positions;
// magrathea_find_phase on values only (control integers).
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
    // TBR: pi R7 constant; G R7 constant; ME R7 constant; P_max R7 constant; mFe R7 constant; Mc (stmt 1) live; Mm (stmt 2) live; Mtot (stmt 3) live; Mfit0 (stmt 4) live; b_fit (stmt 5) recorded once (R4); Mfit (stmt 6) live; ph_c (stmt 7) control integer recorded once (R7); ok1 (return 1) recorded once (R4); mmol (stmt 8) R7 constant; V0 (stmt 8) R7 constant; gamma0 (stmt 8) R7 constant; beta (stmt 8) R7 constant; gammainf (stmt 8) R7 constant; gc (stmt 9) constant ad<T>, live; rho_c (stmt 10) live, value recomputed identically by eos_density_adj; ok2 (return 2) recorded once (R4); M1 (stmt 11) live; r1 (stmt 12) live; P1 (stmt 13) live; b_rg (stmt 14) recorded once (R4); rho_g (stmt 15) live; Pc_GPa (stmt 16) live; Pcr (stmt 17) live; rho_s (stmt 18) live; Vc (stmt 19) live; gam (stmt 20) live; dTdV (stmt 21) live; dPc (stmt 22) live; dTdP (stmt 23) live; T1 (stmt 24) live; rho1 (stmt 25) live; ok3 (return 3) recorded once (R4); yi[k] (stmt 26) live; ph_i0 (stmt 27) control integer recorded once (R7); ok4 (return 4) recorded once (R4); gi0 (stmt 28) constant ad<T>, live; rs_i0 (stmt 29) live; h_i0 (stmt 30) live; me_i0 (stmt 31) live; Oi1[k] (stmt 32) live, values recomputed identically by integrate_layer_adj; Ci1[k] (stmt 32) non-differentiated output, plain T (R7); mi1 (stmt 33) live; Ri1 (stmt 33) live; Pi1 (stmt 33) live; Ti1 (stmt 33) live; Mprev1 (stmt 33) plain T (R7); Tprev1 (stmt 33) plain T (R7); ok5 (return 5) recorded once (R4); bm (stmt 34) recorded once (R4); ym[k] (stmt 35) live; ph_i1 (stmt 36) control integer recorded once (R7); ok6 (return 6) recorded once (R4); gi1 (stmt 37) constant ad<T>, live; rs_i1 (stmt 38) live; h_i1 (stmt 39) live; me_i1 (stmt 40) live; Oi2[k] (stmt 41) live; Ci2[k] (stmt 41) non-differentiated output, plain T (R7); mi2 (stmt 42) live; Ri2 (stmt 42) live; Pi2 (stmt 42) live; Ti2 (stmt 42) live; Mprev2 (stmt 42) plain T (R7); Tprev2 (stmt 42) plain T (R7); ok7 (return 7) recorded once (R4); be_i (stmt 43) recorded once (R4); Mlast_i (stmt 44) live; rlast_i (stmt 45) live; Ri3 (stmt 46) live; Pi3 (stmt 47) live; Ti3 (stmt 48) live; ph_s (stmt 49) control integer recorded once (R7); ok8 (return 8) recorded once (R4); rho_surf (stmt 50) plain T (R7); ok9 (return 9) recorded once (R4); yo[k] (stmt 51) live; mo0 (stmt 52) live; h_o0 (stmt 53) live; ph_o0 (stmt 54) control integer recorded once (R7); ok10 (return 10) recorded once (R4); rs_o0 (stmt 55) constant ad<T>, live; me_o0 (stmt 56) live; Oo1[k] (stmt 57) live; Co1[k] (stmt 57) non-differentiated output, plain T (R7); mo1 (stmt 58) live; Ro1 (stmt 58) live; Po1 (stmt 58) live; To1 (stmt 58) live; Mnext1 (stmt 58) plain T (R7); Pnext1 (stmt 58) plain T (R7); Tnext1 (stmt 58) plain T (R7); ok11 (return 11) recorded once (R4); bc (stmt 59) recorded once (R4); yc[k] (stmt 60) live; ph_o1 (stmt 61) control integer recorded once (R7); ok12 (return 12) recorded once (R4); go1 (stmt 62) constant ad<T>, live; rs_o1 (stmt 63) live; h_o1 (stmt 64) live; me_o1 (stmt 65) live; Oo2[k] (stmt 66) live; Co2[k] (stmt 66) non-differentiated output, plain T (R7); mo2 (stmt 67) live; Ro2 (stmt 67) live; Po2 (stmt 67) live; To2 (stmt 67) live; Mnext2 (stmt 67) plain T (R7); Pnext2 (stmt 67) plain T (R7); Tnext2 (stmt 67) plain T (R7); ok13 (return 13) recorded once (R4); be_o (stmt 68) recorded once (R4); Mlast_o (stmt 69) live; Ro3 (stmt 70) live; Po3 (stmt 71) live; To3 (stmt 72) live
    // ARGS: Rp private; Pc private; Tc private; M private; fc private; F private
    // ---- forward sweep ----
    constexpr double pi = 3.14159265359;
    constexpr double G = 6.67384E-8;
    constexpr double ME = 5.9722E27;
    constexpr double P_max = 1E15;
    constexpr double mFe = 55.845;
    double mmol, V0, gamma0, beta, gammainf;
    aad::ad<T> gc, rho_c;
    aad::ad<T> M1, r1, P1, rho_g, Pc_GPa, Pcr, rho_s, Vc, gam, dTdV, dPc, dTdP, T1, rho1;
    aad::ad<T> yi[3];
    int ph_i0;
    aad::ad<T> gi0, rs_i0, h_i0, me_i0;
    aad::ad<T> Oi1[4];
    T Ci1[4];
    aad::ad<T> mi1, Ri1, Pi1, Ti1;
    T Mprev1, Tprev1;
    bool bm;
    aad::ad<T> ym[3];
    int ph_i1;
    aad::ad<T> gi1, rs_i1, h_i1, me_i1;
    aad::ad<T> Oi2[4];
    T Ci2[4];
    aad::ad<T> mi2, Ri2, Pi2, Ti2;
    T Mprev2, Tprev2;
    bool be_i;
    aad::ad<T> Mlast_i, rlast_i, Ri3, Pi3, Ti3;
    int ph_s;
    T rho_surf;
    aad::ad<T> yo[3];
    aad::ad<T> mo0, h_o0;
    int ph_o0;
    aad::ad<T> rs_o0, me_o0;
    aad::ad<T> Oo1[4];
    T Co1[4];
    aad::ad<T> mo1, Ro1, Po1, To1;
    T Mnext1, Pnext1, Tnext1;
    bool bc;
    aad::ad<T> yc[3];
    int ph_o1;
    aad::ad<T> go1, rs_o1, h_o1, me_o1;
    aad::ad<T> Oo2[4];
    T Co2[4];
    aad::ad<T> mo2, Ro2, Po2, To2;
    T Mnext2, Pnext2, Tnext2;
    bool be_o;
    aad::ad<T> Mlast_o, Ro3, Po3, To3;
    aad::ad<T> Mc = fc * M;
    aad::ad<T> Mm = (T(1) - fc) * M;
    aad::ad<T> Mtot = (Mc + Mm) * T(ME);
    aad::ad<T> Mfit0 = T(0.2) * Mtot;
    const bool b_fit = (aad::abs(Mc.v * T(ME) - Mfit0.v) / Mtot.v < T(1E-4) && Mm.v * T(ME) > T(5E-4) * Mtot.v);
    aad::ad<T> Mfit;
    if (b_fit) { Mfit = Mfit0 + T(2E-4) * Mtot; } else { Mfit = +Mfit0; }
    const int ph_c = magrathea_find_phase(0, Pc.v, Tc.v);
    const bool ok1 = (ph_c >= 0);
    if (ok1) {
        switch (ph_c) {
        case 0: mmol = mFe; V0 = mFe / 8.43; gamma0 = 2.09; beta = 1.01; gammainf = 0.0500; break;
        case 1: mmol = mFe; V0 = 7.957; gamma0 = 2.033; beta = 1.168; gammainf = 0; break;
        default: mmol = NAN; V0 = NAN; gamma0 = NAN; beta = NAN; gammainf = NAN; break;
        }
        gc = T(-1);
        rho_c = eos_density(Pc.v, Tc.v, gc.v, ph_c);
    }
    const bool ok2 = ok1 && magrathea_finite(rho_c.v);
    bool b_rg;
    if (ok2) {
        M1 = aad::min(T(1E14), T(0.9) * Mc * T(ME));
        r1 = aad::cbrt(T(3) * M1 / (T(4 * pi) * rho_c));
        P1 = Pc - T(2 * pi * G) * ((rho_c * r1) * (rho_c * r1)) / T(3.);
        b_rg = (rho_c.v < T(0.01) || !magrathea_finite(rho_c.v));
        if (b_rg) { rho_g = T(mmol / V0) + P1 / T(1E13); } else { rho_g = +rho_c; }
        Pc_GPa = Pc / T(1E10);
        Pcr = Pc_GPa * T(1E10);
        rho_s = eos_density(Pcr.v, Tc.v, rho_g.v, ph_c);
        Vc = T(mmol) / rho_s;
        gam = T(gammainf) + T(gamma0 - gammainf) * aad::pow(Vc / T(V0), T(beta));
        dTdV = -gam * Tc / Vc;
        dPc = eos_dP(rho_s.v, Tc.v, ph_c, 0);
        dTdP = -Vc * dTdV / (rho_s * dPc);
        T1 = Tc + dTdP * (P1 / T(1E10) - Pc / T(1E10));
        rho1 = eos_density(P1.v, T1.v, rho_s.v, ph_c);
    }
    const bool ok3 = ok2 && magrathea_finite(rho1.v) && magrathea_finite(T1.v);
    if (ok3) {
        yi[0] = +r1;
        yi[1] = +P1;
        yi[2] = +T1;
        ph_i0 = magrathea_find_phase(0, P1.v, T1.v);
    }
    const bool ok4 = ok3 && ph_i0 >= 0;
    if (ok4) {
        gi0 = T(-1);
        rs_i0 = eos_density(P1.v, T1.v, gi0.v, ph_i0);
        h_i0 = T(0.25) * M1;
        me_i0 = aad::min(Mfit, Mc * T(ME));
        T y_v[3];
        T o_v[4];
        for (int k = 0; k < 3; ++k) { y_v[k] = yi[k].v; }
        integrate_layer(M1.v, y_v, h_i0.v, rs_i0.v, me_i0.v, Mtot.v, P0, ode_tol, 1, 0, ph_i0, o_v, Ci1);
        for (int k = 0; k < 4; ++k) { Oi1[k] = o_v[k]; }
        mi1 = +Oi1[0];
        Ri1 = +Oi1[1];
        Pi1 = +Oi1[2];
        Ti1 = +Oi1[3];
        Mprev1 = Ci1[1];
        Tprev1 = Ci1[3];
    }
    const bool ok5 = ok4 && magrathea_finite(mi1.v);
    if (ok5) {
        bm = !(mi1.v > T(1 - 1E-15) * Mfit.v || Pi1.v <= P0);
        if (bm) {
            ym[0] = +Ri1;
            ym[1] = +Pi1;
            ym[2] = +Ti1;
            ph_i1 = magrathea_find_phase(1, Pi1.v, Ti1.v);
        }
    }
    const bool ok6 = ok5 && (!bm || ph_i1 >= 0);
    if (ok6) {
        if (bm) {
            gi1 = T(-1);
            rs_i1 = eos_density(Pi1.v, T1.v, gi1.v, ph_i1);
            h_i1 = aad::pow(Ri1, T(4)) * Pi1 / (T(1000 * G) * mi1);
            me_i1 = aad::min(Mfit, (Mc + Mm) * T(ME));
            T y_v[3];
            T o_v[4];
            for (int k = 0; k < 3; ++k) { y_v[k] = ym[k].v; }
            integrate_layer(mi1.v, y_v, h_i1.v, rs_i1.v, me_i1.v, Mtot.v, P0, ode_tol, 1, 1, ph_i1, o_v, Ci2);
            for (int k = 0; k < 4; ++k) { Oi2[k] = o_v[k]; }
            mi2 = +Oi2[0];
            Ri2 = +Oi2[1];
            Pi2 = +Oi2[2];
            Ti2 = +Oi2[3];
            Mprev2 = Ci2[1];
            Tprev2 = Ci2[3];
        } else {
            mi2 = +mi1;
            Ri2 = +Ri1;
            Pi2 = +Pi1;
            Ti2 = +Ti1;
            Mprev2 = Mprev1;
            Tprev2 = Tprev1;
        }
    }
    const bool ok7 = ok6 && magrathea_finite(mi2.v);
    if (ok7) {
        be_i = (mi2.v < T(0.999) * Mfit.v && Pi2.v <= P0);
        if (be_i) {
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
        ph_s = magrathea_find_phase(1, P0, Tsurf);
    }
    const bool ok8 = ok7 && ph_s >= 0;
    if (ok8) {
        rho_surf = eos_density(P0, Tsurf, T(-1), ph_s);
    }
    const bool ok9 = ok8 && magrathea_finite(rho_surf);
    if (ok9) {
        yo[0] = +Rp;
        yo[1] = P0;
        yo[2] = Tsurf;
        mo0 = Mtot - Mtot;
        h_o0 = P0 * aad::pow(Rp, T(4)) / (T(1000 * G) * Mtot);
        ph_o0 = magrathea_find_phase(1, P0, Tsurf);
    }
    const bool ok10 = ok9 && ph_o0 >= 0;
    if (ok10) {
        rs_o0 = eos_density(P0, Tsurf, T(-1), ph_o0);
        me_o0 = aad::min(Mtot - Mfit, Mm * T(ME));
        T y_v[3];
        T o_v[4];
        for (int k = 0; k < 3; ++k) { y_v[k] = yo[k].v; }
        integrate_layer(mo0.v, y_v, h_o0.v, rs_o0.v, me_o0.v, Mtot.v, T(P_max), ode_tol, -1, 1, ph_o0, o_v, Co1);
        for (int k = 0; k < 4; ++k) { Oo1[k] = o_v[k]; }
        mo1 = +Oo1[0];
        Ro1 = +Oo1[1];
        Po1 = +Oo1[2];
        To1 = +Oo1[3];
        Mnext1 = Co1[1];
        Pnext1 = Co1[2];
        Tnext1 = Co1[3];
    }
    const bool ok11 = ok10 && magrathea_finite(mo1.v);
    if (ok11) {
        bc = !(mo1.v > T(1 - 1E-15) * (Mtot.v - Mfit.v) || Po1.v >= T(P_max));
        if (bc) {
            yc[0] = +Ro1;
            yc[1] = +Po1;
            yc[2] = +To1;
            ph_o1 = magrathea_find_phase(0, Po1.v, To1.v);
        }
    }
    const bool ok12 = ok11 && (!bc || ph_o1 >= 0);
    if (ok12) {
        if (bc) {
            go1 = T(-1);
            rs_o1 = eos_density(Po1.v, To1.v, go1.v, ph_o1);
            h_o1 = aad::pow(Ro1, T(4)) * Po1 / (T(1000 * G) * (Mtot - mo1));
            me_o1 = aad::min(Mtot - Mfit, Mtot);
            T y_v[3];
            T o_v[4];
            for (int k = 0; k < 3; ++k) { y_v[k] = yc[k].v; }
            integrate_layer(mo1.v, y_v, h_o1.v, rs_o1.v, me_o1.v, Mtot.v, T(P_max), ode_tol, -1, 0, ph_o1, o_v, Co2);
            for (int k = 0; k < 4; ++k) { Oo2[k] = o_v[k]; }
            mo2 = +Oo2[0];
            Ro2 = +Oo2[1];
            Po2 = +Oo2[2];
            To2 = +Oo2[3];
            Mnext2 = Co2[1];
            Pnext2 = Co2[2];
            Tnext2 = Co2[3];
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
    const bool ok13 = ok12 && magrathea_finite(mo2.v);
    if (ok13) {
        be_o = (mo2.v < T(0.999) * (Mtot.v - Mfit.v) && Po2.v > T(9E14));
        if (be_o) {
            Mlast_o = Mtot - mo2;
            Ro3 = aad::cbrt(aad::pow(Ro2, T(3)) - T(3) * (Mtot - mo2 - Mfit) / T(4 * pi));
            Po3 = (Pnext2 * (Mlast_o - Mfit) + Po2 * (Mfit - Mnext2)) / (Mlast_o - Mnext2);
            To3 = (Tnext2 * (Mlast_o - Mfit) + To2 * (Mfit - Mnext2)) / (Mlast_o - Mnext2);
        } else {
            Ro3 = +Ro2;
            Po3 = +Po2;
            To3 = +To2;
        }
    }
    if (ok13) {
        F[0] = (Ri3 - Ro3) / (Ri3 + Ro3);
        F[1] = (Pi3 - Po3) / (Pi3 + Po3);
        F[2] = (Ti3 - To3) / (Ti3 + To3);
    } else {
        for (int k = 0; k < 3; ++k) { F[k] = T(NAN); }
    }
    // ---- reverse sweep ----
    if (ok13) {
        adj(F[2]) = (Ti3 - To3) / (Ti3 + To3);
        adj(F[1]) = (Pi3 - Po3) / (Pi3 + Po3);
        adj(F[0]) = (Ri3 - Ro3) / (Ri3 + Ro3);
    } else {
        for (int k = 2; k >= 0; --k) { adj(F[k]) = T(NAN); }
    }
    if (ok13) {
        if (be_o) {
            adj(To3) = (Tnext2 * (Mlast_o - Mfit) + To2 * (Mfit - Mnext2)) / (Mlast_o - Mnext2);
            adj(Po3) = (Pnext2 * (Mlast_o - Mfit) + Po2 * (Mfit - Mnext2)) / (Mlast_o - Mnext2);
            adj(Ro3) = aad::cbrt(aad::pow(Ro2, T(3)) - T(3) * (Mtot - mo2 - Mfit) / T(4 * pi));
            adj(Mlast_o) = Mtot - mo2;
        } else {
            adj(To3) = +To2;
            adj(Po3) = +Po2;
            adj(Ro3) = +Ro2;
        }
    }
    if (ok12) {
        if (bc) {
            adj(To2) = +Oo2[3];
            adj(Po2) = +Oo2[2];
            adj(Ro2) = +Oo2[1];
            adj(mo2) = +Oo2[0];
            integrate_layer_adj(mo1, yc, h_o1, rs_o1, me_o1, Mtot, T(P_max), ode_tol, -1, 0, ph_o1, Oo2, Co2);
            adj(me_o1) = aad::min(Mtot - Mfit, Mtot);
            adj(h_o1) = aad::pow(Ro1, T(4)) * Po1 / (T(1000 * G) * (Mtot - mo1));
            eos_density_adj(Po1, To1, go1, ph_o1, rs_o1);
            adj(go1) = T(-1);
        } else {
            adj(To2) = +To1;
            adj(Po2) = +Po1;
            adj(Ro2) = +Ro1;
            adj(mo2) = +mo1;
        }
    }
    if (ok11) {
        if (bc) {
            adj(yc[2]) = +To1;
            adj(yc[1]) = +Po1;
            adj(yc[0]) = +Ro1;
        }
    }
    if (ok10) {
        adj(To1) = +Oo1[3];
        adj(Po1) = +Oo1[2];
        adj(Ro1) = +Oo1[1];
        adj(mo1) = +Oo1[0];
        integrate_layer_adj(mo0, yo, h_o0, rs_o0, me_o0, Mtot, T(P_max), ode_tol, -1, 1, ph_o0, Oo1, Co1);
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
        if (be_i) {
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
        if (bm) {
            adj(Ti2) = +Oi2[3];
            adj(Pi2) = +Oi2[2];
            adj(Ri2) = +Oi2[1];
            adj(mi2) = +Oi2[0];
            integrate_layer_adj(mi1, ym, h_i1, rs_i1, me_i1, Mtot, P0, ode_tol, 1, 1, ph_i1, Oi2, Ci2);
            adj(me_i1) = aad::min(Mfit, (Mc + Mm) * T(ME));
            adj(h_i1) = aad::pow(Ri1, T(4)) * Pi1 / (T(1000 * G) * mi1);
            eos_density_adj(Pi1, T1, gi1, ph_i1, rs_i1);
            adj(gi1) = T(-1);
        } else {
            adj(Ti2) = +Ti1;
            adj(Pi2) = +Pi1;
            adj(Ri2) = +Ri1;
            adj(mi2) = +mi1;
        }
    }
    if (ok5) {
        if (bm) {
            adj(ym[2]) = +Ti1;
            adj(ym[1]) = +Pi1;
            adj(ym[0]) = +Ri1;
        }
    }
    if (ok4) {
        adj(Ti1) = +Oi1[3];
        adj(Pi1) = +Oi1[2];
        adj(Ri1) = +Oi1[1];
        adj(mi1) = +Oi1[0];
        integrate_layer_adj(M1, yi, h_i0, rs_i0, me_i0, Mtot, P0, ode_tol, 1, 0, ph_i0, Oi1, Ci1);
        adj(me_i0) = aad::min(Mfit, Mc * T(ME));
        adj(h_i0) = T(0.25) * M1;
        eos_density_adj(P1, T1, gi0, ph_i0, rs_i0);
        adj(gi0) = T(-1);
    }
    if (ok3) {
        adj(yi[2]) = +T1;
        adj(yi[1]) = +P1;
        adj(yi[0]) = +r1;
    }
    if (ok2) {
        eos_density_adj(P1, T1, rho_s, ph_c, rho1);
        adj(T1) = Tc + dTdP * (P1 / T(1E10) - Pc / T(1E10));
        adj(dTdP) = -Vc * dTdV / (rho_s * dPc);
        eos_dP_adj(rho_s, Tc, ph_c, 0, dPc);
        adj(dTdV) = -gam * Tc / Vc;
        adj(gam) = T(gammainf) + T(gamma0 - gammainf) * aad::pow(Vc / T(V0), T(beta));
        adj(Vc) = T(mmol) / rho_s;
        eos_density_adj(Pcr, Tc, rho_g, ph_c, rho_s);
        adj(Pcr) = Pc_GPa * T(1E10);
        adj(Pc_GPa) = Pc / T(1E10);
        if (b_rg) { adj(rho_g) = T(mmol / V0) + P1 / T(1E13); } else { adj(rho_g) = +rho_c; }
        adj(P1) = Pc - T(2 * pi * G) * ((rho_c * r1) * (rho_c * r1)) / T(3.);
        adj(r1) = aad::cbrt(T(3) * M1 / (T(4 * pi) * rho_c));
        adj(M1) = aad::min(T(1E14), T(0.9) * Mc * T(ME));
    }
    if (ok1) {
        eos_density_adj(Pc, Tc, gc, ph_c, rho_c);
        adj(gc) = T(-1);
    }
    if (b_fit) { adj(Mfit) = Mfit0 + T(2E-4) * Mtot; } else { adj(Mfit) = +Mfit0; }
    adj(Mfit0) = T(0.2) * Mtot;
    adj(Mtot) = (Mc + Mm) * T(ME);
    adj(Mm) = (T(1) - fc) * M;
    adj(Mc) = fc * M;
}
