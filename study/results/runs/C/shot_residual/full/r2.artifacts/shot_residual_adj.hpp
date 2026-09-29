// src/adjoint/shot_residual_adj.hpp — adjoint of src/forward/tierC/shot_residual.hpp::shot_residual (derived via
// derive-adjoint). Host only (AAD_HOST, registry profile = "host"): it calls integrate_layer, whose adjoint is host-only.
// Rp, Pc, Tc, M, fc are differentiated inputs; Tsurf, P0, ode_tol keep their position as plain T (R7); F[0..2] are pure
// output slots (§4), each written once on every path. The forward's thirteen early returns (F left NaN) are the recorded
// chain ok1 .. ok13 (R4): ok{k+1} = ok{k} && !(exit test k), each stage of the forward runs under its ok, the exit tests
// inside the b_m / b_c blocks read `b_m && ...` / `b_c && ...`, and the final stage assigns F (else F = NaN). Stage-local
// values are declared ahead of the chain and assigned once in their stage. The phase table (mmol, V0, gamma0, beta,
// gammainf) is R7 in SSA form (every switch arm, default included, assigns each local once with the forward's value).
// SSA renames: the outputs of the four integrate_layer calls are the SSA arrays oi0 (core, inside-out), oi1 (mantle,
// inside-out), oo0 (mantle, outside-in), oo1 (core, outside-in), with plain-T non-differentiated outputs ci0, ci1, co0, co1
// (R7); the forward's mi, Ri, Pi, Ti (mo, Ro, Po, To) after the optional second layer are phi copies of oi1 or oi0 (oo1 or
// oo0), read from oi0 (oo0) directly before it; the extrapolated Ri, Pi, Ti (Ro, Po, To) are Ri2, Pi2, Ti2 (Ro2, Po2, To2),
// with copies in the other arm; the two Mlast / rlast are Mlast_i, rlast_i and Mlast_o; the forward's Mfit update is
// Mfit0 -> Mfit. Argument expressions of composite calls are SSA locals: Pcb (= Pc_GPa * 1e10), dPr (eos_dP), hi0, me_i0,
// h_i1, me_i1, h_o0, me_o0, h_o1, me_o1 (first steps and end masses); the constant density guesses S(-1) are ad<T> locals
// g_c, g_i0, g_i1, g_o1 = T(-1) (eos_density_adj takes rho_guess as ad<T>&), the surface state's constants yo[1] = P0,
// yo[2] = Tsurf and the outside-in start density rs_o0 = T(rs_o0v) are constant-valued ad<T> slots of integrate_layer_adj's
// ad<T>& parameters (precedent: integrate_layer_adj's DY[0][k] = T(0)). rho1 and rho_surf only decide exits and rs_o0v
// depends on R7 constants only, so they are plain T computed on values with no mirror (R7; precedent eos_density_adj's
// d_guess). Composite calls (§4): eos_density, eos_dP, integrate_layer on values in the forward sweep (plain-T value views
// for the array arguments, precedent integrate_layer_adj), their _adj on the ad<T> objects at the mirrored positions;
// magrathea_find_phase and magrathea_finite on values only.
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
    // TBR: Mc (stmt 1) live; Mm (stmt 2) live; Mtot (stmt 3) live; Mfit0 (stmt 4) live; b_fit (stmt 5) recorded once (R4); Mfit (stmt 5) live; ph_c (stmt 6) control integer recorded once (R7); ok1 (stmt 6) recorded once (R4); mmol, V0, gamma0, beta, gammainf (stmt 6) R7 constants; g_c (stmt 7) live; rho_c (stmt 8) live; ok2 (stmt 8) recorded once (R4); M1 (stmt 9) live; r1 (stmt 10) live; P1 (stmt 11) live; b_g (stmt 12) recorded once (R4); rho_g (stmt 12) live; Pc_GPa (stmt 13) live; Pcb (stmt 14) live; rho_s (stmt 15) live; Vc (stmt 16) live; gam (stmt 17) live; dTdV (stmt 18) live; dPr (stmt 19) live; dTdP (stmt 20) live; T1 (stmt 21) live; rho1 (stmt 22) plain T, forward sweep only (R7); ok3 (stmt 22) recorded once (R4); yi[k] (stmt 23) live; ph_i0 (stmt 23) control integer recorded once (R7); ok4 (stmt 23) recorded once (R4); g_i0 (stmt 24) live; rs_i0 (stmt 25) live; hi0 (stmt 26) live; me_i0 (stmt 27) live; oi0[k] (stmt 28) live; ci0[k] (stmt 28) plain-T non-differentiated output (R7); ok5 (stmt 28) recorded once (R4); b_m (stmt 29) recorded once (R4); ym[k] (stmt 29) live; ph_i1 (stmt 29) control integer recorded once (R7); ok6 (stmt 29) recorded once (R4); g_i1 (stmt 30) live; rs_i1 (stmt 31) live; h_i1 (stmt 32) live; me_i1 (stmt 33) live; oi1[k] (stmt 34) live; ci1[k] (stmt 34) plain-T non-differentiated output (R7); ok7 (stmt 34) recorded once (R4); mi, Ri, Pi, Ti (stmt 35) live; Mprev, Tprev (stmt 35) plain T (R7) live; b_x (stmt 36) recorded once (R4); Mlast_i (stmt 36) live; rlast_i (stmt 37) live; Ri2 (stmt 38) live; Pi2 (stmt 39) live; Ti2 (stmt 40) live; ph_s (stmt 41) control integer recorded once (R7); ok8 (stmt 41) recorded once (R4); rho_surf (stmt 41) plain T, forward sweep only (R7); ok9 (stmt 41) recorded once (R4); yo[k] (stmt 42) live; mo0 (stmt 43) live; h_o0 (stmt 44) live; ph_o0 (stmt 44) control integer recorded once (R7); ok10 (stmt 44) recorded once (R4); rs_o0v (stmt 45) plain T (R7) live; rs_o0 (stmt 45) live; me_o0 (stmt 46) live; oo0[k] (stmt 47) live; co0[k] (stmt 47) plain-T non-differentiated output (R7); ok11 (stmt 47) recorded once (R4); b_c (stmt 48) recorded once (R4); yc[k] (stmt 48) live; ph_o1 (stmt 48) control integer recorded once (R7); ok12 (stmt 48) recorded once (R4); g_o1 (stmt 49) live; rs_o1 (stmt 50) live; h_o1 (stmt 51) live; me_o1 (stmt 52) live; oo1[k] (stmt 53) live; co1[k] (stmt 53) plain-T non-differentiated output (R7); ok13 (stmt 53) recorded once (R4); mo, Ro, Po, To (stmt 54) live; Mnext, Pnext, Tnext (stmt 54) plain T (R7) live; b_y (stmt 55) recorded once (R4); Mlast_o (stmt 55) live; Ro2 (stmt 56) live; Po2 (stmt 57) live; To2 (stmt 58) live
    // ARGS: Rp private; Pc private; Tc private; M private; fc private; F private
    // ---- forward sweep ----
    constexpr double pi = 3.14159265359;
    constexpr double G = 6.67384E-8;
    constexpr double ME = 5.9722E27;
    constexpr double P_max = 1E15;
    constexpr double mFe = 55.845;
    aad::ad<T> Mc, Mm, Mtot, Mfit0, Mfit;
    aad::ad<T> g_c, rho_c;
    aad::ad<T> M1, r1, P1, rho_g, Pc_GPa, Pcb, rho_s, Vc, gam, dTdV, dPr, dTdP, T1;
    aad::ad<T> yi[3];
    aad::ad<T> g_i0, rs_i0, hi0, me_i0;
    aad::ad<T> oi0[4];
    aad::ad<T> ym[3];
    aad::ad<T> g_i1, rs_i1, h_i1, me_i1;
    aad::ad<T> oi1[4];
    aad::ad<T> mi, Ri, Pi, Ti, Mlast_i, rlast_i, Ri2, Pi2, Ti2;
    aad::ad<T> yo[3];
    aad::ad<T> mo0, h_o0, rs_o0, me_o0;
    aad::ad<T> oo0[4];
    aad::ad<T> yc[3];
    aad::ad<T> g_o1, rs_o1, h_o1, me_o1;
    aad::ad<T> oo1[4];
    aad::ad<T> mo, Ro, Po, To, Mlast_o, Ro2, Po2, To2;
    T rho1, rho_surf, rs_o0v, Mprev, Tprev, Mnext, Pnext, Tnext;
    T ci0[4], ci1[4], co0[4], co1[4];
    int ph_i0, ph_i1, ph_s, ph_o0, ph_o1;
    bool b_g, b_m, b_x, b_c, b_y;
    // stage 0: layer masses and fitting mass
    Mc = fc * M;
    Mm = (T(1) - fc) * M;
    Mtot = (Mc + Mm) * T(ME);
    Mfit0 = T(0.2) * Mtot;
    const bool b_fit = (aad::abs(Mc.v * T(ME) - Mfit0.v) / Mtot.v < T(1E-4) && Mm.v * T(ME) > T(5E-4) * Mtot.v);
    if (b_fit) { Mfit = Mfit0 + T(2E-4) * Mtot; } else { Mfit = +Mfit0; }
    const int ph_c = magrathea_find_phase(0, Pc.v, Tc.v);
    const bool ok1 = !(ph_c < 0);
    double mmol, V0, gamma0, beta, gammainf;
    switch (ph_c) {
    case 0: mmol = mFe; V0 = mFe / 8.43; gamma0 = 2.09; beta = 1.01; gammainf = 0.0500; break;
    case 1: mmol = mFe; V0 = 7.957; gamma0 = 2.033; beta = 1.168; gammainf = 0; break;
    default: mmol = NAN; V0 = NAN; gamma0 = NAN; beta = NAN; gammainf = NAN; break;
    }
    // stage 1: central density
    if (ok1) {
        g_c = T(-1);
        rho_c = eos_density(Pc.v, Tc.v, g_c.v, ph_c);
    }
    const bool ok2 = ok1 && !(!magrathea_finite(rho_c.v));
    // stage 2: central ball, one adiabatic step
    if (ok2) {
        M1 = aad::min(T(1E14), T(0.9) * Mc * T(ME));
        r1 = aad::cbrt(T(3) * M1 / (T(4 * pi) * rho_c));
        P1 = Pc - T(2 * pi * G) * ((rho_c * r1) * (rho_c * r1)) / T(3.);
        b_g = (rho_c.v < T(0.01) || !magrathea_finite(rho_c.v));
        if (b_g) { rho_g = T(mmol / V0) + P1 / T(1E13); } else { rho_g = +rho_c; }
        Pc_GPa = Pc / T(1E10);
        Pcb = Pc_GPa * T(1E10);
        rho_s = eos_density(Pcb.v, Tc.v, rho_g.v, ph_c);
        Vc = T(mmol) / rho_s;
        gam = T(gammainf) + T(gamma0 - gammainf) * aad::pow(Vc / T(V0), T(beta));
        dTdV = -gam * Tc / Vc;
        dPr = eos_dP(rho_s.v, Tc.v, ph_c, 0);
        dTdP = -Vc * dTdV / (rho_s * dPr);
        T1 = Tc + dTdP * (P1 / T(1E10) - Pc / T(1E10));
        rho1 = eos_density(P1.v, T1.v, rho_s.v, ph_c);
    }
    const bool ok3 = ok2 && !(!magrathea_finite(rho1) || !magrathea_finite(T1.v));
    // stage 3: inside-out start state
    if (ok3) {
        yi[0] = +r1;
        yi[1] = +P1;
        yi[2] = +T1;
        ph_i0 = magrathea_find_phase(0, P1.v, T1.v);
    }
    const bool ok4 = ok3 && !(ph_i0 < 0);
    // stage 4: inside-out through the core
    if (ok4) {
        g_i0 = T(-1);
        rs_i0 = eos_density(P1.v, T1.v, g_i0.v, ph_i0);
        hi0 = T(0.25) * M1;
        me_i0 = aad::min(Mfit, Mc * T(ME));
        T y_v[3];
        T o_v[4];
        for (int k = 0; k < 3; ++k) { y_v[k] = yi[k].v; }
        integrate_layer(M1.v, y_v, hi0.v, rs_i0.v, me_i0.v, Mtot.v, P0, ode_tol, 1, 0, ph_i0, o_v, ci0);
        for (int k = 0; k < 4; ++k) { oi0[k] = o_v[k]; }
    }
    const bool ok5 = ok4 && !(!magrathea_finite(oi0[0].v));
    // stage 5: does the fitting mass lie in the mantle
    if (ok5) {
        b_m = !(oi0[0].v > T(1 - 1E-15) * Mfit.v || oi0[2].v <= P0);
        if (b_m) {
            for (int k = 0; k < 3; ++k) { ym[k] = +oi0[k + 1]; }
            ph_i1 = magrathea_find_phase(1, oi0[2].v, oi0[3].v);
        }
    }
    const bool ok6 = ok5 && !(b_m && ph_i1 < 0);
    // stage 6: inside-out through the mantle
    if (ok6) {
        if (b_m) {
            g_i1 = T(-1);
            rs_i1 = eos_density(oi0[2].v, T1.v, g_i1.v, ph_i1);
            h_i1 = aad::pow(oi0[1], T(4)) * oi0[2] / (T(1000 * G) * oi0[0]);
            me_i1 = aad::min(Mfit, (Mc + Mm) * T(ME));
            T y_v[3];
            T o_v[4];
            for (int k = 0; k < 3; ++k) { y_v[k] = ym[k].v; }
            integrate_layer(oi0[0].v, y_v, h_i1.v, rs_i1.v, me_i1.v, Mtot.v, P0, ode_tol, 1, 1, ph_i1, o_v, ci1);
            for (int k = 0; k < 4; ++k) { oi1[k] = o_v[k]; }
        }
    }
    const bool ok7 = ok6 && !(b_m && !magrathea_finite(oi1[0].v));
    // stage 7: inside-out end state, extrapolation to the fitting mass, surface phase
    if (ok7) {
        if (b_m) {
            mi = +oi1[0];
            Ri = +oi1[1];
            Pi = +oi1[2];
            Ti = +oi1[3];
            Mprev = ci1[1];
            Tprev = ci1[3];
        } else {
            mi = +oi0[0];
            Ri = +oi0[1];
            Pi = +oi0[2];
            Ti = +oi0[3];
            Mprev = ci0[1];
            Tprev = ci0[3];
        }
        b_x = (mi.v < T(0.999) * Mfit.v && Pi.v <= P0);
        if (b_x) {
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
        ph_s = magrathea_find_phase(1, P0, Tsurf);
    }
    const bool ok8 = ok7 && !(ph_s < 0);
    // stage 8: surface density
    if (ok8) {
        rho_surf = eos_density(P0, Tsurf, T(-1), ph_s);
    }
    const bool ok9 = ok8 && !(!magrathea_finite(rho_surf));
    // stage 9: outside-in start state
    if (ok9) {
        yo[0] = +Rp;
        yo[1] = T(P0);
        yo[2] = T(Tsurf);
        mo0 = Mtot - Mtot;
        h_o0 = P0 * aad::pow(Rp, T(4)) / (T(1000 * G) * Mtot);
        ph_o0 = magrathea_find_phase(1, P0, Tsurf);
    }
    const bool ok10 = ok9 && !(ph_o0 < 0);
    // stage 10: outside-in through the mantle
    if (ok10) {
        rs_o0v = eos_density(P0, Tsurf, T(-1), ph_o0);
        rs_o0 = T(rs_o0v);
        me_o0 = aad::min(Mtot - Mfit, Mm * T(ME));
        T y_v[3];
        T o_v[4];
        for (int k = 0; k < 3; ++k) { y_v[k] = yo[k].v; }
        integrate_layer(mo0.v, y_v, h_o0.v, rs_o0.v, me_o0.v, Mtot.v, T(P_max), ode_tol, -1, 1, ph_o0, o_v, co0);
        for (int k = 0; k < 4; ++k) { oo0[k] = o_v[k]; }
    }
    const bool ok11 = ok10 && !(!magrathea_finite(oo0[0].v));
    // stage 11: does the fitting mass lie in the core
    if (ok11) {
        b_c = !(oo0[0].v > T(1 - 1E-15) * (Mtot.v - Mfit.v) || oo0[2].v >= T(P_max));
        if (b_c) {
            for (int k = 0; k < 3; ++k) { yc[k] = +oo0[k + 1]; }
            ph_o1 = magrathea_find_phase(0, oo0[2].v, oo0[3].v);
        }
    }
    const bool ok12 = ok11 && !(b_c && ph_o1 < 0);
    // stage 12: outside-in through the core
    if (ok12) {
        if (b_c) {
            g_o1 = T(-1);
            rs_o1 = eos_density(oo0[2].v, oo0[3].v, g_o1.v, ph_o1);
            h_o1 = aad::pow(oo0[1], T(4)) * oo0[2] / (T(1000 * G) * (Mtot - oo0[0]));
            me_o1 = aad::min(Mtot - Mfit, Mtot);
            T y_v[3];
            T o_v[4];
            for (int k = 0; k < 3; ++k) { y_v[k] = yc[k].v; }
            integrate_layer(oo0[0].v, y_v, h_o1.v, rs_o1.v, me_o1.v, Mtot.v, T(P_max), ode_tol, -1, 0, ph_o1, o_v, co1);
            for (int k = 0; k < 4; ++k) { oo1[k] = o_v[k]; }
        }
    }
    const bool ok13 = ok12 && !(b_c && !magrathea_finite(oo1[0].v));
    // stage 13: outside-in end state, extrapolation to the fitting mass, residual
    if (ok13) {
        if (b_c) {
            mo = +oo1[0];
            Ro = +oo1[1];
            Po = +oo1[2];
            To = +oo1[3];
            Mnext = co1[1];
            Pnext = co1[2];
            Tnext = co1[3];
        } else {
            mo = +oo0[0];
            Ro = +oo0[1];
            Po = +oo0[2];
            To = +oo0[3];
            Mnext = co0[1];
            Pnext = co0[2];
            Tnext = co0[3];
        }
        b_y = (mo.v < T(0.999) * (Mtot.v - Mfit.v) && Po.v > T(9E14));
        if (b_y) {
            Mlast_o = Mtot - mo;
            Ro2 = aad::cbrt(aad::pow(Ro, T(3)) - T(3) * (Mtot - mo - Mfit) / T(4 * pi));
            Po2 = (Pnext * (Mlast_o - Mfit) + Po * (Mfit - Mnext)) / (Mlast_o - Mnext);
            To2 = (Tnext * (Mlast_o - Mfit) + To * (Mfit - Mnext)) / (Mlast_o - Mnext);
        } else {
            Ro2 = +Ro;
            Po2 = +Po;
            To2 = +To;
        }
        F[0] = (Ri2 - Ro2) / (Ri2 + Ro2);
        F[1] = (Pi2 - Po2) / (Pi2 + Po2);
        F[2] = (Ti2 - To2) / (Ti2 + To2);
    } else {
        F[0] = T(NAN);
        F[1] = T(NAN);
        F[2] = T(NAN);
    }
    // ---- reverse sweep ----
    if (ok13) {
        adj(F[2]) = (Ti2 - To2) / (Ti2 + To2);
        adj(F[1]) = (Pi2 - Po2) / (Pi2 + Po2);
        adj(F[0]) = (Ri2 - Ro2) / (Ri2 + Ro2);
        if (b_y) {
            adj(To2) = (Tnext * (Mlast_o - Mfit) + To * (Mfit - Mnext)) / (Mlast_o - Mnext);
            adj(Po2) = (Pnext * (Mlast_o - Mfit) + Po * (Mfit - Mnext)) / (Mlast_o - Mnext);
            adj(Ro2) = aad::cbrt(aad::pow(Ro, T(3)) - T(3) * (Mtot - mo - Mfit) / T(4 * pi));
            adj(Mlast_o) = Mtot - mo;
        } else {
            adj(To2) = +To;
            adj(Po2) = +Po;
            adj(Ro2) = +Ro;
        }
        if (b_c) {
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
    } else {
        adj(F[2]) = T(NAN);
        adj(F[1]) = T(NAN);
        adj(F[0]) = T(NAN);
    }
    if (ok12) {
        if (b_c) {
            integrate_layer_adj(oo0[0], yc, h_o1, rs_o1, me_o1, Mtot, T(P_max), ode_tol, -1, 0, ph_o1, oo1, co1);
            adj(me_o1) = aad::min(Mtot - Mfit, Mtot);
            adj(h_o1) = aad::pow(oo0[1], T(4)) * oo0[2] / (T(1000 * G) * (Mtot - oo0[0]));
            eos_density_adj(oo0[2], oo0[3], g_o1, ph_o1, rs_o1);
            adj(g_o1) = T(-1);
        }
    }
    if (ok11) {
        if (b_c) {
            for (int k = 2; k >= 0; --k) { adj(yc[k]) = +oo0[k + 1]; }
        }
    }
    if (ok10) {
        integrate_layer_adj(mo0, yo, h_o0, rs_o0, me_o0, Mtot, T(P_max), ode_tol, -1, 1, ph_o0, oo0, co0);
        adj(me_o0) = aad::min(Mtot - Mfit, Mm * T(ME));
        adj(rs_o0) = T(rs_o0v);
    }
    if (ok9) {
        adj(h_o0) = P0 * aad::pow(Rp, T(4)) / (T(1000 * G) * Mtot);
        adj(mo0) = Mtot - Mtot;
        adj(yo[2]) = T(Tsurf);
        adj(yo[1]) = T(P0);
        adj(yo[0]) = +Rp;
    }
    if (ok7) {
        if (b_x) {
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
        if (b_m) {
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
    if (ok6) {
        if (b_m) {
            integrate_layer_adj(oi0[0], ym, h_i1, rs_i1, me_i1, Mtot, P0, ode_tol, 1, 1, ph_i1, oi1, ci1);
            adj(me_i1) = aad::min(Mfit, (Mc + Mm) * T(ME));
            adj(h_i1) = aad::pow(oi0[1], T(4)) * oi0[2] / (T(1000 * G) * oi0[0]);
            eos_density_adj(oi0[2], T1, g_i1, ph_i1, rs_i1);
            adj(g_i1) = T(-1);
        }
    }
    if (ok5) {
        if (b_m) {
            for (int k = 2; k >= 0; --k) { adj(ym[k]) = +oi0[k + 1]; }
        }
    }
    if (ok4) {
        integrate_layer_adj(M1, yi, hi0, rs_i0, me_i0, Mtot, P0, ode_tol, 1, 0, ph_i0, oi0, ci0);
        adj(me_i0) = aad::min(Mfit, Mc * T(ME));
        adj(hi0) = T(0.25) * M1;
        eos_density_adj(P1, T1, g_i0, ph_i0, rs_i0);
        adj(g_i0) = T(-1);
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
        eos_density_adj(Pcb, Tc, rho_g, ph_c, rho_s);
        adj(Pcb) = Pc_GPa * T(1E10);
        adj(Pc_GPa) = Pc / T(1E10);
        if (b_g) { adj(rho_g) = T(mmol / V0) + P1 / T(1E13); } else { adj(rho_g) = +rho_c; }
        adj(P1) = Pc - T(2 * pi * G) * ((rho_c * r1) * (rho_c * r1)) / T(3.);
        adj(r1) = aad::cbrt(T(3) * M1 / (T(4 * pi) * rho_c));
        adj(M1) = aad::min(T(1E14), T(0.9) * Mc * T(ME));
    }
    if (ok1) {
        eos_density_adj(Pc, Tc, g_c, ph_c, rho_c);
        adj(g_c) = T(-1);
    }
    if (b_fit) { adj(Mfit) = Mfit0 + T(2E-4) * Mtot; } else { adj(Mfit) = +Mfit0; }
    adj(Mfit0) = T(0.2) * Mtot;
    adj(Mtot) = (Mc + Mm) * T(ME);
    adj(Mm) = (T(1) - fc) * M;
    adj(Mc) = fc * M;
}
