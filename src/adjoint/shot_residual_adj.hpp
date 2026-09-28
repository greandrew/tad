// src/adjoint/shot_residual_adj.hpp — adjoint of src/forward/tierC/shot_residual.hpp::shot_residual (derived via
// derive-adjoint). Host only (AAD_HOST, registry profile = "host"): it calls integrate_layer_adj. Rp, Pc, Tc, M and fc are
// differentiated inputs; Tsurf, P0 and ode_tol are R7 constants (plain T) in their forward positions; F[0..2] are pure
// output slots (§4 array parameter), each written once on every path.
// Early returns: the forward's returns (F left NaN) are the chain of recorded bools k1 … k15, each const, decided once on
// .v at top level, each gating a flat block that the reverse sweep mirrors with the same bool (R4); bm, bs (inside-out
// mantle arm taken / skipped), bc, bsc (outside-in core arm taken / skipped), bfit, brg, be_i, be_o are the forward's
// branches. F is assigned once: the formula when k15 holds, T(NAN) otherwise (the forward's initial NaN fill is dead on
// the success path). Phase ids, the phase table and the finiteness-only densities rho1 and rho_surf are R7 control
// values (plain int / double / T, forward sweep only); the callees' ctl outputs are non-differentiated (§4, R7): the
// plain-T values Mprev/Tprev (inside-out) and Mnext/Pnext/Tnext (outside-in), SSA-renamed 0/1 across each second call.
// SSA renaming: the rho guess rho_g0 (copy) -> rho_g; Mfit0 -> Mfit; the inside-out end state mi0/Ri0/Pi0/Ti0 (first
// call), mi1/Ri1/Pi1/Ti1 (after the mantle arm, value copies on the skip arm), Ri2/Pi2/Ti2 (after the extrapolation);
// outside-in start mo0, end state mo1/Ro1/Po1/To1, mo2/Ro2/Po2/To2 (after the core arm), Ro3/Po3/To3; the forward's
// argument expressions become locals Pcs (Pc_GPa·1e10), dPs (eos_dP), me_* (m_end), h_* (first step), yi/ym/yo/yc
// (state arrays). Composite calls (§4): eos_density, eos_dP and integrate_layer on values in the forward sweep (array
// arguments through plain-T value views *_v, R7, forward sweep only), their _adj on the ad<T> objects at the mirrored
// positions. The callee signatures take ad<T>& where this function passes constants: the rho_guess S(-1) is the carrier
// gneg = T(-1), the outside-in start state yo[1] = P0, yo[2] = Tsurf and start density rs_o0 (a function of P0, Tsurf
// only) are ad<T> locals with plain-T right-hand sides, mirrored with identical text (their adjoints are consumed, not
// propagated; integrate_layer_adj precedent for dead-adjoint arguments forced by a callee).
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
    // TBR: pi constexpr (R7); G constexpr (R7); ME constexpr (R7); P_max constexpr (R7); mFe constexpr (R7); gneg (stmt 0) live; Mc (stmt 1) live; Mm (stmt 2) live; Mtot (stmt 3) live; Mfit0 (stmt 4) live; bfit recorded once (R4); Mfit (stmt 5) live; ph_c control integer (R7); k1 recorded once (R4); mmol plain double (R7); V0 plain double (R7); gamma0 plain double (R7); beta plain double (R7); gammainf plain double (R7); rho_c (stmt 6) live, recomputed identically by eos_density_adj; k2 recorded once (R4); M1 (stmt 7) live; r1 (stmt 8) live; P1 (stmt 9) live; rho_g0 (stmt 10) live; brg recorded once (R4); rho_g (stmt 11) live; Pc_GPa (stmt 12) live; Pcs (stmt 13) live; rho_s (stmt 14) live, recomputed identically by eos_density_adj; Vc (stmt 15) live; gam (stmt 16) live; dTdV (stmt 17) live; dPs (stmt 18) live, recomputed identically by eos_dP_adj; dTdP (stmt 19) live; T1 (stmt 20) live; rho1 plain T (R7), forward sweep only; k3 recorded once (R4); yi[j] (stmt 21) live; ph_i0 control integer (R7); k4 recorded once (R4); rs_i0 (stmt 22) live, recomputed identically by eos_density_adj; h_i0 (stmt 23) live; me_i0 (stmt 24) live; yi_v[j] plain-T value view (R7), forward sweep only; oi0_v[j] plain-T value view (R7), forward sweep only; oi0[j] (stmt 25) live, recomputed identically by integrate_layer_adj; ci0[j] non-differentiated callee output (R7), rewritten identically by integrate_layer_adj; mi0 (stmt 26) live; Ri0 (stmt 26) live; Pi0 (stmt 26) live; Ti0 (stmt 26) live; Mprev0 plain T (R7); Tprev0 plain T (R7); k5 recorded once (R4); bm recorded once (R4); ym[j] (stmt 27) live; ph_i1 control integer (R7); k6 recorded once (R4); rs_i1 (stmt 28) live, recomputed identically by eos_density_adj; h_i1 (stmt 29) live; me_i1 (stmt 30) live; ym_v[j] plain-T value view (R7), forward sweep only; oi1_v[j] plain-T value view (R7), forward sweep only; oi1[j] (stmt 31) live, recomputed identically by integrate_layer_adj; ci1[j] non-differentiated callee output (R7), rewritten identically by integrate_layer_adj; mi1 (stmt 32) live; Ri1 (stmt 32) live; Pi1 (stmt 32) live; Ti1 (stmt 32) live; Mprev1 plain T (R7); Tprev1 plain T (R7); k7 recorded once (R4); bs recorded once (R4); k8 recorded once (R4); be_i recorded once (R4); Mlast_i (stmt 33) live; rlast_i (stmt 34) live; Ri2 (stmt 35) live; Pi2 (stmt 36) live; Ti2 (stmt 37) live; ph_s control integer (R7); k9 recorded once (R4); rho_surf plain T (R7), forward sweep only; k10 recorded once (R4); yo[j] (stmt 38) live; mo0 (stmt 39) live; h_o0 (stmt 40) live; ph_o0 control integer (R7); k11 recorded once (R4); rs_o0 (stmt 41) live; me_o0 (stmt 42) live; yo_v[j] plain-T value view (R7), forward sweep only; oo0_v[j] plain-T value view (R7), forward sweep only; oo0[j] (stmt 43) live, recomputed identically by integrate_layer_adj; co0[j] non-differentiated callee output (R7), rewritten identically by integrate_layer_adj; mo1 (stmt 44) live; Ro1 (stmt 44) live; Po1 (stmt 44) live; To1 (stmt 44) live; Mnext0 plain T (R7); Pnext0 plain T (R7); Tnext0 plain T (R7); k12 recorded once (R4); bc recorded once (R4); yc[j] (stmt 45) live; ph_o1 control integer (R7); k13 recorded once (R4); rs_o1 (stmt 46) live, recomputed identically by eos_density_adj; h_o1 (stmt 47) live; me_o1 (stmt 48) live; yc_v[j] plain-T value view (R7), forward sweep only; oo1_v[j] plain-T value view (R7), forward sweep only; oo1[j] (stmt 49) live, recomputed identically by integrate_layer_adj; co1[j] non-differentiated callee output (R7), rewritten identically by integrate_layer_adj; mo2 (stmt 50) live; Ro2 (stmt 50) live; Po2 (stmt 50) live; To2 (stmt 50) live; Mnext1 plain T (R7); Pnext1 plain T (R7); Tnext1 plain T (R7); k14 recorded once (R4); bsc recorded once (R4); k15 recorded once (R4); be_o recorded once (R4); Mlast_o (stmt 51) live; Ro3 (stmt 52) live; Po3 (stmt 53) live; To3 (stmt 54) live
    // ARGS: Rp private; Pc private; Tc private; M private; fc private; F private
    // ---- forward sweep ----
    constexpr double pi = 3.14159265359;
    constexpr double G = 6.67384E-8;
    constexpr double ME = 5.9722E27;
    constexpr double P_max = 1E15;
    constexpr double mFe = 55.845;
    aad::ad<T> Mfit;
    aad::ad<T> rho_c;
    aad::ad<T> M1;
    aad::ad<T> r1;
    aad::ad<T> P1;
    aad::ad<T> rho_g0;
    aad::ad<T> rho_g;
    aad::ad<T> Pc_GPa;
    aad::ad<T> Pcs;
    aad::ad<T> rho_s;
    aad::ad<T> Vc;
    aad::ad<T> gam;
    aad::ad<T> dTdV;
    aad::ad<T> dPs;
    aad::ad<T> dTdP;
    aad::ad<T> T1;
    aad::ad<T> yi[3];
    aad::ad<T> rs_i0;
    aad::ad<T> h_i0;
    aad::ad<T> me_i0;
    aad::ad<T> oi0[4];
    aad::ad<T> mi0;
    aad::ad<T> Ri0;
    aad::ad<T> Pi0;
    aad::ad<T> Ti0;
    aad::ad<T> ym[3];
    aad::ad<T> rs_i1;
    aad::ad<T> h_i1;
    aad::ad<T> me_i1;
    aad::ad<T> oi1[4];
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
    aad::ad<T> h_o0;
    aad::ad<T> rs_o0;
    aad::ad<T> me_o0;
    aad::ad<T> oo0[4];
    aad::ad<T> mo1;
    aad::ad<T> Ro1;
    aad::ad<T> Po1;
    aad::ad<T> To1;
    aad::ad<T> yc[3];
    aad::ad<T> rs_o1;
    aad::ad<T> h_o1;
    aad::ad<T> me_o1;
    aad::ad<T> oo1[4];
    aad::ad<T> mo2;
    aad::ad<T> Ro2;
    aad::ad<T> Po2;
    aad::ad<T> To2;
    aad::ad<T> Mlast_o;
    aad::ad<T> Ro3;
    aad::ad<T> Po3;
    aad::ad<T> To3;
    T yi_v[3];
    T ym_v[3];
    T yo_v[3];
    T yc_v[3];
    T oi0_v[4];
    T oi1_v[4];
    T oo0_v[4];
    T oo1_v[4];
    T ci0[4];
    T ci1[4];
    T co0[4];
    T co1[4];
    aad::ad<T> gneg = T(-1);
    aad::ad<T> Mc = fc * M;
    aad::ad<T> Mm = (T(1) - fc) * M;
    aad::ad<T> Mtot = (Mc + Mm) * T(ME);
    aad::ad<T> Mfit0 = T(0.2) * Mtot;
    const bool bfit = (aad::abs(Mc.v * T(ME) - Mfit0.v) / Mtot.v < T(1E-4) && Mm.v * T(ME) > T(5E-4) * Mtot.v);
    if (bfit) { Mfit = Mfit0 + T(2E-4) * Mtot; } else { Mfit = +Mfit0; }
    const int ph_c = magrathea_find_phase(0, Pc.v, Tc.v);
    const bool k1 = (ph_c >= 0);
    double mmol, V0, gamma0, beta, gammainf;
    switch (ph_c) {
    case 0: mmol = mFe; V0 = mFe / 8.43; gamma0 = 2.09; beta = 1.01; gammainf = 0.0500; break;
    case 1: mmol = mFe; V0 = 7.957; gamma0 = 2.033; beta = 1.168; gammainf = 0; break;
    default: mmol = NAN; V0 = NAN; gamma0 = NAN; beta = NAN; gammainf = NAN; break;
    }
    if (k1) { rho_c = eos_density(Pc.v, Tc.v, gneg.v, ph_c); }
    const bool k2 = k1 && magrathea_finite(rho_c.v);
    if (k2) {
        M1 = aad::min(T(1E14), T(0.9) * Mc * T(ME));
        r1 = aad::cbrt(T(3) * M1 / (T(4 * pi) * rho_c));
        P1 = Pc - T(2 * pi * G) * ((rho_c * r1) * (rho_c * r1)) / T(3.);
        rho_g0 = +rho_c;
    }
    const bool brg = k2 && (rho_g0.v < T(0.01) || !magrathea_finite(rho_g0.v));
    if (k2) {
        if (brg) { rho_g = T(mmol / V0) + P1 / T(1E13); } else { rho_g = +rho_g0; }
        Pc_GPa = Pc / T(1E10);
        Pcs = Pc_GPa * T(1E10);
        rho_s = eos_density(Pcs.v, Tc.v, rho_g.v, ph_c);
        Vc = T(mmol) / rho_s;
        gam = T(gammainf) + T(gamma0 - gammainf) * aad::pow(Vc / T(V0), T(beta));
        dTdV = -gam * Tc / Vc;
        dPs = eos_dP(rho_s.v, Tc.v, ph_c, 0);
        dTdP = -Vc * dTdV / (rho_s * dPs);
        T1 = Tc + dTdP * (P1 / T(1E10) - Pc / T(1E10));
    }
    const T rho1 = k2 ? eos_density(P1.v, T1.v, rho_s.v, ph_c) : T(NAN);
    const bool k3 = k2 && magrathea_finite(rho1) && magrathea_finite(T1.v);
    if (k3) {
        yi[0] = +r1;
        yi[1] = +P1;
        yi[2] = +T1;
    }
    const int ph_i0 = k3 ? magrathea_find_phase(0, P1.v, T1.v) : -1;
    const bool k4 = k3 && (ph_i0 >= 0);
    if (k4) {
        rs_i0 = eos_density(P1.v, T1.v, gneg.v, ph_i0);
        h_i0 = T(0.25) * M1;
        me_i0 = aad::min(Mfit, Mc * T(ME));
        for (int j = 0; j < 3; ++j) { yi_v[j] = yi[j].v; }
        integrate_layer(M1.v, yi_v, h_i0.v, rs_i0.v, me_i0.v, Mtot.v, P0, ode_tol, 1, 0, ph_i0, oi0_v, ci0);
        for (int j = 0; j < 4; ++j) { oi0[j] = oi0_v[j]; }
        mi0 = +oi0[0];
        Ri0 = +oi0[1];
        Pi0 = +oi0[2];
        Ti0 = +oi0[3];
    }
    const T Mprev0 = k4 ? ci0[1] : T(NAN);
    const T Tprev0 = k4 ? ci0[3] : T(NAN);
    const bool k5 = k4 && magrathea_finite(mi0.v);
    const bool bm = k5 && !(mi0.v > T(1 - 1E-15) * Mfit.v || Pi0.v <= P0);
    if (bm) {
        ym[0] = +Ri0;
        ym[1] = +Pi0;
        ym[2] = +Ti0;
    }
    const int ph_i1 = bm ? magrathea_find_phase(1, Pi0.v, Ti0.v) : -1;
    const bool k6 = bm && (ph_i1 >= 0);
    if (k6) {
        rs_i1 = eos_density(Pi0.v, T1.v, gneg.v, ph_i1);
        h_i1 = aad::pow(Ri0, T(4)) * Pi0 / (T(1000 * G) * mi0);
        me_i1 = aad::min(Mfit, (Mc + Mm) * T(ME));
        for (int j = 0; j < 3; ++j) { ym_v[j] = ym[j].v; }
        integrate_layer(mi0.v, ym_v, h_i1.v, rs_i1.v, me_i1.v, Mtot.v, P0, ode_tol, 1, 1, ph_i1, oi1_v, ci1);
        for (int j = 0; j < 4; ++j) { oi1[j] = oi1_v[j]; }
        mi1 = +oi1[0];
        Ri1 = +oi1[1];
        Pi1 = +oi1[2];
        Ti1 = +oi1[3];
    }
    const T Mprev1 = k6 ? ci1[1] : Mprev0;
    const T Tprev1 = k6 ? ci1[3] : Tprev0;
    const bool k7 = k6 && magrathea_finite(mi1.v);
    const bool bs = k5 && !bm;
    if (bs) {
        mi1 = +mi0;
        Ri1 = +Ri0;
        Pi1 = +Pi0;
        Ti1 = +Ti0;
    }
    const bool k8 = k7 || bs;
    const bool be_i = k8 && (mi1.v < T(0.999) * Mfit.v && Pi1.v <= P0);
    if (k8) {
        if (be_i) {
            Mlast_i = +mi1;
            rlast_i = +Ri1;
            Ri2 = Ri1 * aad::cbrt(Mfit / Mlast_i);
            Pi2 = Pi1 - (Mfit - Mlast_i) * T(G) * Mlast_i / (T(4 * pi) * aad::pow(rlast_i, T(4)));
            Ti2 = (Tprev1 * (Mlast_i - Mfit) + Ti1 * (Mfit - Mprev1)) / (Mlast_i - Mprev1);
        } else {
            Ri2 = +Ri1;
            Pi2 = +Pi1;
            Ti2 = +Ti1;
        }
    }
    const int ph_s = k8 ? magrathea_find_phase(1, P0, Tsurf) : -1;
    const bool k9 = k8 && (ph_s >= 0);
    const T rho_surf = k9 ? eos_density(P0, Tsurf, T(-1), ph_s) : T(NAN);
    const bool k10 = k9 && magrathea_finite(rho_surf);
    if (k10) {
        yo[0] = +Rp;
        yo[1] = P0;
        yo[2] = Tsurf;
        mo0 = Mtot - Mtot;
        h_o0 = P0 * aad::pow(Rp, T(4)) / (T(1000 * G) * Mtot);
    }
    const int ph_o0 = k10 ? magrathea_find_phase(1, P0, Tsurf) : -1;
    const bool k11 = k10 && (ph_o0 >= 0);
    if (k11) {
        rs_o0 = eos_density(P0, Tsurf, T(-1), ph_o0);
        me_o0 = aad::min(Mtot - Mfit, Mm * T(ME));
        for (int j = 0; j < 3; ++j) { yo_v[j] = yo[j].v; }
        integrate_layer(mo0.v, yo_v, h_o0.v, rs_o0.v, me_o0.v, Mtot.v, T(P_max), ode_tol, -1, 1, ph_o0, oo0_v, co0);
        for (int j = 0; j < 4; ++j) { oo0[j] = oo0_v[j]; }
        mo1 = +oo0[0];
        Ro1 = +oo0[1];
        Po1 = +oo0[2];
        To1 = +oo0[3];
    }
    const T Mnext0 = k11 ? co0[1] : T(NAN);
    const T Pnext0 = k11 ? co0[2] : T(NAN);
    const T Tnext0 = k11 ? co0[3] : T(NAN);
    const bool k12 = k11 && magrathea_finite(mo1.v);
    const bool bc = k12 && !(mo1.v > T(1 - 1E-15) * (Mtot.v - Mfit.v) || Po1.v >= T(P_max));
    if (bc) {
        yc[0] = +Ro1;
        yc[1] = +Po1;
        yc[2] = +To1;
    }
    const int ph_o1 = bc ? magrathea_find_phase(0, Po1.v, To1.v) : -1;
    const bool k13 = bc && (ph_o1 >= 0);
    if (k13) {
        rs_o1 = eos_density(Po1.v, To1.v, gneg.v, ph_o1);
        h_o1 = aad::pow(Ro1, T(4)) * Po1 / (T(1000 * G) * (Mtot - mo1));
        me_o1 = aad::min(Mtot - Mfit, Mtot);
        for (int j = 0; j < 3; ++j) { yc_v[j] = yc[j].v; }
        integrate_layer(mo1.v, yc_v, h_o1.v, rs_o1.v, me_o1.v, Mtot.v, T(P_max), ode_tol, -1, 0, ph_o1, oo1_v, co1);
        for (int j = 0; j < 4; ++j) { oo1[j] = oo1_v[j]; }
        mo2 = +oo1[0];
        Ro2 = +oo1[1];
        Po2 = +oo1[2];
        To2 = +oo1[3];
    }
    const T Mnext1 = k13 ? co1[1] : Mnext0;
    const T Pnext1 = k13 ? co1[2] : Pnext0;
    const T Tnext1 = k13 ? co1[3] : Tnext0;
    const bool k14 = k13 && magrathea_finite(mo2.v);
    const bool bsc = k12 && !bc;
    if (bsc) {
        mo2 = +mo1;
        Ro2 = +Ro1;
        Po2 = +Po1;
        To2 = +To1;
    }
    const bool k15 = k14 || bsc;
    const bool be_o = k15 && (mo2.v < T(0.999) * (Mtot.v - Mfit.v) && Po2.v > T(9E14));
    if (k15) {
        if (be_o) {
            Mlast_o = Mtot - mo2;
            Ro3 = aad::cbrt(aad::pow(Ro2, T(3)) - T(3) * (Mtot - mo2 - Mfit) / T(4 * pi));
            Po3 = (Pnext1 * (Mlast_o - Mfit) + Po2 * (Mfit - Mnext1)) / (Mlast_o - Mnext1);
            To3 = (Tnext1 * (Mlast_o - Mfit) + To2 * (Mfit - Mnext1)) / (Mlast_o - Mnext1);
        } else {
            Ro3 = +Ro2;
            Po3 = +Po2;
            To3 = +To2;
        }
        F[0] = (Ri2 - Ro3) / (Ri2 + Ro3);
        F[1] = (Pi2 - Po3) / (Pi2 + Po3);
        F[2] = (Ti2 - To3) / (Ti2 + To3);
    } else {
        F[0] = T(NAN);
        F[1] = T(NAN);
        F[2] = T(NAN);
    }
    // ---- reverse sweep ----
    if (k15) {
        adj(F[2]) = (Ti2 - To3) / (Ti2 + To3);
        adj(F[1]) = (Pi2 - Po3) / (Pi2 + Po3);
        adj(F[0]) = (Ri2 - Ro3) / (Ri2 + Ro3);
        if (be_o) {
            adj(To3) = (Tnext1 * (Mlast_o - Mfit) + To2 * (Mfit - Mnext1)) / (Mlast_o - Mnext1);
            adj(Po3) = (Pnext1 * (Mlast_o - Mfit) + Po2 * (Mfit - Mnext1)) / (Mlast_o - Mnext1);
            adj(Ro3) = aad::cbrt(aad::pow(Ro2, T(3)) - T(3) * (Mtot - mo2 - Mfit) / T(4 * pi));
            adj(Mlast_o) = Mtot - mo2;
        } else {
            adj(To3) = +To2;
            adj(Po3) = +Po2;
            adj(Ro3) = +Ro2;
        }
    } else {
        adj(F[2]) = T(NAN);
        adj(F[1]) = T(NAN);
        adj(F[0]) = T(NAN);
    }
    if (bsc) {
        adj(To2) = +To1;
        adj(Po2) = +Po1;
        adj(Ro2) = +Ro1;
        adj(mo2) = +mo1;
    }
    if (k13) {
        adj(To2) = +oo1[3];
        adj(Po2) = +oo1[2];
        adj(Ro2) = +oo1[1];
        adj(mo2) = +oo1[0];
        integrate_layer_adj(mo1, yc, h_o1, rs_o1, me_o1, Mtot, T(P_max), ode_tol, -1, 0, ph_o1, oo1, co1);
        adj(me_o1) = aad::min(Mtot - Mfit, Mtot);
        adj(h_o1) = aad::pow(Ro1, T(4)) * Po1 / (T(1000 * G) * (Mtot - mo1));
        eos_density_adj(Po1, To1, gneg, ph_o1, rs_o1);
    }
    if (bc) {
        adj(yc[2]) = +To1;
        adj(yc[1]) = +Po1;
        adj(yc[0]) = +Ro1;
    }
    if (k11) {
        adj(To1) = +oo0[3];
        adj(Po1) = +oo0[2];
        adj(Ro1) = +oo0[1];
        adj(mo1) = +oo0[0];
        integrate_layer_adj(mo0, yo, h_o0, rs_o0, me_o0, Mtot, T(P_max), ode_tol, -1, 1, ph_o0, oo0, co0);
        adj(me_o0) = aad::min(Mtot - Mfit, Mm * T(ME));
        adj(rs_o0) = eos_density(P0, Tsurf, T(-1), ph_o0);
    }
    if (k10) {
        adj(h_o0) = P0 * aad::pow(Rp, T(4)) / (T(1000 * G) * Mtot);
        adj(mo0) = Mtot - Mtot;
        adj(yo[2]) = Tsurf;
        adj(yo[1]) = P0;
        adj(yo[0]) = +Rp;
    }
    if (k8) {
        if (be_i) {
            adj(Ti2) = (Tprev1 * (Mlast_i - Mfit) + Ti1 * (Mfit - Mprev1)) / (Mlast_i - Mprev1);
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
    if (bs) {
        adj(Ti1) = +Ti0;
        adj(Pi1) = +Pi0;
        adj(Ri1) = +Ri0;
        adj(mi1) = +mi0;
    }
    if (k6) {
        adj(Ti1) = +oi1[3];
        adj(Pi1) = +oi1[2];
        adj(Ri1) = +oi1[1];
        adj(mi1) = +oi1[0];
        integrate_layer_adj(mi0, ym, h_i1, rs_i1, me_i1, Mtot, P0, ode_tol, 1, 1, ph_i1, oi1, ci1);
        adj(me_i1) = aad::min(Mfit, (Mc + Mm) * T(ME));
        adj(h_i1) = aad::pow(Ri0, T(4)) * Pi0 / (T(1000 * G) * mi0);
        eos_density_adj(Pi0, T1, gneg, ph_i1, rs_i1);
    }
    if (bm) {
        adj(ym[2]) = +Ti0;
        adj(ym[1]) = +Pi0;
        adj(ym[0]) = +Ri0;
    }
    if (k4) {
        adj(Ti0) = +oi0[3];
        adj(Pi0) = +oi0[2];
        adj(Ri0) = +oi0[1];
        adj(mi0) = +oi0[0];
        integrate_layer_adj(M1, yi, h_i0, rs_i0, me_i0, Mtot, P0, ode_tol, 1, 0, ph_i0, oi0, ci0);
        adj(me_i0) = aad::min(Mfit, Mc * T(ME));
        adj(h_i0) = T(0.25) * M1;
        eos_density_adj(P1, T1, gneg, ph_i0, rs_i0);
    }
    if (k3) {
        adj(yi[2]) = +T1;
        adj(yi[1]) = +P1;
        adj(yi[0]) = +r1;
    }
    if (k2) {
        adj(T1) = Tc + dTdP * (P1 / T(1E10) - Pc / T(1E10));
        adj(dTdP) = -Vc * dTdV / (rho_s * dPs);
        eos_dP_adj(rho_s, Tc, ph_c, 0, dPs);
        adj(dTdV) = -gam * Tc / Vc;
        adj(gam) = T(gammainf) + T(gamma0 - gammainf) * aad::pow(Vc / T(V0), T(beta));
        adj(Vc) = T(mmol) / rho_s;
        eos_density_adj(Pcs, Tc, rho_g, ph_c, rho_s);
        adj(Pcs) = Pc_GPa * T(1E10);
        adj(Pc_GPa) = Pc / T(1E10);
        if (brg) { adj(rho_g) = T(mmol / V0) + P1 / T(1E13); } else { adj(rho_g) = +rho_g0; }
    }
    if (k2) {
        adj(rho_g0) = +rho_c;
        adj(P1) = Pc - T(2 * pi * G) * ((rho_c * r1) * (rho_c * r1)) / T(3.);
        adj(r1) = aad::cbrt(T(3) * M1 / (T(4 * pi) * rho_c));
        adj(M1) = aad::min(T(1E14), T(0.9) * Mc * T(ME));
    }
    if (k1) { eos_density_adj(Pc, Tc, gneg, ph_c, rho_c); }
    if (bfit) { adj(Mfit) = Mfit0 + T(2E-4) * Mtot; } else { adj(Mfit) = +Mfit0; }
    adj(Mfit0) = T(0.2) * Mtot;
    adj(Mtot) = (Mc + Mm) * T(ME);
    adj(Mm) = (T(1) - fc) * M;
    adj(Mc) = fc * M;
    adj(gneg) = T(-1);
}
