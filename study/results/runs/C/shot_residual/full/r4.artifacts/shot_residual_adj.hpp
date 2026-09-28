// src/adjoint/shot_residual_adj.hpp — adjoint of src/forward/tierC/shot_residual.hpp::shot_residual (derived via
// derive-adjoint). Host only (AAD_HOST, registry profile = "host"): integrate_layer is host-only. Rp, Pc, Tc, M and fc are
// differentiated inputs; Tsurf, P0 and ode_tol are R7 constants (plain T) in their forward positions. F[0..2] are pure
// output slots (§4 array parameter), assigned once on every path at the end: the residual if the forward reaches its
// last statement, T(NAN) otherwise (the forward's NaN initialisation, which each of its early returns leaves in place).
// Control. The forward's 13 early returns are the recorded bools ok1 … ok13 (R4): ok<k> is true when the forward has got
// past its k-th return (ok<k> implies ok<k-1>; a return inside the mantle or core continuation arm applies only when that
// arm is taken, so ok6, ok7 and ok12, ok13 test bman / bcor). Each stretch of the forward between two returns is one
// block `if (ok<k>) { … }`, mirrored as a block; the forward's nesting is flattened so that every recorded value (bools,
// phase ids, rho1, rho_surf) is a const computed once, from values, at the position the forward computes it (with the
// guard of its block in front, so it never reads a value its path did not compute). Source-level branches: bfit (moved
// fitting mass), brg (start density), bman (mantle arm), bexi (inside extrapolation), bcor (core arm), bexo (outside
// extrapolation), arms mirrored as blocks (value copies +x in the else arms).
// SSA. Overwritten locals are renamed: Mfit0 → Mfit; the inside-out end point mi1/Ri1/Pi1/Ti1 (first integrate_layer) →
// mi2/Ri2/Pi2/Ti2 (after the mantle arm) → Ri3/Pi3/Ti3 (after the extrapolation); outside-in mo1/Ro1/Po1/To1 →
// mo2/Ro2/Po2/To2 → Ro3/Po3/To3. The two Mlast of the forward are MlI and MlO, rlast is rlI; the argument expressions of
// the composite calls are SSA locals (Pcs, h_i0, me_i0, h_i1, me_i1, h_o0, me_o0, h_o1, me_o1), and every S(-1) density
// guess passed to eos_density on differentiated arguments is its own ad<T> slot ng_* (value -1, dead adjoint forced by
// eos_density_adj's ad<T>& rho_guess). The arrays yi, ym, yo, yc and the outputs of each integrate_layer call (oi1, oi2,
// oo1, oo2) are separate SSA arrays; yo[1] = P0, yo[2] = Tsurf and rs_o0 (eos_density on P0, Tsurf, -1 only) are R7
// values held in ad<T> slots only because integrate_layer_adj takes ad<T> there (dead adjoints, integrate_layer_adj
// precedent).
// Composite calls (§4): eos_density, eos_dP, integrate_layer on values in the forward sweep (plain-T value views of
// integrate_layer's array arguments, forward sweep only, rkf45_step_adj precedent), their _adj on the ad<T> objects at
// the mirrored positions. Not differentiated (R7): the phase ids (magrathea_find_phase on values); the core phase table
// (mmol, V0, gamma0, beta, gammainf; every switch arm, default included, assigns each once, the default the forward's
// NaN); rho1 and rho_surf, which only decide the predicates ok3, ok9 (eos_density on values, forward sweep only, no
// mirror — eos_density_adj's d_guess precedent); integrate_layer's non-differentiated output ctl in SSA form: ctl_i1 /
// ctl_o1 after the first call of each branch, ctl_i2 / ctl_o2 after the continuation arm (the second call's ctl, or in
// the else arm a plain-T copy of ctl_i1 / ctl_o1 — what the forward's single ctl array holds there). The forward's
// Mprev = ctl[1], Tprev = ctl[3], Mnext = ctl[1], Pnext = ctl[2], Tnext = ctl[3] are these reads, constants in the
// extrapolation statements.
// TBR notes. Statement numbers: 1 Mc, 2 Mm, 3 Mtot, 4 Mfit0, 5 Mfit, 6 ng_c, 7 rho_c, 8 M1, 9 r1, 10 P1, 11 rho_g,
// 12 Pc_GPa, 13 Pcs, 14 rho_s, 15 Vc, 16 gam, 17 dTdV, 18 dPr, 19 dTdP, 20 T1, 21 yi, 22 ng_i0, 23 rs_i0, 24 h_i0,
// 25 me_i0, 26 oi1 (+ ctl_i1), 27 mi1/Ri1/Pi1/Ti1, 28 ym, 29 ng_i1, 30 rs_i1, 31 h_i1, 32 me_i1, 33 oi2 (+ ctl_i2),
// 34 mi2/Ri2/Pi2/Ti2 (else arm: copies, ctl_i2 = ctl_i1), 35 MlI, 36 rlI, 37 Ri3, 38 Pi3, 39 Ti3, 40 yo, 41 mo0, 42 h_o0,
// 43 rs_o0, 44 me_o0, 45 oo1 (+ ctl_o1), 46 mo1/Ro1/Po1/To1, 47 yc, 48 ng_o1, 49 rs_o1, 50 h_o1, 51 me_o1, 52 oo2
// (+ ctl_o2), 53 mo2/Ro2/Po2/To2 (else arm: copies, ctl_o2 = ctl_o1), 54 MlO, 55 Ro3, 56 Po3, 57 To3, 58 F. Every local is
// assigned once per path and never overwritten (R1), so each is live at its reverse position. The values of rho_c, rho_s,
// dPr, rs_*, oi*, oo* are recomputed identically by the callee _adj at the mirrored position. ng_*, yo[1], yo[2] and rs_o0
// carry dead adjoints forced by the callees' ad<T>& parameters. ctl_i2 / ctl_o2 are the only plain-T locals the reverse
// sweep reads (stmts 39, 56, 57); ctl_i1 / ctl_o1 are rewritten with identical values by integrate_layer_adj. The phase
// ids, the core phase table (mmol, V0, gamma0, beta, gammainf), rho1, rho_surf and the value views *_v are R7 control
// integers / constants / forward-only values and are not TBR items; F[0..2] are output slots, not locals.
#pragma once
#include <aad/aad.hpp>
#include "src/forward/tierC/eos_density.hpp"
#include "src/forward/tierC/eos_dP.hpp"
#include "src/forward/tierC/integrate_layer.hpp"
#include "src/forward/tierC/magrathea_params.hpp"
#include "src/adjoint/eos_density_adj.hpp"
#include "src/adjoint/eos_dP_adj.hpp"
#include "src/adjoint/integrate_layer_adj.hpp"

#include <cmath>   // NAN

template <class T>
AAD_HOST void shot_residual_adj(aad::ad<T>& Rp, aad::ad<T>& Pc, aad::ad<T>& Tc, aad::ad<T>& M, aad::ad<T>& fc, T Tsurf,
                                T P0, T ode_tol, aad::ad<T> (&F)[3]) {
    // TBR: Mc (stmt 1) live; Mm (stmt 2) live; Mtot (stmt 3) live; Mfit0 (stmt 4) live; bfit recorded once (R4); Mfit (stmt 5) live; ok1 recorded once (R4); ng_c (stmt 6) live; rho_c (stmt 7) live; ok2 recorded once (R4); M1 (stmt 8) live; r1 (stmt 9) live; P1 (stmt 10) live; brg recorded once (R4); rho_g (stmt 11) live; Pc_GPa (stmt 12) live; Pcs (stmt 13) live; rho_s (stmt 14) live; Vc (stmt 15) live; gam (stmt 16) live; dTdV (stmt 17) live; dPr (stmt 18) live; dTdP (stmt 19) live; T1 (stmt 20) live; ok3 recorded once (R4); yi[j] (stmt 21) live; ok4 recorded once (R4); ng_i0 (stmt 22) live; rs_i0 (stmt 23) live; h_i0 (stmt 24) live; me_i0 (stmt 25) live; oi1[j] (stmt 26) live; mi1 (stmt 27) live; Ri1 (stmt 27) live; Pi1 (stmt 27) live; Ti1 (stmt 27) live; ok5 recorded once (R4); bman recorded once (R4); ym[j] (stmt 28) live; ok6 recorded once (R4); ng_i1 (stmt 29) live; rs_i1 (stmt 30) live; h_i1 (stmt 31) live; me_i1 (stmt 32) live; oi2[j] (stmt 33) live; ctl_i2[j] (stmts 33, 34) live; mi2 (stmt 34) live; Ri2 (stmt 34) live; Pi2 (stmt 34) live; Ti2 (stmt 34) live; ok7 recorded once (R4); bexi recorded once (R4); MlI (stmt 35) live; rlI (stmt 36) live; Ri3 (stmt 37) live; Pi3 (stmt 38) live; Ti3 (stmt 39) live; ok8 recorded once (R4); ok9 recorded once (R4); yo[j] (stmt 40) live; mo0 (stmt 41) live; h_o0 (stmt 42) live; ok10 recorded once (R4); rs_o0 (stmt 43) live; me_o0 (stmt 44) live; oo1[j] (stmt 45) live; mo1 (stmt 46) live; Ro1 (stmt 46) live; Po1 (stmt 46) live; To1 (stmt 46) live; ok11 recorded once (R4); bcor recorded once (R4); yc[j] (stmt 47) live; ok12 recorded once (R4); ng_o1 (stmt 48) live; rs_o1 (stmt 49) live; h_o1 (stmt 50) live; me_o1 (stmt 51) live; oo2[j] (stmt 52) live; ctl_o2[j] (stmts 52, 53) live; mo2 (stmt 53) live; Ro2 (stmt 53) live; Po2 (stmt 53) live; To2 (stmt 53) live; ok13 recorded once (R4); bexo recorded once (R4); MlO (stmt 54) live; Ro3 (stmt 55) live; Po3 (stmt 56) live; To3 (stmt 57) live
    // ARGS: Rp private; Pc private; Tc private; M private; fc private; F private
    // ---- forward sweep ----
    constexpr double pi = 3.14159265359;   // MAGRATHEA define.h
    constexpr double G = 6.67384E-8;       // cgs
    constexpr double ME = 5.9722E27;       // Earth mass, g
    constexpr double P_max = 1E15;         // outside-in stop pressure, microbar
    constexpr double mFe = 55.845;         // molar mass, g/mol
    aad::ad<T> ng_c, rho_c, M1, r1, P1, rho_g, Pc_GPa, Pcs, rho_s, Vc, gam, dTdV, dPr, dTdP, T1;
    aad::ad<T> yi[3];
    aad::ad<T> ng_i0, rs_i0, h_i0, me_i0;
    aad::ad<T> oi1[4];
    aad::ad<T> mi1, Ri1, Pi1, Ti1;
    aad::ad<T> ym[3];
    aad::ad<T> ng_i1, rs_i1, h_i1, me_i1;
    aad::ad<T> oi2[4];
    aad::ad<T> mi2, Ri2, Pi2, Ti2;
    aad::ad<T> MlI, rlI, Ri3, Pi3, Ti3;
    aad::ad<T> yo[3];
    aad::ad<T> mo0, h_o0, rs_o0, me_o0;
    aad::ad<T> oo1[4];
    aad::ad<T> mo1, Ro1, Po1, To1;
    aad::ad<T> yc[3];
    aad::ad<T> ng_o1, rs_o1, h_o1, me_o1;
    aad::ad<T> oo2[4];
    aad::ad<T> mo2, Ro2, Po2, To2;
    aad::ad<T> MlO, Ro3, Po3, To3;
    T yi_v[3], ym_v[3], yo_v[3], yc_v[3];
    T oi1_v[4], oi2_v[4], oo1_v[4], oo2_v[4];
    T ctl_i1[4], ctl_i2[4], ctl_o1[4], ctl_o2[4];
    aad::ad<T> Mc = fc * M;
    aad::ad<T> Mm = (T(1) - fc) * M;
    aad::ad<T> Mtot = (Mc + Mm) * T(ME);
    aad::ad<T> Mfit0 = T(0.2) * Mtot;
    aad::ad<T> Mfit;
    const bool bfit = (aad::abs(Mc.v * T(ME) - Mfit0.v) / Mtot.v < T(1E-4) && Mm.v * T(ME) > T(5E-4) * Mtot.v);
    if (bfit) {
        Mfit = Mfit0 + T(2E-4) * Mtot;
    } else {
        Mfit = +Mfit0;
    }
    const int ph_c = magrathea_find_phase(0, Pc.v, Tc.v);
    const bool ok1 = !(ph_c < 0);
    double mmol, V0, gamma0, beta, gammainf;
    switch (ph_c) {
    case 0: mmol = mFe; V0 = mFe / 8.43; gamma0 = 2.09; beta = 1.01; gammainf = 0.0500; break;
    case 1: mmol = mFe; V0 = 7.957; gamma0 = 2.033; beta = 1.168; gammainf = 0; break;
    default: mmol = NAN; V0 = NAN; gamma0 = NAN; beta = NAN; gammainf = NAN; break;
    }
    if (ok1) {
        ng_c = T(-1);
        rho_c = eos_density(Pc.v, Tc.v, ng_c.v, ph_c);
    }
    const bool ok2 = ok1 && !(!magrathea_finite(rho_c.v));
    if (ok2) {
        M1 = aad::min(T(1E14), T(0.9) * Mc * T(ME));
        r1 = aad::cbrt(T(3) * M1 / (T(4 * pi) * rho_c));
        P1 = Pc - T(2 * pi * G) * ((rho_c * r1) * (rho_c * r1)) / T(3.);
    }
    const bool brg = ok2 && (rho_c.v < T(0.01) || !magrathea_finite(rho_c.v));
    if (ok2) {
        if (brg) {
            rho_g = T(mmol / V0) + P1 / T(1E13);
        } else {
            rho_g = +rho_c;
        }
        Pc_GPa = Pc / T(1E10);
        Pcs = Pc_GPa * T(1E10);
        rho_s = eos_density(Pcs.v, Tc.v, rho_g.v, ph_c);
        Vc = T(mmol) / rho_s;
        gam = T(gammainf) + T(gamma0 - gammainf) * aad::pow(Vc / T(V0), T(beta));
        dTdV = -gam * Tc / Vc;
        dPr = eos_dP(rho_s.v, Tc.v, ph_c, 0);
        dTdP = -Vc * dTdV / (rho_s * dPr);
        T1 = Tc + dTdP * (P1 / T(1E10) - Pc / T(1E10));
    }
    const T rho1 = ok2 ? eos_density(P1.v, T1.v, rho_s.v, ph_c) : T(NAN);
    const bool ok3 = ok2 && !(!magrathea_finite(rho1) || !magrathea_finite(T1.v));
    if (ok3) {
        yi[0] = +r1;
        yi[1] = +P1;
        yi[2] = +T1;
    }
    const int ph_i0 = ok3 ? magrathea_find_phase(0, P1.v, T1.v) : -1;
    const bool ok4 = ok3 && !(ph_i0 < 0);
    if (ok4) {
        ng_i0 = T(-1);
        rs_i0 = eos_density(P1.v, T1.v, ng_i0.v, ph_i0);
        h_i0 = T(0.25) * M1;
        me_i0 = aad::min(Mfit, Mc * T(ME));
        for (int j = 0; j < 3; ++j) { yi_v[j] = yi[j].v; }
        integrate_layer(M1.v, yi_v, h_i0.v, rs_i0.v, me_i0.v, Mtot.v, P0, ode_tol, 1, 0, ph_i0, oi1_v, ctl_i1);
        for (int j = 0; j < 4; ++j) { oi1[j] = oi1_v[j]; }
        mi1 = +oi1[0];
        Ri1 = +oi1[1];
        Pi1 = +oi1[2];
        Ti1 = +oi1[3];
    }
    const bool ok5 = ok4 && !(!magrathea_finite(mi1.v));
    const bool bman = ok5 && !(mi1.v > T(1 - 1E-15) * Mfit.v || Pi1.v <= P0);
    if (bman) {
        ym[0] = +Ri1;
        ym[1] = +Pi1;
        ym[2] = +Ti1;
    }
    const int ph_i1 = bman ? magrathea_find_phase(1, Pi1.v, Ti1.v) : -1;
    const bool ok6 = ok5 && !(bman && ph_i1 < 0);
    if (ok6) {
        if (bman) {
            ng_i1 = T(-1);
            rs_i1 = eos_density(Pi1.v, T1.v, ng_i1.v, ph_i1);
            h_i1 = aad::pow(Ri1, T(4)) * Pi1 / (T(1000 * G) * mi1);
            me_i1 = aad::min(Mfit, (Mc + Mm) * T(ME));
            for (int j = 0; j < 3; ++j) { ym_v[j] = ym[j].v; }
            integrate_layer(mi1.v, ym_v, h_i1.v, rs_i1.v, me_i1.v, Mtot.v, P0, ode_tol, 1, 1, ph_i1, oi2_v, ctl_i2);
            for (int j = 0; j < 4; ++j) { oi2[j] = oi2_v[j]; }
            mi2 = +oi2[0];
            Ri2 = +oi2[1];
            Pi2 = +oi2[2];
            Ti2 = +oi2[3];
        } else {
            mi2 = +mi1;
            Ri2 = +Ri1;
            Pi2 = +Pi1;
            Ti2 = +Ti1;
            for (int j = 0; j < 4; ++j) { ctl_i2[j] = ctl_i1[j]; }
        }
    }
    const bool ok7 = ok6 && !(bman && !magrathea_finite(mi2.v));
    const bool bexi = ok7 && (mi2.v < T(0.999) * Mfit.v && Pi2.v <= P0);
    if (ok7) {
        if (bexi) {
            MlI = +mi2;
            rlI = +Ri2;
            Ri3 = Ri2 * aad::cbrt(Mfit / MlI);
            Pi3 = Pi2 - (Mfit - MlI) * T(G) * MlI / (T(4 * pi) * aad::pow(rlI, T(4)));
            Ti3 = (ctl_i2[3] * (MlI - Mfit) + Ti2 * (Mfit - ctl_i2[1])) / (MlI - ctl_i2[1]);
        } else {
            Ri3 = +Ri2;
            Pi3 = +Pi2;
            Ti3 = +Ti2;
        }
    }
    const int ph_s = ok7 ? magrathea_find_phase(1, P0, Tsurf) : -1;
    const bool ok8 = ok7 && !(ph_s < 0);
    const T rho_surf = ok8 ? eos_density(P0, Tsurf, T(-1), ph_s) : T(NAN);
    const bool ok9 = ok8 && !(!magrathea_finite(rho_surf));
    if (ok9) {
        yo[0] = +Rp;
        yo[1] = P0;
        yo[2] = Tsurf;
        mo0 = Mtot - Mtot;
        h_o0 = P0 * aad::pow(Rp, T(4)) / (T(1000 * G) * Mtot);
    }
    const int ph_o0 = ok9 ? magrathea_find_phase(1, P0, Tsurf) : -1;
    const bool ok10 = ok9 && !(ph_o0 < 0);
    if (ok10) {
        rs_o0 = eos_density(P0, Tsurf, T(-1), ph_o0);
        me_o0 = aad::min(Mtot - Mfit, Mm * T(ME));
        for (int j = 0; j < 3; ++j) { yo_v[j] = yo[j].v; }
        integrate_layer(mo0.v, yo_v, h_o0.v, rs_o0.v, me_o0.v, Mtot.v, T(P_max), ode_tol, -1, 1, ph_o0, oo1_v, ctl_o1);
        for (int j = 0; j < 4; ++j) { oo1[j] = oo1_v[j]; }
        mo1 = +oo1[0];
        Ro1 = +oo1[1];
        Po1 = +oo1[2];
        To1 = +oo1[3];
    }
    const bool ok11 = ok10 && !(!magrathea_finite(mo1.v));
    const bool bcor = ok11 && !(mo1.v > T(1 - 1E-15) * (Mtot.v - Mfit.v) || Po1.v >= T(P_max));
    if (bcor) {
        yc[0] = +Ro1;
        yc[1] = +Po1;
        yc[2] = +To1;
    }
    const int ph_o1 = bcor ? magrathea_find_phase(0, Po1.v, To1.v) : -1;
    const bool ok12 = ok11 && !(bcor && ph_o1 < 0);
    if (ok12) {
        if (bcor) {
            ng_o1 = T(-1);
            rs_o1 = eos_density(Po1.v, To1.v, ng_o1.v, ph_o1);
            h_o1 = aad::pow(Ro1, T(4)) * Po1 / (T(1000 * G) * (Mtot - mo1));
            me_o1 = aad::min(Mtot - Mfit, Mtot);
            for (int j = 0; j < 3; ++j) { yc_v[j] = yc[j].v; }
            integrate_layer(mo1.v, yc_v, h_o1.v, rs_o1.v, me_o1.v, Mtot.v, T(P_max), ode_tol, -1, 0, ph_o1, oo2_v, ctl_o2);
            for (int j = 0; j < 4; ++j) { oo2[j] = oo2_v[j]; }
            mo2 = +oo2[0];
            Ro2 = +oo2[1];
            Po2 = +oo2[2];
            To2 = +oo2[3];
        } else {
            mo2 = +mo1;
            Ro2 = +Ro1;
            Po2 = +Po1;
            To2 = +To1;
            for (int j = 0; j < 4; ++j) { ctl_o2[j] = ctl_o1[j]; }
        }
    }
    const bool ok13 = ok12 && !(bcor && !magrathea_finite(mo2.v));
    const bool bexo = ok13 && (mo2.v < T(0.999) * (Mtot.v - Mfit.v) && Po2.v > T(9E14));
    if (ok13) {
        if (bexo) {
            MlO = Mtot - mo2;
            Ro3 = aad::cbrt(aad::pow(Ro2, T(3)) - T(3) * (Mtot - mo2 - Mfit) / T(4 * pi));
            Po3 = (ctl_o2[2] * (MlO - Mfit) + Po2 * (Mfit - ctl_o2[1])) / (MlO - ctl_o2[1]);
            To3 = (ctl_o2[3] * (MlO - Mfit) + To2 * (Mfit - ctl_o2[1])) / (MlO - ctl_o2[1]);
        } else {
            Ro3 = +Ro2;
            Po3 = +Po2;
            To3 = +To2;
        }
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
        if (bexo) {
            adj(To3) = (ctl_o2[3] * (MlO - Mfit) + To2 * (Mfit - ctl_o2[1])) / (MlO - ctl_o2[1]);
            adj(Po3) = (ctl_o2[2] * (MlO - Mfit) + Po2 * (Mfit - ctl_o2[1])) / (MlO - ctl_o2[1]);
            adj(Ro3) = aad::cbrt(aad::pow(Ro2, T(3)) - T(3) * (Mtot - mo2 - Mfit) / T(4 * pi));
            adj(MlO) = Mtot - mo2;
        } else {
            adj(To3) = +To2;
            adj(Po3) = +Po2;
            adj(Ro3) = +Ro2;
        }
    } else {
        for (int k = 2; k >= 0; --k) { adj(F[k]) = T(NAN); }
    }
    if (ok12) {
        if (bcor) {
            adj(To2) = +oo2[3];
            adj(Po2) = +oo2[2];
            adj(Ro2) = +oo2[1];
            adj(mo2) = +oo2[0];
            integrate_layer_adj(mo1, yc, h_o1, rs_o1, me_o1, Mtot, T(P_max), ode_tol, -1, 0, ph_o1, oo2, ctl_o2);
            adj(me_o1) = aad::min(Mtot - Mfit, Mtot);
            adj(h_o1) = aad::pow(Ro1, T(4)) * Po1 / (T(1000 * G) * (Mtot - mo1));
            eos_density_adj(Po1, To1, ng_o1, ph_o1, rs_o1);
            adj(ng_o1) = T(-1);
        } else {
            adj(To2) = +To1;
            adj(Po2) = +Po1;
            adj(Ro2) = +Ro1;
            adj(mo2) = +mo1;
        }
    }
    if (bcor) {
        adj(yc[2]) = +To1;
        adj(yc[1]) = +Po1;
        adj(yc[0]) = +Ro1;
    }
    if (ok10) {
        adj(To1) = +oo1[3];
        adj(Po1) = +oo1[2];
        adj(Ro1) = +oo1[1];
        adj(mo1) = +oo1[0];
        integrate_layer_adj(mo0, yo, h_o0, rs_o0, me_o0, Mtot, T(P_max), ode_tol, -1, 1, ph_o0, oo1, ctl_o1);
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
        if (bexi) {
            adj(Ti3) = (ctl_i2[3] * (MlI - Mfit) + Ti2 * (Mfit - ctl_i2[1])) / (MlI - ctl_i2[1]);
            adj(Pi3) = Pi2 - (Mfit - MlI) * T(G) * MlI / (T(4 * pi) * aad::pow(rlI, T(4)));
            adj(Ri3) = Ri2 * aad::cbrt(Mfit / MlI);
            adj(rlI) = +Ri2;
            adj(MlI) = +mi2;
        } else {
            adj(Ti3) = +Ti2;
            adj(Pi3) = +Pi2;
            adj(Ri3) = +Ri2;
        }
    }
    if (ok6) {
        if (bman) {
            adj(Ti2) = +oi2[3];
            adj(Pi2) = +oi2[2];
            adj(Ri2) = +oi2[1];
            adj(mi2) = +oi2[0];
            integrate_layer_adj(mi1, ym, h_i1, rs_i1, me_i1, Mtot, P0, ode_tol, 1, 1, ph_i1, oi2, ctl_i2);
            adj(me_i1) = aad::min(Mfit, (Mc + Mm) * T(ME));
            adj(h_i1) = aad::pow(Ri1, T(4)) * Pi1 / (T(1000 * G) * mi1);
            eos_density_adj(Pi1, T1, ng_i1, ph_i1, rs_i1);
            adj(ng_i1) = T(-1);
        } else {
            adj(Ti2) = +Ti1;
            adj(Pi2) = +Pi1;
            adj(Ri2) = +Ri1;
            adj(mi2) = +mi1;
        }
    }
    if (bman) {
        adj(ym[2]) = +Ti1;
        adj(ym[1]) = +Pi1;
        adj(ym[0]) = +Ri1;
    }
    if (ok4) {
        adj(Ti1) = +oi1[3];
        adj(Pi1) = +oi1[2];
        adj(Ri1) = +oi1[1];
        adj(mi1) = +oi1[0];
        integrate_layer_adj(M1, yi, h_i0, rs_i0, me_i0, Mtot, P0, ode_tol, 1, 0, ph_i0, oi1, ctl_i1);
        adj(me_i0) = aad::min(Mfit, Mc * T(ME));
        adj(h_i0) = T(0.25) * M1;
        eos_density_adj(P1, T1, ng_i0, ph_i0, rs_i0);
        adj(ng_i0) = T(-1);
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
        eos_density_adj(Pcs, Tc, rho_g, ph_c, rho_s);
        adj(Pcs) = Pc_GPa * T(1E10);
        adj(Pc_GPa) = Pc / T(1E10);
        if (brg) {
            adj(rho_g) = T(mmol / V0) + P1 / T(1E13);
        } else {
            adj(rho_g) = +rho_c;
        }
    }
    if (ok2) {
        adj(P1) = Pc - T(2 * pi * G) * ((rho_c * r1) * (rho_c * r1)) / T(3.);
        adj(r1) = aad::cbrt(T(3) * M1 / (T(4 * pi) * rho_c));
        adj(M1) = aad::min(T(1E14), T(0.9) * Mc * T(ME));
    }
    if (ok1) {
        eos_density_adj(Pc, Tc, ng_c, ph_c, rho_c);
        adj(ng_c) = T(-1);
    }
    if (bfit) {
        adj(Mfit) = Mfit0 + T(2E-4) * Mtot;
    } else {
        adj(Mfit) = +Mfit0;
    }
    adj(Mfit0) = T(0.2) * Mtot;
    adj(Mtot) = (Mc + Mm) * T(ME);
    adj(Mm) = (T(1) - fc) * M;
    adj(Mc) = fc * M;
}
