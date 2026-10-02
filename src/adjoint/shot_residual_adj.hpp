// src/adjoint/shot_residual_adj.hpp — adjoint of src/forward/tierC/shot_residual.hpp::shot_residual (derived via
// derive-adjoint). Host only (AAD_HOST, registry profile = "host"): it calls integrate_layer_adj. Rp, Pc, Tc, M, fc and
// fm are differentiated; Tsurf, P0 and ode_tol are R7 and keep their position as plain T (integrate_layer_adj precedent
// for P_stop, ode_tol); F is an array of pure output slots (DESIGN §4), each assigned once at the end.
// The forward's early returns (F stays NaN) are a chain of recorded guards ok1 ... ok18, one per exit, each decided once
// on .v; every forward statement between two exits sits in a block guarded by the last passed guard, and the reverse
// sweep runs the same blocks in reverse order under the same guards. The optional layers (mantle and water inside-out,
// water, mantle and core outside-in) are recorded in bm/gm, bw/gw, bwo/gwo, bmo/gmo, bco/gco (b*: the layer is entered,
// g*: its phase exists and integrate_layer runs); the state after each layer is a join of value copies (+x) from that
// layer's outputs or from the previous state (s1, s2 inside-out; so1, so2, so3 outside-in), and the step ho likewise
// (ho1, ho2). The forward's const copies Mlast/rlast are the SSA locals xMl/xrl/xMo. Composite calls run on values in
// the forward sweep (value views *_v for integrate_layer's arrays) and their _adj at the mirrored position; the
// arguments that are expressions in the forward (the density guess S(-1), the first step, m_end, Pc_GPa * 1e10) are
// SSA locals because the callees take ad<T>& (integrate_layer_adj precedent for constants held in ad<T>: rg_* = T(-1),
// Po0 = P0, To0 = Tsurf). Not differentiated (R7): the phase ids, the core-phase table, the previous grid points from
// integrate_layer's ctl (Mpr*, Tpr*, Mn*, Pn*, Tn*), skipped (MAGRATHEA's int accumulator), and rho_surf (a value of
// the R7 constants P0, Tsurf, read only by the exit test).
#pragma once
#include <cmath>   // NAN
#include <aad/aad.hpp>
#include "src/forward/tierC/eos_dP.hpp"
#include "src/forward/tierC/eos_density.hpp"
#include "src/forward/tierC/integrate_layer.hpp"
#include "src/forward/tierC/magrathea_params.hpp"
#include "src/adjoint/eos_dP_adj.hpp"
#include "src/adjoint/eos_density_adj.hpp"
#include "src/adjoint/integrate_layer_adj.hpp"

template <class T>
AAD_HOST void shot_residual_adj(aad::ad<T>& Rp, aad::ad<T>& Pc, aad::ad<T>& Tc, aad::ad<T>& M, aad::ad<T>& fc,
                                aad::ad<T>& fm, T Tsurf, T P0, T ode_tol, aad::ad<T> (&F)[3]) {
    // TBR: pi R7 constexpr; G R7 constexpr; ME R7 constexpr; P_max R7 constexpr; mFe R7 constexpr; Mc (stmt 1) live; Mm (stmt 2) live; Mw (stmt 3) live; Mtot (stmt 4) live; ok1 recorded once from .v, live (R4); mantle_massless recorded once from .v, live (R4); water_massless recorded once from .v, live (R4); Mfit0 (stmt 5) live; b_cm recorded once from .v, live (R4); b_cm1 recorded once from .v, live (R4); b_w5 recorded once from .v, live (R4); b_mw recorded once from .v, live (R4); skipped R7 control integer recorded once from .v; Mfit1 (stmt 6, one per arm) live; ph_c R7 control integer recorded once; ok2 recorded once, live (R4); mmol R7 phase table; V0 R7 phase table; gamma0 R7 phase table; beta R7 phase table; gammainf R7 phase table; rg_c (stmt 7) live; rho_c (stmt 8) live; ok3 recorded once from .v, live (R4); b_rg recorded once from .v, live (R4); M1 (stmt 9) live; r1 (stmt 10) live; P1 (stmt 11) live; rho_g (stmt 12, one per arm) live; Pc_GPa (stmt 13) live; P_s (stmt 14) live; rho_s (stmt 15) live; Vc (stmt 16) live; gam (stmt 17) live; dTdV (stmt 18) live; dPs (stmt 19) live; dTdP (stmt 20) live; T1 (stmt 21) live; rho1 (stmt 22) live; ok4 recorded once from .v, live (R4); yi[j] (stmt 23) live; ph_i0 R7 control integer recorded once; ok5 recorded once, live (R4); rg_i0 (stmt 24) live; rs_i0 (stmt 25) live; h_i0 (stmt 26) live; me_i0 (stmt 27) live; yi_v R7 value view, forward sweep only; oc_v R7 value view, forward sweep only; oc[k] (stmt 28) live; cc[k] R7 values; ok6 recorded once from .v, live (R4); Mpr0 R7 value; Tpr0 R7 value; bm recorded once from .v, live (R4); ym[j] (stmt 29) live; ph_i1 R7 control integer recorded once; ok7 recorded once, live (R4); gm recorded once, live (R4); rg_i1 (stmt 30) live; rs_i1 (stmt 31) live; h_i1 (stmt 32) live; me_i1 (stmt 33) live; ym_v R7 value view, forward sweep only; om_v R7 value view, forward sweep only; om[k] (stmt 34) live; cm[k] R7 values; ok8 recorded once from .v, live (R4); s1[k] (stmt 35, one per arm) live; Mpr1 R7 value; Tpr1 R7 value; bw recorded once from .v, live (R4); yw[j] (stmt 36) live; ph_i2 R7 control integer recorded once; ok9 recorded once, live (R4); gw recorded once, live (R4); rg_i2 (stmt 37) live; rs_i2 (stmt 38) live; h_i2 (stmt 39) live; me_i2 (stmt 40) live; yw_v R7 value view, forward sweep only; ow_v R7 value view, forward sweep only; ow[k] (stmt 41) live; cw[k] R7 values; ok10 recorded once from .v, live (R4); s2[k] (stmt 42, one per arm) live; Mpr2 R7 value; Tpr2 R7 value; bxi recorded once from .v, live (R4); xMl (stmt 43) live on the bxi arm; xrl (stmt 44) live on the bxi arm; Ri_f (stmt 45, one per arm) live; Pi_f (stmt 46, one per arm) live; Ti_f (stmt 47, one per arm) live; lay_s R7 control integer recorded once; ph_s R7 control integer recorded once; ok11 recorded once, live (R4); rho_surf R7 value, forward sweep only; ok12 recorded once, live (R4); mo0 (stmt 48) live; Ro0 (stmt 49) live; Po0 (stmt 50) live; To0 (stmt 51) live; ho0 (stmt 52) live; bwo recorded once, live (R4); yow[j] (stmt 53) live; ph_o2 R7 control integer recorded once; ok13 recorded once, live (R4); gwo recorded once, live (R4); rg_o2 (stmt 54) live; rs_o2 (stmt 55) live; me_o2 (stmt 56) live; yow_v R7 value view, forward sweep only; oow_v R7 value view, forward sweep only; oow[k] (stmt 57) live; cow[k] R7 values; ok14 recorded once from .v, live (R4); dn1 recorded once from .v, live (R4); hu1 recorded once, live (R4); so1[k] (stmt 58, one per arm) live; ho1 (stmt 59, one per arm) live; Mn1 R7 value; Pn1 R7 value; Tn1 R7 value; bmo recorded once, live (R4); yom[j] (stmt 60) live; ph_o1 R7 control integer recorded once; ok15 recorded once, live (R4); gmo recorded once, live (R4); rg_o1 (stmt 61) live; rs_o1 (stmt 62) live; me_o1 (stmt 63) live; yom_v R7 value view, forward sweep only; oom_v R7 value view, forward sweep only; oom[k] (stmt 64) live; com[k] R7 values; ok16 recorded once from .v, live (R4); dn2 recorded once from .v, live (R4); hu2 recorded once, live (R4); so2[k] (stmt 65, one per arm) live; ho2 (stmt 66, one per arm) live; Mn2 R7 value; Pn2 R7 value; Tn2 R7 value; bco recorded once, live (R4); yoc[j] (stmt 67) live; ph_o0 R7 control integer recorded once; ok17 recorded once, live (R4); gco recorded once, live (R4); rg_o0 (stmt 68) live; rs_o0 (stmt 69) live; me_o0 (stmt 70) live; yoc_v R7 value view, forward sweep only; ooc_v R7 value view, forward sweep only; ooc[k] (stmt 71) live; coc[k] R7 values; ok18 recorded once from .v, live (R4); so3[k] (stmt 72, one per arm) live; Mn3 R7 value; Pn3 R7 value; Tn3 R7 value; bxo recorded once from .v, live (R4); xMo (stmt 73) live on the bxo arm; Ro_f (stmt 74, one per arm) live; Po_f (stmt 75, one per arm) live; To_f (stmt 76, one per arm) live
    // ARGS: Rp private; Pc private; Tc private; M private; fc private; fm private; F private
    // ---- forward sweep ----
    constexpr double pi = 3.14159265359;
    constexpr double G = 6.67384E-8;
    constexpr double ME = 5.9722E27;
    constexpr double P_max = 1E15;
    constexpr double mFe = 55.845;
    aad::ad<T> Mfit0, Mfit1;
    aad::ad<T> rg_c, rho_c;
    aad::ad<T> M1, r1, P1, rho_g, Pc_GPa, P_s, rho_s, Vc, gam, dTdV, dPs, dTdP, T1, rho1;
    aad::ad<T> yi[3];
    aad::ad<T> rg_i0, rs_i0, h_i0, me_i0;
    aad::ad<T> oc[4];
    T cc[4];
    aad::ad<T> ym[3];
    aad::ad<T> rg_i1, rs_i1, h_i1, me_i1;
    aad::ad<T> om[4];
    T cm[4];
    aad::ad<T> s1[4];
    aad::ad<T> yw[3];
    aad::ad<T> rg_i2, rs_i2, h_i2, me_i2;
    aad::ad<T> ow[4];
    T cw[4];
    aad::ad<T> s2[4];
    aad::ad<T> xMl, xrl, Ri_f, Pi_f, Ti_f;
    aad::ad<T> mo0, Ro0, Po0, To0, ho0;
    aad::ad<T> yow[3];
    aad::ad<T> rg_o2, rs_o2, me_o2;
    aad::ad<T> oow[4];
    T cow[4];
    aad::ad<T> so1[4];
    aad::ad<T> ho1;
    aad::ad<T> yom[3];
    aad::ad<T> rg_o1, rs_o1, me_o1;
    aad::ad<T> oom[4];
    T com[4];
    aad::ad<T> so2[4];
    aad::ad<T> ho2;
    aad::ad<T> yoc[3];
    aad::ad<T> rg_o0, rs_o0, me_o0;
    aad::ad<T> ooc[4];
    T coc[4];
    aad::ad<T> so3[4];
    aad::ad<T> xMo, Ro_f, Po_f, To_f;
    // layer masses (Earth masses) and fitting mass
    aad::ad<T> Mc = fc * M;
    aad::ad<T> Mm = fm * M;
    aad::ad<T> Mw = (T(1) - fc - fm) * M;
    aad::ad<T> Mtot = (Mc + Mm + Mw) * T(ME);
    const bool ok1 = !(Mc.v * T(ME) < T(1));
    const bool mantle_massless = (Mm.v * T(ME) < T(1));
    const bool water_massless = (Mw.v * T(ME) < T(1));
    if (ok1) {
        Mfit0 = T(0.2) * Mtot;
    }
    const bool b_cm = ok1 && (aad::abs(Mc.v * T(ME) - Mfit0.v) / Mtot.v < T(1E-4));
    const bool b_cm1 = (Mm.v * T(ME) > T(5E-4) * Mtot.v);
    const bool b_w5 = (Mw.v * T(ME) > T(5E-4) * Mtot.v);
    const bool b_mw = ok1 && !b_cm && (!(Mc.v * T(ME) > Mfit0.v) && aad::abs((Mc.v + Mm.v) * T(ME) - Mfit0.v) / Mtot.v < T(1E-4));
    const int skipped = (b_cm && !b_cm1 && b_w5) ? static_cast<int>(Mm.v) : 0;
    if (ok1) {
        if (b_cm) {
            if (b_cm1) {
                Mfit1 = Mfit0 + T(2E-4) * Mtot;
            } else if (b_w5) {
                Mfit1 = Mfit0 + (T(double(skipped)) * T(ME) + T(2E-4) * Mtot);
            } else {
                Mfit1 = +Mfit0;
            }
        } else if (b_mw) {
            if (b_w5) {
                Mfit1 = Mfit0 + T(2E-4) * Mtot;
            } else {
                Mfit1 = +Mfit0;
            }
        } else {
            Mfit1 = +Mfit0;
        }
    }
    // inside-out: centre and central ball
    const int ph_c = ok1 ? magrathea_find_phase(0, Pc.v, Tc.v) : -1;
    const bool ok2 = ok1 && ph_c >= 0;
    double mmol, V0, gamma0, beta, gammainf;
    switch (ph_c) {
    case 0: mmol = mFe; V0 = mFe / 8.43; gamma0 = 2.09; beta = 1.01; gammainf = 0.0500; break;
    case 1: mmol = mFe; V0 = 7.957; gamma0 = 2.033; beta = 1.168; gammainf = 0; break;
    default: mmol = NAN; V0 = NAN; gamma0 = NAN; beta = NAN; gammainf = NAN; break;
    }
    if (ok2) {
        rg_c = T(-1);
        rho_c = eos_density(Pc.v, Tc.v, rg_c.v, ph_c);
    }
    const bool ok3 = ok2 && magrathea_finite(rho_c.v);
    const bool b_rg = ok3 && (rho_c.v < T(0.01) || !magrathea_finite(rho_c.v));
    if (ok3) {
        M1 = aad::min(T(1E14), T(0.9) * Mc * T(ME));
        r1 = aad::cbrt(T(3) * M1 / (T(4 * pi) * rho_c));
        P1 = Pc - T(2 * pi * G) * ((rho_c * r1) * (rho_c * r1)) / T(3.);
        if (b_rg) {
            rho_g = T(mmol / V0) + P1 / T(1E13);
        } else {
            rho_g = +rho_c;
        }
        Pc_GPa = Pc / T(1E10);
        P_s = Pc_GPa * T(1E10);
        rho_s = eos_density(P_s.v, Tc.v, rho_g.v, ph_c);
        Vc = T(mmol) / rho_s;
        gam = T(gammainf) + T(gamma0 - gammainf) * aad::pow(Vc / T(V0), T(beta));
        dTdV = -gam * Tc / Vc;
        dPs = eos_dP(rho_s.v, Tc.v, ph_c, 0);
        dTdP = -Vc * dTdV / (rho_s * dPs);
        T1 = Tc + dTdP * (P1 / T(1E10) - Pc / T(1E10));
        rho1 = eos_density(P1.v, T1.v, rho_s.v, ph_c);
    }
    const bool ok4 = ok3 && magrathea_finite(rho1.v) && magrathea_finite(T1.v);
    // inside-out: core
    if (ok4) {
        yi[0] = +r1;
        yi[1] = +P1;
        yi[2] = +T1;
    }
    const int ph_i0 = ok4 ? magrathea_find_phase(0, P1.v, T1.v) : -1;
    const bool ok5 = ok4 && ph_i0 >= 0;
    if (ok5) {
        rg_i0 = T(-1);
        rs_i0 = eos_density(P1.v, T1.v, rg_i0.v, ph_i0);
        h_i0 = T(0.25) * M1;
        me_i0 = aad::min(Mfit1, Mc * T(ME));
        const T yi_v[3] = {yi[0].v, yi[1].v, yi[2].v};
        T oc_v[4];
        integrate_layer(M1.v, yi_v, h_i0.v, rs_i0.v, me_i0.v, Mtot.v, P0, ode_tol, 1, 0, ph_i0, oc_v, cc);
        for (int k = 0; k < 4; ++k) { oc[k] = oc_v[k]; }
    }
    const bool ok6 = ok5 && magrathea_finite(oc[0].v);
    const T Mpr0 = ok5 ? cc[1] : T(NAN);
    const T Tpr0 = ok5 ? cc[3] : T(NAN);
    // inside-out: mantle
    const bool bm = ok6 && !(oc[0].v > T(1 - 1E-15) * Mfit1.v || oc[2].v <= P0) && !mantle_massless;
    if (bm) {
        ym[0] = +oc[1];
        ym[1] = +oc[2];
        ym[2] = +oc[3];
    }
    const int ph_i1 = bm ? magrathea_find_phase(1, oc[2].v, oc[3].v) : -1;
    const bool ok7 = ok6 && !(bm && ph_i1 < 0);
    const bool gm = bm && ok7;
    if (gm) {
        rg_i1 = T(-1);
        rs_i1 = eos_density(oc[2].v, T1.v, rg_i1.v, ph_i1);
        h_i1 = aad::pow(oc[1], T(4)) * oc[2] / (T(1000 * G) * oc[0]);
        me_i1 = aad::min(Mfit1, (Mc + Mm) * T(ME));
        const T ym_v[3] = {ym[0].v, ym[1].v, ym[2].v};
        T om_v[4];
        integrate_layer(oc[0].v, ym_v, h_i1.v, rs_i1.v, me_i1.v, Mtot.v, P0, ode_tol, 1, 1, ph_i1, om_v, cm);
        for (int k = 0; k < 4; ++k) { om[k] = om_v[k]; }
    }
    const bool ok8 = ok7 && !(gm && !magrathea_finite(om[0].v));
    if (ok8) {
        if (gm) {
            for (int k = 0; k < 4; ++k) { s1[k] = +om[k]; }
        } else {
            for (int k = 0; k < 4; ++k) { s1[k] = +oc[k]; }
        }
    }
    const T Mpr1 = gm ? cm[1] : Mpr0;
    const T Tpr1 = gm ? cm[3] : Tpr0;
    // inside-out: water
    const bool bw = ok8 && !(s1[0].v > T(1 - 1E-15) * Mfit1.v || s1[2].v <= P0) && !water_massless;
    if (bw) {
        yw[0] = +s1[1];
        yw[1] = +s1[2];
        yw[2] = +s1[3];
    }
    const int ph_i2 = bw ? magrathea_find_phase(2, s1[2].v, s1[3].v) : -1;
    const bool ok9 = ok8 && !(bw && ph_i2 < 0);
    const bool gw = bw && ok9;
    if (gw) {
        rg_i2 = T(-1);
        rs_i2 = eos_density(s1[2].v, T1.v, rg_i2.v, ph_i2);
        h_i2 = aad::pow(s1[1], T(4)) * s1[2] / (T(1000 * G) * s1[0]);
        me_i2 = aad::min(Mfit1, (Mc + Mm + Mw) * T(ME));
        const T yw_v[3] = {yw[0].v, yw[1].v, yw[2].v};
        T ow_v[4];
        integrate_layer(s1[0].v, yw_v, h_i2.v, rs_i2.v, me_i2.v, Mtot.v, P0, ode_tol, 1, 2, ph_i2, ow_v, cw);
        for (int k = 0; k < 4; ++k) { ow[k] = ow_v[k]; }
    }
    const bool ok10 = ok9 && !(gw && !magrathea_finite(ow[0].v));
    if (ok10) {
        if (gw) {
            for (int k = 0; k < 4; ++k) { s2[k] = +ow[k]; }
        } else {
            for (int k = 0; k < 4; ++k) { s2[k] = +s1[k]; }
        }
    }
    const T Mpr2 = gw ? cw[1] : Mpr1;
    const T Tpr2 = gw ? cw[3] : Tpr1;
    // inside-out: pressure reached P0 before the fitting mass
    const bool bxi = ok10 && s2[0].v < T(0.999) * Mfit1.v && s2[2].v <= P0;
    if (ok10) {
        if (bxi) {
            xMl = +s2[0];
            xrl = +s2[1];
            Ri_f = s2[1] * aad::cbrt(Mfit1 / xMl);
            Pi_f = s2[2] - (Mfit1 - xMl) * T(G) * xMl / (T(4 * pi) * aad::pow(xrl, T(4)));
            Ti_f = (Tpr2 * (xMl - Mfit1) + s2[3] * (Mfit1 - Mpr2)) / (xMl - Mpr2);
        } else {
            Ri_f = +s2[1];
            Pi_f = +s2[2];
            Ti_f = +s2[3];
        }
    }
    // outside-in: surface
    const int lay_s = water_massless ? (mantle_massless ? 0 : 1) : 2;
    const int ph_s = ok10 ? magrathea_find_phase(lay_s, P0, Tsurf) : -1;
    const bool ok11 = ok10 && ph_s >= 0;
    const T rho_surf = ok11 ? eos_density(P0, Tsurf, T(-1), ph_s) : T(NAN);
    const bool ok12 = ok11 && magrathea_finite(rho_surf);
    if (ok12) {
        mo0 = Mtot - Mtot;
        Ro0 = +Rp;
        Po0 = P0;
        To0 = Tsurf;
        ho0 = P0 * aad::pow(Rp, T(4)) / (T(1000 * G) * Mtot);
    }
    // outside-in: water
    const bool bwo = ok12 && !water_massless;
    if (bwo) {
        yow[0] = +Ro0;
        yow[1] = +Po0;
        yow[2] = +To0;
    }
    const int ph_o2 = bwo ? magrathea_find_phase(2, Po0.v, To0.v) : -1;
    const bool ok13 = ok12 && !(bwo && ph_o2 < 0);
    const bool gwo = bwo && ok13;
    if (gwo) {
        rg_o2 = T(-1);
        rs_o2 = eos_density(Po0.v, To0.v, rg_o2.v, ph_o2);
        me_o2 = aad::min(Mtot - Mfit1, Mw * T(ME));
        const T yow_v[3] = {yow[0].v, yow[1].v, yow[2].v};
        T oow_v[4];
        integrate_layer(mo0.v, yow_v, ho0.v, rs_o2.v, me_o2.v, Mtot.v, T(P_max), ode_tol, -1, 2, ph_o2, oow_v, cow);
        for (int k = 0; k < 4; ++k) { oow[k] = oow_v[k]; }
    }
    const bool ok14 = ok13 && !(gwo && !magrathea_finite(oow[0].v));
    const bool dn1 = ok14 && gwo && (oow[0].v > T(1 - 1E-15) * (Mtot.v - Mfit1.v) || oow[2].v >= T(P_max));
    const bool hu1 = ok14 && gwo && !dn1;
    if (ok14) {
        if (gwo) {
            for (int k = 0; k < 4; ++k) { so1[k] = +oow[k]; }
        } else {
            so1[0] = +mo0;
            so1[1] = +Ro0;
            so1[2] = +Po0;
            so1[3] = +To0;
        }
        if (hu1) {
            ho1 = aad::pow(so1[1], T(4)) * so1[2] / (T(1000 * G) * (Mtot - so1[0]));
        } else {
            ho1 = +ho0;
        }
    }
    const T Mn1 = gwo ? cow[1] : T(0);
    const T Pn1 = gwo ? cow[2] : T(0);
    const T Tn1 = gwo ? cow[3] : T(0);
    // outside-in: mantle
    const bool bmo = ok14 && !dn1 && !mantle_massless;
    if (bmo) {
        yom[0] = +so1[1];
        yom[1] = +so1[2];
        yom[2] = +so1[3];
    }
    const int ph_o1 = bmo ? magrathea_find_phase(1, so1[2].v, so1[3].v) : -1;
    const bool ok15 = ok14 && !(bmo && ph_o1 < 0);
    const bool gmo = bmo && ok15;
    if (gmo) {
        rg_o1 = T(-1);
        rs_o1 = eos_density(so1[2].v, so1[3].v, rg_o1.v, ph_o1);
        me_o1 = aad::min(Mtot - Mfit1, (Mm + Mw) * T(ME));
        const T yom_v[3] = {yom[0].v, yom[1].v, yom[2].v};
        T oom_v[4];
        integrate_layer(so1[0].v, yom_v, ho1.v, rs_o1.v, me_o1.v, Mtot.v, T(P_max), ode_tol, -1, 1, ph_o1, oom_v, com);
        for (int k = 0; k < 4; ++k) { oom[k] = oom_v[k]; }
    }
    const bool ok16 = ok15 && !(gmo && !magrathea_finite(oom[0].v));
    const bool dn2 = ok16 && (gmo ? (oom[0].v > T(1 - 1E-15) * (Mtot.v - Mfit1.v) || oom[2].v >= T(P_max)) : dn1);
    const bool hu2 = ok16 && gmo && !dn2;
    if (ok16) {
        if (gmo) {
            for (int k = 0; k < 4; ++k) { so2[k] = +oom[k]; }
        } else {
            for (int k = 0; k < 4; ++k) { so2[k] = +so1[k]; }
        }
        if (hu2) {
            ho2 = aad::pow(so2[1], T(4)) * so2[2] / (T(1000 * G) * (Mtot - so2[0]));
        } else {
            ho2 = +ho1;
        }
    }
    const T Mn2 = gmo ? com[1] : Mn1;
    const T Pn2 = gmo ? com[2] : Pn1;
    const T Tn2 = gmo ? com[3] : Tn1;
    // outside-in: core
    const bool bco = ok16 && !dn2;
    if (bco) {
        yoc[0] = +so2[1];
        yoc[1] = +so2[2];
        yoc[2] = +so2[3];
    }
    const int ph_o0 = bco ? magrathea_find_phase(0, so2[2].v, so2[3].v) : -1;
    const bool ok17 = ok16 && !(bco && ph_o0 < 0);
    const bool gco = bco && ok17;
    if (gco) {
        rg_o0 = T(-1);
        rs_o0 = eos_density(so2[2].v, so2[3].v, rg_o0.v, ph_o0);
        me_o0 = aad::min(Mtot - Mfit1, Mtot);
        const T yoc_v[3] = {yoc[0].v, yoc[1].v, yoc[2].v};
        T ooc_v[4];
        integrate_layer(so2[0].v, yoc_v, ho2.v, rs_o0.v, me_o0.v, Mtot.v, T(P_max), ode_tol, -1, 0, ph_o0, ooc_v, coc);
        for (int k = 0; k < 4; ++k) { ooc[k] = ooc_v[k]; }
    }
    const bool ok18 = ok17 && !(gco && !magrathea_finite(ooc[0].v));
    if (ok18) {
        if (gco) {
            for (int k = 0; k < 4; ++k) { so3[k] = +ooc[k]; }
        } else {
            for (int k = 0; k < 4; ++k) { so3[k] = +so2[k]; }
        }
    }
    const T Mn3 = gco ? coc[1] : Mn2;
    const T Pn3 = gco ? coc[2] : Pn2;
    const T Tn3 = gco ? coc[3] : Tn2;
    // outside-in: radius reached 0 before the fitting mass; the residual
    const bool bxo = ok18 && so3[0].v < T(0.999) * (Mtot.v - Mfit1.v) && so3[2].v > T(9E14);
    if (ok18) {
        if (bxo) {
            xMo = Mtot - so3[0];
            Ro_f = aad::cbrt(aad::pow(so3[1], T(3)) - T(3) * (Mtot - so3[0] - Mfit1) / T(4 * pi));
            Po_f = (Pn3 * (xMo - Mfit1) + so3[2] * (Mfit1 - Mn3)) / (xMo - Mn3);
            To_f = (Tn3 * (xMo - Mfit1) + so3[3] * (Mfit1 - Mn3)) / (xMo - Mn3);
        } else {
            Ro_f = +so3[1];
            Po_f = +so3[2];
            To_f = +so3[3];
        }
        F[0] = (Ri_f - Ro_f) / (Ri_f + Ro_f);
        F[1] = (Pi_f - Po_f) / (Pi_f + Po_f);
        F[2] = (Ti_f - To_f) / (Ti_f + To_f);
    } else {
        F[0] = T(NAN);
        F[1] = T(NAN);
        F[2] = T(NAN);
    }
    // ---- reverse sweep ----
    if (ok18) {
        adj(F[2]) = (Ti_f - To_f) / (Ti_f + To_f);
        adj(F[1]) = (Pi_f - Po_f) / (Pi_f + Po_f);
        adj(F[0]) = (Ri_f - Ro_f) / (Ri_f + Ro_f);
        if (bxo) {
            adj(To_f) = (Tn3 * (xMo - Mfit1) + so3[3] * (Mfit1 - Mn3)) / (xMo - Mn3);
            adj(Po_f) = (Pn3 * (xMo - Mfit1) + so3[2] * (Mfit1 - Mn3)) / (xMo - Mn3);
            adj(Ro_f) = aad::cbrt(aad::pow(so3[1], T(3)) - T(3) * (Mtot - so3[0] - Mfit1) / T(4 * pi));
            adj(xMo) = Mtot - so3[0];
        } else {
            adj(To_f) = +so3[3];
            adj(Po_f) = +so3[2];
            adj(Ro_f) = +so3[1];
        }
    } else {
        adj(F[2]) = T(NAN);
        adj(F[1]) = T(NAN);
        adj(F[0]) = T(NAN);
    }
    if (ok18) {
        if (gco) {
            for (int k = 3; k >= 0; --k) { adj(so3[k]) = +ooc[k]; }
        } else {
            for (int k = 3; k >= 0; --k) { adj(so3[k]) = +so2[k]; }
        }
    }
    if (gco) {
        integrate_layer_adj(so2[0], yoc, ho2, rs_o0, me_o0, Mtot, T(P_max), ode_tol, -1, 0, ph_o0, ooc, coc);
        adj(me_o0) = aad::min(Mtot - Mfit1, Mtot);
        eos_density_adj(so2[2], so2[3], rg_o0, ph_o0, rs_o0);
        adj(rg_o0) = T(-1);
    }
    if (bco) {
        adj(yoc[2]) = +so2[3];
        adj(yoc[1]) = +so2[2];
        adj(yoc[0]) = +so2[1];
    }
    if (ok16) {
        if (hu2) {
            adj(ho2) = aad::pow(so2[1], T(4)) * so2[2] / (T(1000 * G) * (Mtot - so2[0]));
        } else {
            adj(ho2) = +ho1;
        }
        if (gmo) {
            for (int k = 3; k >= 0; --k) { adj(so2[k]) = +oom[k]; }
        } else {
            for (int k = 3; k >= 0; --k) { adj(so2[k]) = +so1[k]; }
        }
    }
    if (gmo) {
        integrate_layer_adj(so1[0], yom, ho1, rs_o1, me_o1, Mtot, T(P_max), ode_tol, -1, 1, ph_o1, oom, com);
        adj(me_o1) = aad::min(Mtot - Mfit1, (Mm + Mw) * T(ME));
        eos_density_adj(so1[2], so1[3], rg_o1, ph_o1, rs_o1);
        adj(rg_o1) = T(-1);
    }
    if (bmo) {
        adj(yom[2]) = +so1[3];
        adj(yom[1]) = +so1[2];
        adj(yom[0]) = +so1[1];
    }
    if (ok14) {
        if (hu1) {
            adj(ho1) = aad::pow(so1[1], T(4)) * so1[2] / (T(1000 * G) * (Mtot - so1[0]));
        } else {
            adj(ho1) = +ho0;
        }
        if (gwo) {
            for (int k = 3; k >= 0; --k) { adj(so1[k]) = +oow[k]; }
        } else {
            adj(so1[3]) = +To0;
            adj(so1[2]) = +Po0;
            adj(so1[1]) = +Ro0;
            adj(so1[0]) = +mo0;
        }
    }
    if (gwo) {
        integrate_layer_adj(mo0, yow, ho0, rs_o2, me_o2, Mtot, T(P_max), ode_tol, -1, 2, ph_o2, oow, cow);
        adj(me_o2) = aad::min(Mtot - Mfit1, Mw * T(ME));
        eos_density_adj(Po0, To0, rg_o2, ph_o2, rs_o2);
        adj(rg_o2) = T(-1);
    }
    if (bwo) {
        adj(yow[2]) = +To0;
        adj(yow[1]) = +Po0;
        adj(yow[0]) = +Ro0;
    }
    if (ok12) {
        adj(ho0) = P0 * aad::pow(Rp, T(4)) / (T(1000 * G) * Mtot);
        adj(To0) = Tsurf;
        adj(Po0) = P0;
        adj(Ro0) = +Rp;
        adj(mo0) = Mtot - Mtot;
    }
    if (ok10) {
        if (bxi) {
            adj(Ti_f) = (Tpr2 * (xMl - Mfit1) + s2[3] * (Mfit1 - Mpr2)) / (xMl - Mpr2);
            adj(Pi_f) = s2[2] - (Mfit1 - xMl) * T(G) * xMl / (T(4 * pi) * aad::pow(xrl, T(4)));
            adj(Ri_f) = s2[1] * aad::cbrt(Mfit1 / xMl);
            adj(xrl) = +s2[1];
            adj(xMl) = +s2[0];
        } else {
            adj(Ti_f) = +s2[3];
            adj(Pi_f) = +s2[2];
            adj(Ri_f) = +s2[1];
        }
    }
    if (ok10) {
        if (gw) {
            for (int k = 3; k >= 0; --k) { adj(s2[k]) = +ow[k]; }
        } else {
            for (int k = 3; k >= 0; --k) { adj(s2[k]) = +s1[k]; }
        }
    }
    if (gw) {
        integrate_layer_adj(s1[0], yw, h_i2, rs_i2, me_i2, Mtot, P0, ode_tol, 1, 2, ph_i2, ow, cw);
        adj(me_i2) = aad::min(Mfit1, (Mc + Mm + Mw) * T(ME));
        adj(h_i2) = aad::pow(s1[1], T(4)) * s1[2] / (T(1000 * G) * s1[0]);
        eos_density_adj(s1[2], T1, rg_i2, ph_i2, rs_i2);
        adj(rg_i2) = T(-1);
    }
    if (bw) {
        adj(yw[2]) = +s1[3];
        adj(yw[1]) = +s1[2];
        adj(yw[0]) = +s1[1];
    }
    if (ok8) {
        if (gm) {
            for (int k = 3; k >= 0; --k) { adj(s1[k]) = +om[k]; }
        } else {
            for (int k = 3; k >= 0; --k) { adj(s1[k]) = +oc[k]; }
        }
    }
    if (gm) {
        integrate_layer_adj(oc[0], ym, h_i1, rs_i1, me_i1, Mtot, P0, ode_tol, 1, 1, ph_i1, om, cm);
        adj(me_i1) = aad::min(Mfit1, (Mc + Mm) * T(ME));
        adj(h_i1) = aad::pow(oc[1], T(4)) * oc[2] / (T(1000 * G) * oc[0]);
        eos_density_adj(oc[2], T1, rg_i1, ph_i1, rs_i1);
        adj(rg_i1) = T(-1);
    }
    if (bm) {
        adj(ym[2]) = +oc[3];
        adj(ym[1]) = +oc[2];
        adj(ym[0]) = +oc[1];
    }
    if (ok5) {
        integrate_layer_adj(M1, yi, h_i0, rs_i0, me_i0, Mtot, P0, ode_tol, 1, 0, ph_i0, oc, cc);
        adj(me_i0) = aad::min(Mfit1, Mc * T(ME));
        adj(h_i0) = T(0.25) * M1;
        eos_density_adj(P1, T1, rg_i0, ph_i0, rs_i0);
        adj(rg_i0) = T(-1);
    }
    if (ok4) {
        adj(yi[2]) = +T1;
        adj(yi[1]) = +P1;
        adj(yi[0]) = +r1;
    }
    if (ok3) {
        eos_density_adj(P1, T1, rho_s, ph_c, rho1);
        adj(T1) = Tc + dTdP * (P1 / T(1E10) - Pc / T(1E10));
        adj(dTdP) = -Vc * dTdV / (rho_s * dPs);
        eos_dP_adj(rho_s, Tc, ph_c, 0, dPs);
        adj(dTdV) = -gam * Tc / Vc;
        adj(gam) = T(gammainf) + T(gamma0 - gammainf) * aad::pow(Vc / T(V0), T(beta));
        adj(Vc) = T(mmol) / rho_s;
        eos_density_adj(P_s, Tc, rho_g, ph_c, rho_s);
        adj(P_s) = Pc_GPa * T(1E10);
        adj(Pc_GPa) = Pc / T(1E10);
        if (b_rg) {
            adj(rho_g) = T(mmol / V0) + P1 / T(1E13);
        } else {
            adj(rho_g) = +rho_c;
        }
        adj(P1) = Pc - T(2 * pi * G) * ((rho_c * r1) * (rho_c * r1)) / T(3.);
        adj(r1) = aad::cbrt(T(3) * M1 / (T(4 * pi) * rho_c));
        adj(M1) = aad::min(T(1E14), T(0.9) * Mc * T(ME));
    }
    if (ok2) {
        eos_density_adj(Pc, Tc, rg_c, ph_c, rho_c);
        adj(rg_c) = T(-1);
    }
    if (ok1) {
        if (b_cm) {
            if (b_cm1) {
                adj(Mfit1) = Mfit0 + T(2E-4) * Mtot;
            } else if (b_w5) {
                adj(Mfit1) = Mfit0 + (T(double(skipped)) * T(ME) + T(2E-4) * Mtot);
            } else {
                adj(Mfit1) = +Mfit0;
            }
        } else if (b_mw) {
            if (b_w5) {
                adj(Mfit1) = Mfit0 + T(2E-4) * Mtot;
            } else {
                adj(Mfit1) = +Mfit0;
            }
        } else {
            adj(Mfit1) = +Mfit0;
        }
    }
    if (ok1) {
        adj(Mfit0) = T(0.2) * Mtot;
    }
    adj(Mtot) = (Mc + Mm + Mw) * T(ME);
    adj(Mw) = (T(1) - fc - fm) * M;
    adj(Mm) = fm * M;
    adj(Mc) = fc * M;
}
