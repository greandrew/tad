// src/adjoint/eos_dP_fd_adj.hpp — adjoint of src/forward/tierC/eos_dP_fd.hpp::eos_dP_fd (derived via derive-adjoint).
// The forward's temperature parameter `T` is named `Temp` here: `T` is the adjoint's scalar template parameter.
// Not differentiated (R7): phase, wrt, the constexpr constants eps, h_rho, h_T, the step h (a constant selected by
// wrt), and the quantities that only feed the predicates b2/b3: error, f3, f5, dy_opt, trunc_opt, round_opt,
// error_opt (plain T from .v, forward sweep only, as debye3_adj's q). The forward's repeated `wrt == 0` tests (x, h,
// both evaluation blocks) all read the one recorded b1 (R4). The nested second-pass predicate is recorded once after
// the b2 arm as `const bool b3 = b2 && (...)`: it reads error_opt (declared ahead of the arm, assigned once in it) and
// r_opt only when b2 holds, so b3 is exactly the forward's "b2 and keep r_opt". The forward's `result = r_0; ...
// result = r_opt;` is the single assignment of out, selected by b3 after the arm (R1). Composite: each eos_press
// argument expression is an SSA local (zm1 .. zph, zm1_opt .. zph_opt), eos_press is called on values in the forward
// sweep and eos_press_adj at the mirrored position. Arm-assigned locals are declared ahead of their branch.
// Value copies (R8): P is read through the local Pl = +P and the input that is not differentiated against through y
// (+Temp when b1, +rho otherwise), as the forward reads the wrt input through x. Each caller argument then receives
// exactly one accumulation (the mirror of its copy) instead of the 8 or 16 cancelling ~ybar/h contributions of the
// difference quotients, so a second call onto a nonzero caller adjoint doubles it exactly (§9 V3).
#pragma once
#include <aad/aad.hpp>
#include "src/forward/tierC/eos_press.hpp"
#include "src/adjoint/eos_press_adj.hpp"

template <class T>
AAD_HD void eos_dP_fd_adj(aad::ad<T>& rho, aad::ad<T>& Temp, aad::ad<T>& P, int phase, int wrt, aad::ad<T>& out) {
    // TBR: Pl (stmt 1) live; b1 (stmt 2) recorded once from wrt, live (R4); x (stmt 3) live; y (stmt 4) live; h (stmt 5) plain-T R7 constant; zm1 (stmt 6) live; pm1 (stmt 7) live; fm1 (stmt 8) live; zp1 (stmt 9) live; pp1 (stmt 10) live; fp1 (stmt 11) live; zmh (stmt 12) live; pmh (stmt 13) live; fmh (stmt 14) live; zph (stmt 15) live; pph (stmt 16) live; fph (stmt 17) live; r3 (stmt 18) live; r5 (stmt 19) live; e3 (stmt 20) live; e5 (stmt 21) live; dy (stmt 22) live; r_0 (stmt 23) live; trunc (stmt 24) live; round (stmt 25) live; error (stmt 26) plain-T R7, forward sweep only; b2 (stmt 27) recorded once from round.v, trunc.v, live (R4); h_opt (stmt 28) live; zm1_opt (stmt 29) live; pm1_opt (stmt 30) live; gm1 (stmt 31) live; zp1_opt (stmt 32) live; pp1_opt (stmt 33) live; gp1 (stmt 34) live; zmh_opt (stmt 35) live; pmh_opt (stmt 36) live; gmh (stmt 37) live; zph_opt (stmt 38) live; pph_opt (stmt 39) live; gph (stmt 40) live; q3 (stmt 41) live; q5 (stmt 42) live; f3 (stmt 43) plain-T R7, forward sweep only; f5 (stmt 44) plain-T R7, forward sweep only; dy_opt (stmt 45) plain-T R7, forward sweep only; r_opt (stmt 46) live; trunc_opt (stmt 47) plain-T R7, forward sweep only; round_opt (stmt 48) plain-T R7, forward sweep only; error_opt (stmt 49) plain-T R7, forward sweep only; b3 (stmt 50) recorded once from b2, error_opt, error, r_opt.v, r_0.v, live (R4)
    // ARGS: rho private; Temp private; P private
    // ---- forward sweep ----
    aad::ad<T> Pl = +P;
    constexpr double eps = 2.2204460492503131e-16;
    constexpr double h_rho = 1E-4;
    constexpr double h_T = 1E-2;
    const bool b1 = (wrt == 0);
    aad::ad<T> x;
    aad::ad<T> y;
    if (b1) { x = +rho; y = +Temp; } else { x = +Temp; y = +rho; }
    const T h = b1 ? T(h_rho) : T(h_T);
    aad::ad<T> zm1;
    aad::ad<T> pm1;
    aad::ad<T> fm1;
    aad::ad<T> zp1;
    aad::ad<T> pp1;
    aad::ad<T> fp1;
    aad::ad<T> zmh;
    aad::ad<T> pmh;
    aad::ad<T> fmh;
    aad::ad<T> zph;
    aad::ad<T> pph;
    aad::ad<T> fph;
    if (b1) {
        zm1 = x - h;
        pm1 = eos_press(zm1.v, y.v, phase);
        fm1 = pm1 - Pl;
        zp1 = x + h;
        pp1 = eos_press(zp1.v, y.v, phase);
        fp1 = pp1 - Pl;
        zmh = x - h / T(2);
        pmh = eos_press(zmh.v, y.v, phase);
        fmh = pmh - Pl;
        zph = x + h / T(2);
        pph = eos_press(zph.v, y.v, phase);
        fph = pph - Pl;
    } else {
        zm1 = x - h;
        pm1 = eos_press(y.v, zm1.v, phase);
        fm1 = pm1 - Pl;
        zp1 = x + h;
        pp1 = eos_press(y.v, zp1.v, phase);
        fp1 = pp1 - Pl;
        zmh = x - h / T(2);
        pmh = eos_press(y.v, zmh.v, phase);
        fmh = pmh - Pl;
        zph = x + h / T(2);
        pph = eos_press(y.v, zph.v, phase);
        fph = pph - Pl;
    }
    aad::ad<T> r3 = T(0.5) * (fp1 - fm1);
    aad::ad<T> r5 = T(4.0 / 3.0) * (fph - fmh) - T(1.0 / 3.0) * r3;
    aad::ad<T> e3 = (aad::abs(fp1) + aad::abs(fm1)) * T(eps);
    aad::ad<T> e5 = T(2.0) * (aad::abs(fph) + aad::abs(fmh)) * T(eps) + e3;
    aad::ad<T> dy = aad::max(aad::abs(r5 / h), aad::abs(r3 / h)) * (aad::abs(x) / h) * T(eps);
    aad::ad<T> r_0 = r5 / h;
    aad::ad<T> trunc = aad::abs((r5 - r3) / h);
    aad::ad<T> round = aad::abs(e5 / h) + dy;
    const T error = round.v + trunc.v;
    const bool b2 = (round.v < trunc.v && (round.v > T(0) && trunc.v > T(0)));
    aad::ad<T> h_opt;
    aad::ad<T> zm1_opt;
    aad::ad<T> pm1_opt;
    aad::ad<T> gm1;
    aad::ad<T> zp1_opt;
    aad::ad<T> pp1_opt;
    aad::ad<T> gp1;
    aad::ad<T> zmh_opt;
    aad::ad<T> pmh_opt;
    aad::ad<T> gmh;
    aad::ad<T> zph_opt;
    aad::ad<T> pph_opt;
    aad::ad<T> gph;
    aad::ad<T> q3;
    aad::ad<T> q5;
    aad::ad<T> r_opt;
    T error_opt;
    if (b2) {
        h_opt = h * aad::pow(round / (T(2.0) * trunc), T(1.0 / 3.0));
        if (b1) {
            zm1_opt = x - h_opt;
            pm1_opt = eos_press(zm1_opt.v, y.v, phase);
            gm1 = pm1_opt - Pl;
            zp1_opt = x + h_opt;
            pp1_opt = eos_press(zp1_opt.v, y.v, phase);
            gp1 = pp1_opt - Pl;
            zmh_opt = x - h_opt / T(2);
            pmh_opt = eos_press(zmh_opt.v, y.v, phase);
            gmh = pmh_opt - Pl;
            zph_opt = x + h_opt / T(2);
            pph_opt = eos_press(zph_opt.v, y.v, phase);
            gph = pph_opt - Pl;
        } else {
            zm1_opt = x - h_opt;
            pm1_opt = eos_press(y.v, zm1_opt.v, phase);
            gm1 = pm1_opt - Pl;
            zp1_opt = x + h_opt;
            pp1_opt = eos_press(y.v, zp1_opt.v, phase);
            gp1 = pp1_opt - Pl;
            zmh_opt = x - h_opt / T(2);
            pmh_opt = eos_press(y.v, zmh_opt.v, phase);
            gmh = pmh_opt - Pl;
            zph_opt = x + h_opt / T(2);
            pph_opt = eos_press(y.v, zph_opt.v, phase);
            gph = pph_opt - Pl;
        }
        q3 = T(0.5) * (gp1 - gm1);
        q5 = T(4.0 / 3.0) * (gph - gmh) - T(1.0 / 3.0) * q3;
        const T f3 = (aad::abs(gp1.v) + aad::abs(gm1.v)) * T(eps);
        const T f5 = T(2.0) * (aad::abs(gph.v) + aad::abs(gmh.v)) * T(eps) + f3;
        const T dy_opt = aad::max(aad::abs(q5.v / h_opt.v), aad::abs(q3.v / h_opt.v)) * (aad::abs(x.v) / h_opt.v) * T(eps);
        r_opt = q5 / h_opt;
        const T trunc_opt = aad::abs((q5.v - q3.v) / h_opt.v);
        const T round_opt = aad::abs(f5 / h_opt.v) + dy_opt;
        error_opt = round_opt + trunc_opt;
    }
    const bool b3 = b2 && (error_opt < error && aad::abs(r_opt.v - r_0.v) < T(4.0) * error);
    if (b3) { out = +r_opt; } else { out = +r_0; }
    // ---- reverse sweep ----
    if (b3) { adj(out) = +r_opt; } else { adj(out) = +r_0; }
    if (b2) {
        adj(r_opt) = q5 / h_opt;
        adj(q5) = T(4.0 / 3.0) * (gph - gmh) - T(1.0 / 3.0) * q3;
        adj(q3) = T(0.5) * (gp1 - gm1);
        if (b1) {
            adj(gph) = pph_opt - Pl;
            eos_press_adj(zph_opt, y, phase, pph_opt);
            adj(zph_opt) = x + h_opt / T(2);
            adj(gmh) = pmh_opt - Pl;
            eos_press_adj(zmh_opt, y, phase, pmh_opt);
            adj(zmh_opt) = x - h_opt / T(2);
            adj(gp1) = pp1_opt - Pl;
            eos_press_adj(zp1_opt, y, phase, pp1_opt);
            adj(zp1_opt) = x + h_opt;
            adj(gm1) = pm1_opt - Pl;
            eos_press_adj(zm1_opt, y, phase, pm1_opt);
            adj(zm1_opt) = x - h_opt;
        } else {
            adj(gph) = pph_opt - Pl;
            eos_press_adj(y, zph_opt, phase, pph_opt);
            adj(zph_opt) = x + h_opt / T(2);
            adj(gmh) = pmh_opt - Pl;
            eos_press_adj(y, zmh_opt, phase, pmh_opt);
            adj(zmh_opt) = x - h_opt / T(2);
            adj(gp1) = pp1_opt - Pl;
            eos_press_adj(y, zp1_opt, phase, pp1_opt);
            adj(zp1_opt) = x + h_opt;
            adj(gm1) = pm1_opt - Pl;
            eos_press_adj(y, zm1_opt, phase, pm1_opt);
            adj(zm1_opt) = x - h_opt;
        }
        adj(h_opt) = h * aad::pow(round / (T(2.0) * trunc), T(1.0 / 3.0));
    }
    adj(round) = aad::abs(e5 / h) + dy;
    adj(trunc) = aad::abs((r5 - r3) / h);
    adj(r_0) = r5 / h;
    adj(dy) = aad::max(aad::abs(r5 / h), aad::abs(r3 / h)) * (aad::abs(x) / h) * T(eps);
    adj(e5) = T(2.0) * (aad::abs(fph) + aad::abs(fmh)) * T(eps) + e3;
    adj(e3) = (aad::abs(fp1) + aad::abs(fm1)) * T(eps);
    adj(r5) = T(4.0 / 3.0) * (fph - fmh) - T(1.0 / 3.0) * r3;
    adj(r3) = T(0.5) * (fp1 - fm1);
    if (b1) {
        adj(fph) = pph - Pl;
        eos_press_adj(zph, y, phase, pph);
        adj(zph) = x + h / T(2);
        adj(fmh) = pmh - Pl;
        eos_press_adj(zmh, y, phase, pmh);
        adj(zmh) = x - h / T(2);
        adj(fp1) = pp1 - Pl;
        eos_press_adj(zp1, y, phase, pp1);
        adj(zp1) = x + h;
        adj(fm1) = pm1 - Pl;
        eos_press_adj(zm1, y, phase, pm1);
        adj(zm1) = x - h;
    } else {
        adj(fph) = pph - Pl;
        eos_press_adj(y, zph, phase, pph);
        adj(zph) = x + h / T(2);
        adj(fmh) = pmh - Pl;
        eos_press_adj(y, zmh, phase, pmh);
        adj(zmh) = x - h / T(2);
        adj(fp1) = pp1 - Pl;
        eos_press_adj(y, zp1, phase, pp1);
        adj(zp1) = x + h;
        adj(fm1) = pm1 - Pl;
        eos_press_adj(y, zm1, phase, pm1);
        adj(zm1) = x - h;
    }
    if (b1) { adj(y) = +Temp; adj(x) = +rho; } else { adj(y) = +rho; adj(x) = +Temp; }
    adj(Pl) = +P;
}
