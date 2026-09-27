// src/adjoint/eos_dP_fd_adj.hpp — adjoint of src/forward/tierC/eos_dP_fd.hpp::eos_dP_fd (derived via derive-adjoint).
// The forward's temperature parameter `T` is named `Temp` here: `T` is the adjoint's scalar template parameter.
// Not differentiated (R7): phase, wrt, the constexpr constants eps, h_rho, h_T, the step h (a constant selected by wrt),
// and the quantities that feed only the predicate of the second-pass acceptance test — error (first pass) and f3, f5,
// dy_opt, trunc_opt, round_opt, error_opt (second pass) — computed from .v as plain T, forward sweep only.
// The forward's three `wrt == 0` tests (the x and h selects and both evaluation blocks) read one recorded b0 (R4);
// wrt is never assigned. The select `x = wrt == 0 ? rho : T` is the b0 branch with a value copy in each arm (R8); the
// same branch also takes a value copy y of the other input (Temp when b0, rho otherwise), and Pc = +P is a value copy
// of P, so each input receives exactly one accumulation (at the mirror of its copy) instead of 4-16 cancelling
// eos_press / subtraction contributions onto a possibly nonzero running .a.
// Each `eos_press(z, ...) - P` is split into the step point z (an SSA local), the composite call on values, and the
// subtraction, so eos_press_adj runs on ad<T> leaves at the mirrored position (§4).
// The forward's `result` (r_0, overwritten by r_opt when the second pass is accepted) becomes the output assigned once on
// every path: out = +r_opt in the b2 arm, out = +r_0 in the other two. b2 is recorded inside the b1 arm, where the
// forward decides it, and is declared ahead of the chain like the arm-local ad<T> locals so both sweeps see it.
#pragma once
#include <aad/aad.hpp>
#include "src/forward/tierC/eos_press.hpp"
#include "src/adjoint/eos_press_adj.hpp"

template <class T>
AAD_HD void eos_dP_fd_adj(aad::ad<T>& rho, aad::ad<T>& Temp, aad::ad<T>& P, int phase, int wrt, aad::ad<T>& out) {
    // TBR: b0 (stmt 0) recorded once from wrt, live (R4); x (stmt 1) live; y (stmt 2) live; Pc (stmt 3) live; h (stmt 4) plain-T R7, live; zm1 (stmt 5) live; pm1 (stmt 6) live; fm1 (stmt 7) live; zp1 (stmt 8) live; pp1 (stmt 9) live; fp1 (stmt 10) live; zmh (stmt 11) live; pmh (stmt 12) live; fmh (stmt 13) live; zph (stmt 14) live; pph (stmt 15) live; fph (stmt 16) live; r3 (stmt 17) live; r5 (stmt 18) live; e3 (stmt 19) live; e5 (stmt 20) live; dy (stmt 21) live; r_0 (stmt 22) live; trunc (stmt 23) live; round (stmt 24) live; error (stmt 25) plain-T R7, forward sweep only; b1 (stmt 26) recorded once from round.v, trunc.v, live (R4); h_opt (stmt 27) live; zm1_opt (stmt 28) live; pm1_opt (stmt 29) live; gm1 (stmt 30) live; zp1_opt (stmt 31) live; pp1_opt (stmt 32) live; gp1 (stmt 33) live; zmh_opt (stmt 34) live; pmh_opt (stmt 35) live; gmh (stmt 36) live; zph_opt (stmt 37) live; pph_opt (stmt 38) live; gph (stmt 39) live; q3 (stmt 40) live; q5 (stmt 41) live; f3 (stmt 42) plain-T R7, forward sweep only; f5 (stmt 43) plain-T R7, forward sweep only; dy_opt (stmt 44) plain-T R7, forward sweep only; r_opt (stmt 45) live; trunc_opt (stmt 46) plain-T R7, forward sweep only; round_opt (stmt 47) plain-T R7, forward sweep only; error_opt (stmt 48) plain-T R7, forward sweep only; b2 (stmt 49) recorded once from error_opt, error, r_opt.v, r_0.v, live (R4)
    // ARGS: rho private; Temp private; P private
    // ---- forward sweep ----
    constexpr double eps = 2.2204460492503131e-16;
    constexpr double h_rho = 1E-4;
    constexpr double h_T = 1E-2;
    const bool b0 = (wrt == 0);
    aad::ad<T> x;
    aad::ad<T> y;
    if (b0) {
        x = +rho;
        y = +Temp;
    } else {
        x = +Temp;
        y = +rho;
    }
    aad::ad<T> Pc = +P;
    const T h = b0 ? T(h_rho) : T(h_T);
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
    if (b0) {
        zm1 = x - h;
        pm1 = eos_press(zm1.v, y.v, phase);
        fm1 = pm1 - Pc;
        zp1 = x + h;
        pp1 = eos_press(zp1.v, y.v, phase);
        fp1 = pp1 - Pc;
        zmh = x - h / T(2);
        pmh = eos_press(zmh.v, y.v, phase);
        fmh = pmh - Pc;
        zph = x + h / T(2);
        pph = eos_press(zph.v, y.v, phase);
        fph = pph - Pc;
    } else {
        zm1 = x - h;
        pm1 = eos_press(y.v, zm1.v, phase);
        fm1 = pm1 - Pc;
        zp1 = x + h;
        pp1 = eos_press(y.v, zp1.v, phase);
        fp1 = pp1 - Pc;
        zmh = x - h / T(2);
        pmh = eos_press(y.v, zmh.v, phase);
        fmh = pmh - Pc;
        zph = x + h / T(2);
        pph = eos_press(y.v, zph.v, phase);
        fph = pph - Pc;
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
    const bool b1 = (round.v < trunc.v && (round.v > T(0) && trunc.v > T(0)));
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
    bool b2 = false;
    if (b1) {
        h_opt = h * aad::pow(round / (T(2.0) * trunc), T(1.0 / 3.0));
        if (b0) {
            zm1_opt = x - h_opt;
            pm1_opt = eos_press(zm1_opt.v, y.v, phase);
            gm1 = pm1_opt - Pc;
            zp1_opt = x + h_opt;
            pp1_opt = eos_press(zp1_opt.v, y.v, phase);
            gp1 = pp1_opt - Pc;
            zmh_opt = x - h_opt / T(2);
            pmh_opt = eos_press(zmh_opt.v, y.v, phase);
            gmh = pmh_opt - Pc;
            zph_opt = x + h_opt / T(2);
            pph_opt = eos_press(zph_opt.v, y.v, phase);
            gph = pph_opt - Pc;
        } else {
            zm1_opt = x - h_opt;
            pm1_opt = eos_press(y.v, zm1_opt.v, phase);
            gm1 = pm1_opt - Pc;
            zp1_opt = x + h_opt;
            pp1_opt = eos_press(y.v, zp1_opt.v, phase);
            gp1 = pp1_opt - Pc;
            zmh_opt = x - h_opt / T(2);
            pmh_opt = eos_press(y.v, zmh_opt.v, phase);
            gmh = pmh_opt - Pc;
            zph_opt = x + h_opt / T(2);
            pph_opt = eos_press(y.v, zph_opt.v, phase);
            gph = pph_opt - Pc;
        }
        q3 = T(0.5) * (gp1 - gm1);
        q5 = T(4.0 / 3.0) * (gph - gmh) - T(1.0 / 3.0) * q3;
        const T f3 = (aad::abs(gp1.v) + aad::abs(gm1.v)) * T(eps);
        const T f5 = T(2.0) * (aad::abs(gph.v) + aad::abs(gmh.v)) * T(eps) + f3;
        const T dy_opt = aad::max(aad::abs(q5.v / h_opt.v), aad::abs(q3.v / h_opt.v)) * (aad::abs(x.v) / h_opt.v) * T(eps);
        r_opt = q5 / h_opt;
        const T trunc_opt = aad::abs((q5.v - q3.v) / h_opt.v);
        const T round_opt = aad::abs(f5 / h_opt.v) + dy_opt;
        const T error_opt = round_opt + trunc_opt;
        b2 = (error_opt < error && aad::abs(r_opt.v - r_0.v) < T(4.0) * error);
        if (b2) {
            out = +r_opt;
        } else {
            out = +r_0;
        }
    } else {
        out = +r_0;
    }
    // ---- reverse sweep ----
    if (b1) {
        if (b2) {
            adj(out) = +r_opt;
        } else {
            adj(out) = +r_0;
        }
        adj(r_opt) = q5 / h_opt;
        adj(q5) = T(4.0 / 3.0) * (gph - gmh) - T(1.0 / 3.0) * q3;
        adj(q3) = T(0.5) * (gp1 - gm1);
        if (b0) {
            adj(gph) = pph_opt - Pc;
            eos_press_adj(zph_opt, y, phase, pph_opt);
            adj(zph_opt) = x + h_opt / T(2);
            adj(gmh) = pmh_opt - Pc;
            eos_press_adj(zmh_opt, y, phase, pmh_opt);
            adj(zmh_opt) = x - h_opt / T(2);
            adj(gp1) = pp1_opt - Pc;
            eos_press_adj(zp1_opt, y, phase, pp1_opt);
            adj(zp1_opt) = x + h_opt;
            adj(gm1) = pm1_opt - Pc;
            eos_press_adj(zm1_opt, y, phase, pm1_opt);
            adj(zm1_opt) = x - h_opt;
        } else {
            adj(gph) = pph_opt - Pc;
            eos_press_adj(y, zph_opt, phase, pph_opt);
            adj(zph_opt) = x + h_opt / T(2);
            adj(gmh) = pmh_opt - Pc;
            eos_press_adj(y, zmh_opt, phase, pmh_opt);
            adj(zmh_opt) = x - h_opt / T(2);
            adj(gp1) = pp1_opt - Pc;
            eos_press_adj(y, zp1_opt, phase, pp1_opt);
            adj(zp1_opt) = x + h_opt;
            adj(gm1) = pm1_opt - Pc;
            eos_press_adj(y, zm1_opt, phase, pm1_opt);
            adj(zm1_opt) = x - h_opt;
        }
        adj(h_opt) = h * aad::pow(round / (T(2.0) * trunc), T(1.0 / 3.0));
    } else {
        adj(out) = +r_0;
    }
    adj(round) = aad::abs(e5 / h) + dy;
    adj(trunc) = aad::abs((r5 - r3) / h);
    adj(r_0) = r5 / h;
    adj(dy) = aad::max(aad::abs(r5 / h), aad::abs(r3 / h)) * (aad::abs(x) / h) * T(eps);
    adj(e5) = T(2.0) * (aad::abs(fph) + aad::abs(fmh)) * T(eps) + e3;
    adj(e3) = (aad::abs(fp1) + aad::abs(fm1)) * T(eps);
    adj(r5) = T(4.0 / 3.0) * (fph - fmh) - T(1.0 / 3.0) * r3;
    adj(r3) = T(0.5) * (fp1 - fm1);
    if (b0) {
        adj(fph) = pph - Pc;
        eos_press_adj(zph, y, phase, pph);
        adj(zph) = x + h / T(2);
        adj(fmh) = pmh - Pc;
        eos_press_adj(zmh, y, phase, pmh);
        adj(zmh) = x - h / T(2);
        adj(fp1) = pp1 - Pc;
        eos_press_adj(zp1, y, phase, pp1);
        adj(zp1) = x + h;
        adj(fm1) = pm1 - Pc;
        eos_press_adj(zm1, y, phase, pm1);
        adj(zm1) = x - h;
    } else {
        adj(fph) = pph - Pc;
        eos_press_adj(y, zph, phase, pph);
        adj(zph) = x + h / T(2);
        adj(fmh) = pmh - Pc;
        eos_press_adj(y, zmh, phase, pmh);
        adj(zmh) = x - h / T(2);
        adj(fp1) = pp1 - Pc;
        eos_press_adj(y, zp1, phase, pp1);
        adj(zp1) = x + h;
        adj(fm1) = pm1 - Pc;
        eos_press_adj(y, zm1, phase, pm1);
        adj(zm1) = x - h;
    }
    adj(Pc) = +P;
    if (b0) {
        adj(y) = +Temp;
        adj(x) = +rho;
    } else {
        adj(y) = +rho;
        adj(x) = +Temp;
    }
}
