// src/adjoint/eos_dP_fd_adj.hpp — adjoint of src/forward/tierC/eos_dP_fd.hpp::eos_dP_fd (derived via derive-adjoint).
// The forward's temperature parameter `T` is named `Temp` here: `T` is the adjoint's scalar template parameter.
// Not differentiated (R7): phase, wrt, the constexpr constants eps, h_rho, h_T, the step h (a constant selected by
// b0), and the error estimates read only by the second-pass acceptance predicate (error, f3, f5, dy_opt, trunc_opt,
// round_opt, error_opt), which are plain T from .v. The forward's `wrt == 0` is recorded once in b0 and used by the
// x select, the h select and both evaluation branches. Each eos_press argument `x ± h`, `x ± h / 2` (and the h_opt
// forms) is an SSA local (zm1 … zph, wm1 … wph) so that eos_press_adj receives ad<T> leaves; eos_press's result is
// the local Em1 … Eph / Gm1 … Gph. `S result = r_0; … result = r_opt; return result;` is the output assigned once on
// every path: out = +r_opt when b1 && b2, out = +r_0 otherwise. Locals of the b1 arm are declared before it so that
// the mirrored b1 arm of the reverse sweep sees them; b2 is recorded once, inside the b1 arm, and read only there.
// TBR statement numbers: forward-sweep order, one per SSA local (1 eps … 28 b1, 29 h_opt … 51 b2); the two arms of
// b0 assign the same locals under the same numbers; 52 is the output out, assigned once on each path.
// Conditioning: the result is a difference quotient of pressures (up to ~1e3 GPa) over h = 1e-4 or 1e-2; rounding
// in the eos_press evaluations is amplified by 1/h identically in f<double>, f<dual> and this mirrored sweep.
#pragma once
#include <aad/aad.hpp>
#include "src/forward/tierC/eos_press.hpp"
#include "src/adjoint/eos_press_adj.hpp"

template <class T>
AAD_HD void eos_dP_fd_adj(aad::ad<T>& rho, aad::ad<T>& Temp, aad::ad<T>& P, int phase, int wrt, aad::ad<T>& out) {
    // TBR: eps (stmt 1) live; h_rho (stmt 2) live; h_T (stmt 3) live; b0 (stmt 4) recorded (R4); x (stmt 5) live; h (stmt 6) live; zm1 (stmt 7) live; Em1 (stmt 8) live; fm1 (stmt 9) live; zp1 (stmt 10) live; Ep1 (stmt 11) live; fp1 (stmt 12) live; zmh (stmt 13) live; Emh (stmt 14) live; fmh (stmt 15) live; zph (stmt 16) live; Eph (stmt 17) live; fph (stmt 18) live; r3 (stmt 19) live; r5 (stmt 20) live; e3 (stmt 21) live; e5 (stmt 22) live; dy (stmt 23) live; r_0 (stmt 24) live; trunc (stmt 25) live; round (stmt 26) live; error (stmt 27) live; b1 (stmt 28) recorded (R4); h_opt (stmt 29) live; wm1 (stmt 30) live; Gm1 (stmt 31) live; gm1 (stmt 32) live; wp1 (stmt 33) live; Gp1 (stmt 34) live; gp1 (stmt 35) live; wmh (stmt 36) live; Gmh (stmt 37) live; gmh (stmt 38) live; wph (stmt 39) live; Gph (stmt 40) live; gph (stmt 41) live; q3 (stmt 42) live; q5 (stmt 43) live; f3 (stmt 44) live; f5 (stmt 45) live; dy_opt (stmt 46) live; r_opt (stmt 47) live; trunc_opt (stmt 48) live; round_opt (stmt 49) live; error_opt (stmt 50) live; b2 (stmt 51) recorded (R4)
    // ARGS: rho private; Temp private; P private
    // ---- forward sweep ----
    constexpr double eps = 2.2204460492503131e-16;
    constexpr double h_rho = 1E-4;
    constexpr double h_T = 1E-2;
    const bool b0 = (wrt == 0);
    aad::ad<T> x;
    if (b0) { x = +rho; } else { x = +Temp; }
    const T h = b0 ? T(h_rho) : T(h_T);
    aad::ad<T> zm1;
    aad::ad<T> Em1;
    aad::ad<T> fm1;
    aad::ad<T> zp1;
    aad::ad<T> Ep1;
    aad::ad<T> fp1;
    aad::ad<T> zmh;
    aad::ad<T> Emh;
    aad::ad<T> fmh;
    aad::ad<T> zph;
    aad::ad<T> Eph;
    aad::ad<T> fph;
    if (b0) {
        zm1 = x - h;
        Em1 = eos_press(zm1.v, Temp.v, phase);
        fm1 = Em1 - P;
        zp1 = x + h;
        Ep1 = eos_press(zp1.v, Temp.v, phase);
        fp1 = Ep1 - P;
        zmh = x - h / T(2);
        Emh = eos_press(zmh.v, Temp.v, phase);
        fmh = Emh - P;
        zph = x + h / T(2);
        Eph = eos_press(zph.v, Temp.v, phase);
        fph = Eph - P;
    } else {
        zm1 = x - h;
        Em1 = eos_press(rho.v, zm1.v, phase);
        fm1 = Em1 - P;
        zp1 = x + h;
        Ep1 = eos_press(rho.v, zp1.v, phase);
        fp1 = Ep1 - P;
        zmh = x - h / T(2);
        Emh = eos_press(rho.v, zmh.v, phase);
        fmh = Emh - P;
        zph = x + h / T(2);
        Eph = eos_press(rho.v, zph.v, phase);
        fph = Eph - P;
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
    aad::ad<T> wm1;
    aad::ad<T> Gm1;
    aad::ad<T> gm1;
    aad::ad<T> wp1;
    aad::ad<T> Gp1;
    aad::ad<T> gp1;
    aad::ad<T> wmh;
    aad::ad<T> Gmh;
    aad::ad<T> gmh;
    aad::ad<T> wph;
    aad::ad<T> Gph;
    aad::ad<T> gph;
    aad::ad<T> q3;
    aad::ad<T> q5;
    aad::ad<T> r_opt;
    bool b2;
    if (b1) {
        h_opt = h * aad::pow(round / (T(2.0) * trunc), T(1.0 / 3.0));
        if (b0) {
            wm1 = x - h_opt;
            Gm1 = eos_press(wm1.v, Temp.v, phase);
            gm1 = Gm1 - P;
            wp1 = x + h_opt;
            Gp1 = eos_press(wp1.v, Temp.v, phase);
            gp1 = Gp1 - P;
            wmh = x - h_opt / T(2);
            Gmh = eos_press(wmh.v, Temp.v, phase);
            gmh = Gmh - P;
            wph = x + h_opt / T(2);
            Gph = eos_press(wph.v, Temp.v, phase);
            gph = Gph - P;
        } else {
            wm1 = x - h_opt;
            Gm1 = eos_press(rho.v, wm1.v, phase);
            gm1 = Gm1 - P;
            wp1 = x + h_opt;
            Gp1 = eos_press(rho.v, wp1.v, phase);
            gp1 = Gp1 - P;
            wmh = x - h_opt / T(2);
            Gmh = eos_press(rho.v, wmh.v, phase);
            gmh = Gmh - P;
            wph = x + h_opt / T(2);
            Gph = eos_press(rho.v, wph.v, phase);
            gph = Gph - P;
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
        if (b2) { out = +r_opt; } else { out = +r_0; }
    } else {
        out = +r_0;
    }
    // ---- reverse sweep ----
    if (b1) {
        if (b2) { adj(out) = +r_opt; } else { adj(out) = +r_0; }
        adj(r_opt) = q5 / h_opt;
        adj(q5) = T(4.0 / 3.0) * (gph - gmh) - T(1.0 / 3.0) * q3;
        adj(q3) = T(0.5) * (gp1 - gm1);
        if (b0) {
            adj(gph) = Gph - P;
            eos_press_adj(wph, Temp, phase, Gph);
            adj(wph) = x + h_opt / T(2);
            adj(gmh) = Gmh - P;
            eos_press_adj(wmh, Temp, phase, Gmh);
            adj(wmh) = x - h_opt / T(2);
            adj(gp1) = Gp1 - P;
            eos_press_adj(wp1, Temp, phase, Gp1);
            adj(wp1) = x + h_opt;
            adj(gm1) = Gm1 - P;
            eos_press_adj(wm1, Temp, phase, Gm1);
            adj(wm1) = x - h_opt;
        } else {
            adj(gph) = Gph - P;
            eos_press_adj(rho, wph, phase, Gph);
            adj(wph) = x + h_opt / T(2);
            adj(gmh) = Gmh - P;
            eos_press_adj(rho, wmh, phase, Gmh);
            adj(wmh) = x - h_opt / T(2);
            adj(gp1) = Gp1 - P;
            eos_press_adj(rho, wp1, phase, Gp1);
            adj(wp1) = x + h_opt;
            adj(gm1) = Gm1 - P;
            eos_press_adj(rho, wm1, phase, Gm1);
            adj(wm1) = x - h_opt;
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
        adj(fph) = Eph - P;
        eos_press_adj(zph, Temp, phase, Eph);
        adj(zph) = x + h / T(2);
        adj(fmh) = Emh - P;
        eos_press_adj(zmh, Temp, phase, Emh);
        adj(zmh) = x - h / T(2);
        adj(fp1) = Ep1 - P;
        eos_press_adj(zp1, Temp, phase, Ep1);
        adj(zp1) = x + h;
        adj(fm1) = Em1 - P;
        eos_press_adj(zm1, Temp, phase, Em1);
        adj(zm1) = x - h;
    } else {
        adj(fph) = Eph - P;
        eos_press_adj(rho, zph, phase, Eph);
        adj(zph) = x + h / T(2);
        adj(fmh) = Emh - P;
        eos_press_adj(rho, zmh, phase, Emh);
        adj(zmh) = x - h / T(2);
        adj(fp1) = Ep1 - P;
        eos_press_adj(rho, zp1, phase, Ep1);
        adj(zp1) = x + h;
        adj(fm1) = Em1 - P;
        eos_press_adj(rho, zm1, phase, Em1);
        adj(zm1) = x - h;
    }
    if (b0) { adj(x) = +rho; } else { adj(x) = +Temp; }
}
