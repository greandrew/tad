// src/adjoint/eos_dP_fd_adj.hpp — adjoint of src/forward/tierC/eos_dP_fd.hpp::eos_dP_fd (derived via derive-adjoint).
// The forward's temperature parameter `T` is named `Temp` here: `T` is the adjoint's scalar template parameter.
// The inputs are first copied into rho_c, T_c, P_c (+x) and every statement reads the copies, so each input receives
// one net accumulation (DESIGN §9 V3). Not differentiated (R7): phase, wrt, eps, h_rho, h_T, the base step h, and the
// predicate-only error, f3, f5, dy_opt, trunc_opt, round_opt, error_opt (plain T from .v). Every `wrt == 0` test of
// the forward reads the same unchanged int parameter and is recorded once in b1. Each eos_press call gets its argument
// and its value as SSA locals: eos_press on values in the forward sweep, eos_press_adj on the ad<T> objects at the
// mirrored position. The forward's `result` is the phi of out, assigned once from b3 = b2 && (acceptance test).
// Locals of the b1 and b2 arms are declared ahead of their branch so both sweeps see them.
#pragma once
#include <aad/aad.hpp>
#include "src/forward/tierC/eos_press.hpp"
#include "src/adjoint/eos_press_adj.hpp"

template <class T>
AAD_HD void eos_dP_fd_adj(aad::ad<T>& rho, aad::ad<T>& Temp, aad::ad<T>& P, int phase, int wrt, aad::ad<T>& out) {
    // TBR: rho_c (stmt 1) live; T_c (stmt 2) live; P_c (stmt 3) live; b1 (stmt 4) recorded (R4); x (stmt 5) live; h (stmt 6) live; zm1 (stmt 7) live; pzm1 (stmt 8) live; fm1 (stmt 9) live; zp1 (stmt 10) live; pzp1 (stmt 11) live; fp1 (stmt 12) live; zmh (stmt 13) live; pzmh (stmt 14) live; fmh (stmt 15) live; zph (stmt 16) live; pzph (stmt 17) live; fph (stmt 18) live; r3 (stmt 19) live; r5 (stmt 20) live; e3 (stmt 21) live; e5 (stmt 22) live; dy (stmt 23) live; r_0 (stmt 24) live; trunc (stmt 25) live; round (stmt 26) live; error (stmt 27) live; b2 (stmt 28) recorded (R4); h_opt (stmt 29) live; wm1 (stmt 30) live; pwm1 (stmt 31) live; gm1 (stmt 32) live; wp1 (stmt 33) live; pwp1 (stmt 34) live; gp1 (stmt 35) live; wmh (stmt 36) live; pwmh (stmt 37) live; gmh (stmt 38) live; wph (stmt 39) live; pwph (stmt 40) live; gph (stmt 41) live; q3 (stmt 42) live; q5 (stmt 43) live; f3 (stmt 44) live; f5 (stmt 45) live; dy_opt (stmt 46) live; r_opt (stmt 47) live; trunc_opt (stmt 48) live; round_opt (stmt 49) live; error_opt (stmt 50) live; b3 (stmt 51) recorded (R4)
    // ARGS: rho private; Temp private; P private
    // ---- forward sweep ----
    constexpr double eps = 2.2204460492503131e-16;
    constexpr double h_rho = 1E-4;
    constexpr double h_T = 1E-2;
    aad::ad<T> rho_c = +rho;
    aad::ad<T> T_c = +Temp;
    aad::ad<T> P_c = +P;
    const bool b1 = (wrt == 0);
    aad::ad<T> x;
    if (b1) { x = +rho_c; } else { x = +T_c; }
    const T h = b1 ? T(h_rho) : T(h_T);
    aad::ad<T> zm1, pzm1, fm1, zp1, pzp1, fp1, zmh, pzmh, fmh, zph, pzph, fph;
    if (b1) {
        zm1 = x - h;
        pzm1 = eos_press(zm1.v, T_c.v, phase);
        fm1 = pzm1 - P_c;
        zp1 = x + h;
        pzp1 = eos_press(zp1.v, T_c.v, phase);
        fp1 = pzp1 - P_c;
        zmh = x - h / T(2);
        pzmh = eos_press(zmh.v, T_c.v, phase);
        fmh = pzmh - P_c;
        zph = x + h / T(2);
        pzph = eos_press(zph.v, T_c.v, phase);
        fph = pzph - P_c;
    } else {
        zm1 = x - h;
        pzm1 = eos_press(rho_c.v, zm1.v, phase);
        fm1 = pzm1 - P_c;
        zp1 = x + h;
        pzp1 = eos_press(rho_c.v, zp1.v, phase);
        fp1 = pzp1 - P_c;
        zmh = x - h / T(2);
        pzmh = eos_press(rho_c.v, zmh.v, phase);
        fmh = pzmh - P_c;
        zph = x + h / T(2);
        pzph = eos_press(rho_c.v, zph.v, phase);
        fph = pzph - P_c;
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
    aad::ad<T> h_opt, wm1, pwm1, gm1, wp1, pwp1, gp1, wmh, pwmh, gmh, wph, pwph, gph, q3, q5, r_opt;
    T f3, f5, dy_opt, trunc_opt, round_opt, error_opt;
    if (b2) {
        h_opt = h * aad::pow(round / (T(2.0) * trunc), T(1.0 / 3.0));
        if (b1) {
            wm1 = x - h_opt;
            pwm1 = eos_press(wm1.v, T_c.v, phase);
            gm1 = pwm1 - P_c;
            wp1 = x + h_opt;
            pwp1 = eos_press(wp1.v, T_c.v, phase);
            gp1 = pwp1 - P_c;
            wmh = x - h_opt / T(2);
            pwmh = eos_press(wmh.v, T_c.v, phase);
            gmh = pwmh - P_c;
            wph = x + h_opt / T(2);
            pwph = eos_press(wph.v, T_c.v, phase);
            gph = pwph - P_c;
        } else {
            wm1 = x - h_opt;
            pwm1 = eos_press(rho_c.v, wm1.v, phase);
            gm1 = pwm1 - P_c;
            wp1 = x + h_opt;
            pwp1 = eos_press(rho_c.v, wp1.v, phase);
            gp1 = pwp1 - P_c;
            wmh = x - h_opt / T(2);
            pwmh = eos_press(rho_c.v, wmh.v, phase);
            gmh = pwmh - P_c;
            wph = x + h_opt / T(2);
            pwph = eos_press(rho_c.v, wph.v, phase);
            gph = pwph - P_c;
        }
        q3 = T(0.5) * (gp1 - gm1);
        q5 = T(4.0 / 3.0) * (gph - gmh) - T(1.0 / 3.0) * q3;
        f3 = (aad::abs(gp1.v) + aad::abs(gm1.v)) * T(eps);
        f5 = T(2.0) * (aad::abs(gph.v) + aad::abs(gmh.v)) * T(eps) + f3;
        dy_opt = aad::max(aad::abs(q5.v / h_opt.v), aad::abs(q3.v / h_opt.v)) * (aad::abs(x.v) / h_opt.v) * T(eps);
        r_opt = q5 / h_opt;
        trunc_opt = aad::abs((q5.v - q3.v) / h_opt.v);
        round_opt = aad::abs(f5 / h_opt.v) + dy_opt;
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
            adj(gph) = pwph - P_c;
            eos_press_adj(wph, T_c, phase, pwph);
            adj(wph) = x + h_opt / T(2);
            adj(gmh) = pwmh - P_c;
            eos_press_adj(wmh, T_c, phase, pwmh);
            adj(wmh) = x - h_opt / T(2);
            adj(gp1) = pwp1 - P_c;
            eos_press_adj(wp1, T_c, phase, pwp1);
            adj(wp1) = x + h_opt;
            adj(gm1) = pwm1 - P_c;
            eos_press_adj(wm1, T_c, phase, pwm1);
            adj(wm1) = x - h_opt;
        } else {
            adj(gph) = pwph - P_c;
            eos_press_adj(rho_c, wph, phase, pwph);
            adj(wph) = x + h_opt / T(2);
            adj(gmh) = pwmh - P_c;
            eos_press_adj(rho_c, wmh, phase, pwmh);
            adj(wmh) = x - h_opt / T(2);
            adj(gp1) = pwp1 - P_c;
            eos_press_adj(rho_c, wp1, phase, pwp1);
            adj(wp1) = x + h_opt;
            adj(gm1) = pwm1 - P_c;
            eos_press_adj(rho_c, wm1, phase, pwm1);
            adj(wm1) = x - h_opt;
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
        adj(fph) = pzph - P_c;
        eos_press_adj(zph, T_c, phase, pzph);
        adj(zph) = x + h / T(2);
        adj(fmh) = pzmh - P_c;
        eos_press_adj(zmh, T_c, phase, pzmh);
        adj(zmh) = x - h / T(2);
        adj(fp1) = pzp1 - P_c;
        eos_press_adj(zp1, T_c, phase, pzp1);
        adj(zp1) = x + h;
        adj(fm1) = pzm1 - P_c;
        eos_press_adj(zm1, T_c, phase, pzm1);
        adj(zm1) = x - h;
    } else {
        adj(fph) = pzph - P_c;
        eos_press_adj(rho_c, zph, phase, pzph);
        adj(zph) = x + h / T(2);
        adj(fmh) = pzmh - P_c;
        eos_press_adj(rho_c, zmh, phase, pzmh);
        adj(zmh) = x - h / T(2);
        adj(fp1) = pzp1 - P_c;
        eos_press_adj(rho_c, zp1, phase, pzp1);
        adj(zp1) = x + h;
        adj(fm1) = pzm1 - P_c;
        eos_press_adj(rho_c, zm1, phase, pzm1);
        adj(zm1) = x - h;
    }
    if (b1) { adj(x) = +rho_c; } else { adj(x) = +T_c; }
    adj(P_c) = +P;
    adj(T_c) = +Temp;
    adj(rho_c) = +rho;
}
