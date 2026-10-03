// src/adjoint/eos_dP_fd_adj.hpp — adjoint of src/forward/tierC/eos_dP_fd.hpp::eos_dP_fd (derived via derive-adjoint).
// The forward's temperature parameter `T` is named `Temp` here: `T` is the adjoint's scalar template parameter.
// Not differentiated (R7): phase, wrt, the constexpr constants, the step h (a constant chosen by wrt), and every
// quantity that reaches only a predicate: error (first pass) and f3, f5, dy_opt, trunc_opt, round_opt, error_opt
// (second pass) — plain T from .v, forward sweep only. The forward's four `wrt == 0` tests (two ternaries, two ifs)
// share one R7 predicate on an unmodified int, recorded once as b1. Each eos_press argument is its own SSA local
// (xm1 = x - h, ...) so the composite call reads values in the forward sweep and eos_press_adj gets the ad<T>
// objects at the mirrored position; both b1 arms name the evaluation point xm1 .. xph (rho in arm 1, T in arm 2).
// Each input reaches the body through one value copy (R8): Pc = +P (subtracted in all eight residuals), x = +rho or
// +Temp (the differentiated variable), Tc = +Temp or rc = +rho (the fixed eos_press argument), so every input leaf
// receives a single push at the end of the reverse sweep.
// The forward's `result = r_0; if (b2) { ... if (inner) result = r_opt; }` is written with the output assigned once
// after the second pass: b3 = b2 && inner, declared uninitialised and assigned exactly once on each arm of b2 (the
// inner predicate from .v in the b2 arm, false in the other arm).
#pragma once
#include <aad/aad.hpp>
#include "src/forward/tierC/eos_press.hpp"
#include "src/adjoint/eos_press_adj.hpp"

template <class T>
AAD_HD void eos_dP_fd_adj(aad::ad<T>& rho, aad::ad<T>& Temp, aad::ad<T>& P, int phase, int wrt, aad::ad<T>& out) {
    // TBR: Pc (stmt 1) live; b1 recorded (R4); x (stmt 2) live; Tc (stmt 2, b1 arm) live; rc (stmt 2, !b1 arm) live; xm1 (stmt 3) live; pm1 (stmt 4) live; fm1 (stmt 5) live; xp1 (stmt 6) live; pp1 (stmt 7) live; fp1 (stmt 8) live; xmh (stmt 9) live; pmh (stmt 10) live; fmh (stmt 11) live; xph (stmt 12) live; pph (stmt 13) live; fph (stmt 14) live; r3 (stmt 15) live; r5 (stmt 16) live; e3 (stmt 17) live; e5 (stmt 18) live; dy (stmt 19) live; r_0 (stmt 20) live; trunc (stmt 21) live; round (stmt 22) live; b2 recorded (R4); b3 recorded (R4); h_opt (stmt 23, b2 arm) live; xgm1 (stmt 24, b2 arm) live; pgm1 (stmt 25, b2 arm) live; gm1 (stmt 26, b2 arm) live; xgp1 (stmt 27, b2 arm) live; pgp1 (stmt 28, b2 arm) live; gp1 (stmt 29, b2 arm) live; xgmh (stmt 30, b2 arm) live; pgmh (stmt 31, b2 arm) live; gmh (stmt 32, b2 arm) live; xgph (stmt 33, b2 arm) live; pgph (stmt 34, b2 arm) live; gph (stmt 35, b2 arm) live; q3 (stmt 36, b2 arm) live; q5 (stmt 37, b2 arm) live; r_opt (stmt 38, b2 arm) live
    // ARGS: rho private; Temp private; P private
    // ---- forward sweep ----
    constexpr double eps = 2.2204460492503131e-16;
    constexpr double h_rho = 1E-4;
    constexpr double h_T = 1E-2;
    aad::ad<T> Pc = +P;
    const bool b1 = (wrt == 0);
    const T h = b1 ? T(h_rho) : T(h_T);
    aad::ad<T> x;
    aad::ad<T> Tc;
    aad::ad<T> rc;
    aad::ad<T> xm1;
    aad::ad<T> pm1;
    aad::ad<T> fm1;
    aad::ad<T> xp1;
    aad::ad<T> pp1;
    aad::ad<T> fp1;
    aad::ad<T> xmh;
    aad::ad<T> pmh;
    aad::ad<T> fmh;
    aad::ad<T> xph;
    aad::ad<T> pph;
    aad::ad<T> fph;
    if (b1) {
        x = +rho;
        Tc = +Temp;
    } else {
        x = +Temp;
        rc = +rho;
    }
    if (b1) {
        xm1 = x - h;
        pm1 = eos_press(xm1.v, Tc.v, phase);
        fm1 = pm1 - Pc;
        xp1 = x + h;
        pp1 = eos_press(xp1.v, Tc.v, phase);
        fp1 = pp1 - Pc;
        xmh = x - h / T(2);
        pmh = eos_press(xmh.v, Tc.v, phase);
        fmh = pmh - Pc;
        xph = x + h / T(2);
        pph = eos_press(xph.v, Tc.v, phase);
        fph = pph - Pc;
    } else {
        xm1 = x - h;
        pm1 = eos_press(rc.v, xm1.v, phase);
        fm1 = pm1 - Pc;
        xp1 = x + h;
        pp1 = eos_press(rc.v, xp1.v, phase);
        fp1 = pp1 - Pc;
        xmh = x - h / T(2);
        pmh = eos_press(rc.v, xmh.v, phase);
        fmh = pmh - Pc;
        xph = x + h / T(2);
        pph = eos_press(rc.v, xph.v, phase);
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
    const bool b2 = (round.v < trunc.v && (round.v > T(0) && trunc.v > T(0)));
    bool b3;
    aad::ad<T> h_opt;
    aad::ad<T> xgm1;
    aad::ad<T> pgm1;
    aad::ad<T> gm1;
    aad::ad<T> xgp1;
    aad::ad<T> pgp1;
    aad::ad<T> gp1;
    aad::ad<T> xgmh;
    aad::ad<T> pgmh;
    aad::ad<T> gmh;
    aad::ad<T> xgph;
    aad::ad<T> pgph;
    aad::ad<T> gph;
    aad::ad<T> q3;
    aad::ad<T> q5;
    aad::ad<T> r_opt;
    if (b2) {
        h_opt = h * aad::pow(round / (T(2.0) * trunc), T(1.0 / 3.0));
        if (b1) {
            xgm1 = x - h_opt;
            pgm1 = eos_press(xgm1.v, Tc.v, phase);
            gm1 = pgm1 - Pc;
            xgp1 = x + h_opt;
            pgp1 = eos_press(xgp1.v, Tc.v, phase);
            gp1 = pgp1 - Pc;
            xgmh = x - h_opt / T(2);
            pgmh = eos_press(xgmh.v, Tc.v, phase);
            gmh = pgmh - Pc;
            xgph = x + h_opt / T(2);
            pgph = eos_press(xgph.v, Tc.v, phase);
            gph = pgph - Pc;
        } else {
            xgm1 = x - h_opt;
            pgm1 = eos_press(rc.v, xgm1.v, phase);
            gm1 = pgm1 - Pc;
            xgp1 = x + h_opt;
            pgp1 = eos_press(rc.v, xgp1.v, phase);
            gp1 = pgp1 - Pc;
            xgmh = x - h_opt / T(2);
            pgmh = eos_press(rc.v, xgmh.v, phase);
            gmh = pgmh - Pc;
            xgph = x + h_opt / T(2);
            pgph = eos_press(rc.v, xgph.v, phase);
            gph = pgph - Pc;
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
        b3 = (error_opt < error && aad::abs(r_opt.v - r_0.v) < T(4.0) * error);
    } else {
        b3 = false;
    }
    if (b3) {
        out = +r_opt;
    } else {
        out = +r_0;
    }
    // ---- reverse sweep ----
    if (b3) {
        adj(out) = +r_opt;
    } else {
        adj(out) = +r_0;
    }
    if (b2) {
        adj(r_opt) = q5 / h_opt;
        adj(q5) = T(4.0 / 3.0) * (gph - gmh) - T(1.0 / 3.0) * q3;
        adj(q3) = T(0.5) * (gp1 - gm1);
        if (b1) {
            adj(gph) = pgph - Pc;
            eos_press_adj(xgph, Tc, phase, pgph);
            adj(xgph) = x + h_opt / T(2);
            adj(gmh) = pgmh - Pc;
            eos_press_adj(xgmh, Tc, phase, pgmh);
            adj(xgmh) = x - h_opt / T(2);
            adj(gp1) = pgp1 - Pc;
            eos_press_adj(xgp1, Tc, phase, pgp1);
            adj(xgp1) = x + h_opt;
            adj(gm1) = pgm1 - Pc;
            eos_press_adj(xgm1, Tc, phase, pgm1);
            adj(xgm1) = x - h_opt;
        } else {
            adj(gph) = pgph - Pc;
            eos_press_adj(rc, xgph, phase, pgph);
            adj(xgph) = x + h_opt / T(2);
            adj(gmh) = pgmh - Pc;
            eos_press_adj(rc, xgmh, phase, pgmh);
            adj(xgmh) = x - h_opt / T(2);
            adj(gp1) = pgp1 - Pc;
            eos_press_adj(rc, xgp1, phase, pgp1);
            adj(xgp1) = x + h_opt;
            adj(gm1) = pgm1 - Pc;
            eos_press_adj(rc, xgm1, phase, pgm1);
            adj(xgm1) = x - h_opt;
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
        adj(fph) = pph - Pc;
        eos_press_adj(xph, Tc, phase, pph);
        adj(xph) = x + h / T(2);
        adj(fmh) = pmh - Pc;
        eos_press_adj(xmh, Tc, phase, pmh);
        adj(xmh) = x - h / T(2);
        adj(fp1) = pp1 - Pc;
        eos_press_adj(xp1, Tc, phase, pp1);
        adj(xp1) = x + h;
        adj(fm1) = pm1 - Pc;
        eos_press_adj(xm1, Tc, phase, pm1);
        adj(xm1) = x - h;
    } else {
        adj(fph) = pph - Pc;
        eos_press_adj(rc, xph, phase, pph);
        adj(xph) = x + h / T(2);
        adj(fmh) = pmh - Pc;
        eos_press_adj(rc, xmh, phase, pmh);
        adj(xmh) = x - h / T(2);
        adj(fp1) = pp1 - Pc;
        eos_press_adj(rc, xp1, phase, pp1);
        adj(xp1) = x + h;
        adj(fm1) = pm1 - Pc;
        eos_press_adj(rc, xm1, phase, pm1);
        adj(xm1) = x - h;
    }
    if (b1) {
        adj(Tc) = +Temp;
        adj(x) = +rho;
    } else {
        adj(rc) = +rho;
        adj(x) = +Temp;
    }
    adj(Pc) = +P;
}
