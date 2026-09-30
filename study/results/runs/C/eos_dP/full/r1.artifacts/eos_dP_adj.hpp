// src/adjoint/eos_dP_adj.hpp — adjoint of src/forward/tierC/eos_dP.hpp::eos_dP (derived via derive-adjoint).
// rho and the temperature are differentiated; phase and wrt are R7 control integers in the same positions. The
// forward's temperature parameter T is renamed Temp here (T is the adjoint's scalar template parameter). The phase
// table is R7 (plain double/int/bool, the forward's types), in SSA form: every switch arm, default included, assigns
// every table local exactly once with the forward's value (its initialiser where the forward's case does not override
// it). c (BM3 arm), a (Vinet arm) and Kinfp (Keane arm) are R7 constants hoisted ahead of the branches so both sweeps
// of their arm see them. The forward's early returns are one if / else chain on the recorded bw, bd (R4); the
// eqn and electronic branches are recorded in b0, b1, be. The in-place updates under electronic are renamed
// dPth_dx0 -> dPth_dx1 and result0 -> result1, the other arm a value copy (R8). The thermal locals xb ... Dpy are
// assigned in one of the two exclusive wrt arms. debye3 is called on values in the forward sweep and debye3_adj at
// the mirrored position, on the SSA locals y, y0 that hold its arguments (composite call, §4).
#pragma once
#include <aad/aad.hpp>
#include "src/forward/tierC/debye3.hpp"
#include "src/adjoint/debye3_adj.hpp"

#include <cmath>   // NAN

template <class T>
AAD_HD void eos_dP_adj(aad::ad<T>& rho, aad::ad<T>& Temp, int phase, int wrt, aad::ad<T>& out) {
    // TBR: R (stmt 0) R7 constant; mFe (stmt 0) R7 constant; mSi (stmt 0) R7 constant; mMg (stmt 0) R7 constant; mO (stmt 0) R7 constant; eqn (stmt 1) R7 constant; n (stmt 1) R7 constant; debye (stmt 1) R7 constant; electronic (stmt 1) R7 constant; V0 (stmt 1) R7 constant; K0 (stmt 1) R7 constant; K0p (stmt 1) R7 constant; mmol (stmt 1) R7 constant; Theta0 (stmt 1) R7 constant; gamma0 (stmt 1) R7 constant; beta (stmt 1) R7 constant; gammainf (stmt 1) R7 constant; e0 (stmt 1) R7 constant; g (stmt 1) R7 constant; T0 (stmt 1) R7 constant; c (stmt 2) R7 constant; a (stmt 3) R7 constant; Kinfp (stmt 4) R7 constant; bw (stmt 5) recorded once (R4); b0 (stmt 6) recorded once (R4); b1 (stmt 7) recorded once (R4); bd (stmt 8) recorded once (R4); be (stmt 9) recorded once (R4); V (stmt 10) live; x (stmt 11) live; eta (stmt 12) live; e23 (stmt 13) live; dPc_deta (stmts 14, 17, 18) live; u (stmt 15) live; dPc_du (stmt 16) live; xb (stmts 20, 41) live; gamma (stmts 21, 42) live; Theta (stmts 22, 43) live; y (stmts 23, 44) live; Dy (stmts 24, 45) live; Dpy (stmts 25, 46) live; Eth (stmt 26) live; y0 (stmt 27) live; D0 (stmt 28) live; Eth0 (stmt 29) live; dE (stmt 30) live; Dp0 (stmt 31) live; dgamma_dx (stmt 32) live; dTheta_dx (stmt 33) live; ddE_dx (stmt 34) live; dPth_dx0 (stmt 35) live; C (stmt 36) live; dPth_dx1 (stmts 37, 38) live; result0 (stmt 47) live; result1 (stmts 48, 49) live
    // ARGS: rho private; Temp private
    // ---- forward sweep ----
    constexpr double R = 8.31446E7;
    constexpr double mFe = 55.845;
    constexpr double mSi = 28.0855;
    constexpr double mMg = 24.305;
    constexpr double mO = 15.999;
    int eqn;
    int n;
    bool debye;
    bool electronic;
    double V0, K0, K0p, mmol, Theta0, gamma0, beta, gammainf, e0, g, T0;
    switch (phase) {
    case 0:
        eqn = 2; n = 1; debye = true; electronic = false; V0 = mFe / 8.43; K0 = 177.7; K0p = 5.64; mmol = mFe;
        Theta0 = 322; gamma0 = 2.09; beta = 1.01; gammainf = 0.0500; e0 = NAN; g = NAN; T0 = 300.0;
        break;
    case 1:
        eqn = 2; n = 1; debye = true; electronic = true; V0 = 7.957; K0 = 83.7; K0p = 5.97; mmol = mFe;
        Theta0 = 263; gamma0 = 2.033; beta = 1.168; gammainf = 0; e0 = 198; g = 0.884; T0 = 1811;
        break;
    case 2:
        eqn = 0; n = 7; debye = true; electronic = false; V0 = 43.67; K0 = 127.4; K0p = 4.3; mmol = 2 * mMg + mSi + 4 * mO;
        Theta0 = 949; gamma0 = 1.066; beta = 2.225; gammainf = 0.0; e0 = NAN; g = NAN; T0 = 300.0;
        break;
    case 3:
        eqn = 0; n = 7; debye = true; electronic = false; V0 = 40.54; K0 = 169.0; K0p = 4.14; mmol = 2 * mMg + mSi + 4 * mO;
        Theta0 = 921; gamma0 = 1.185; beta = 2.10; gammainf = 0.0; e0 = NAN; g = NAN; T0 = 300.0;
        break;
    case 4:
        eqn = 0; n = 7; debye = true; electronic = false; V0 = 39.5; K0 = 187.4; K0p = 3.98; mmol = 2 * mMg + mSi + 4 * mO;
        Theta0 = 929; gamma0 = 1.21; beta = 1.35; gammainf = 0.0; e0 = NAN; g = NAN; T0 = 300.0;
        break;
    case 5:
        eqn = 2; n = 5; debye = true; electronic = false; V0 = 25.206; K0 = 230.05; K0p = 4.142; mmol = mMg + mSi + 3 * mO;
        Theta0 = 1000; gamma0 = 1.506; beta = 7.02469; gammainf = 1.14821; e0 = NAN; g = NAN; T0 = 300.0;
        break;
    case 6:
        eqn = 4; n = 5; debye = true; electronic = false; V0 = 24.73; K0 = 203; K0p = 5.35; mmol = mMg + mSi + 3 * mO;
        Theta0 = 848; gamma0 = 1.47; beta = 2.7; gammainf = 0.93; e0 = NAN; g = NAN; T0 = 300.0;
        break;
    case 7:
        eqn = 0; n = 1; debye = false; electronic = false; V0 = 19.56; K0 = 9.5; K0p = 5.3; mmol = 18.01528;
        Theta0 = NAN; gamma0 = NAN; beta = NAN; gammainf = NAN; e0 = NAN; g = NAN; T0 = 300.0;
        break;
    case 8:
        eqn = 0; n = 1; debye = false; electronic = false; V0 = 14.17; K0 = 14.01; K0p = 4; mmol = 18.01528;
        Theta0 = NAN; gamma0 = NAN; beta = NAN; gammainf = NAN; e0 = NAN; g = NAN; T0 = 300.0;
        break;
    case 9:
        eqn = 0; n = 1; debye = false; electronic = false; V0 = 14.17; K0 = 14.05; K0p = 4; mmol = 18.01528;
        Theta0 = NAN; gamma0 = NAN; beta = NAN; gammainf = NAN; e0 = NAN; g = NAN; T0 = 300.0;
        break;
    case 10:
        eqn = 0; n = 1; debye = false; electronic = false; V0 = 12.49; K0 = 20.15; K0p = 4; mmol = 18.01528;
        Theta0 = NAN; gamma0 = NAN; beta = NAN; gammainf = NAN; e0 = NAN; g = NAN; T0 = 300.0;
        break;
    case 11:
        eqn = 2; n = 1; debye = false; electronic = false; V0 = 10.18; K0 = 50.52; K0p = 4.5; mmol = 18.01528;
        Theta0 = NAN; gamma0 = NAN; beta = NAN; gammainf = NAN; e0 = NAN; g = NAN; T0 = 300.0;
        break;
    default:
        eqn = 0; n = 1; debye = true; electronic = false; V0 = NAN; K0 = NAN; K0p = NAN; mmol = NAN;
        Theta0 = NAN; gamma0 = NAN; beta = NAN; gammainf = NAN; e0 = NAN; g = NAN; T0 = 300.0;
        break;
    }
    const double c = 0.75 * (K0p - 4);
    const double a = 1.5 * (K0p - 1);
    const double Kinfp = 2 * (gammainf + 1. / 6.);
    const bool bw = (wrt == 0);
    const bool b0 = (eqn == 0);
    const bool b1 = (eqn == 2);
    const bool bd = debye;
    const bool be = electronic;
    aad::ad<T> V = T(mmol) / rho;
    aad::ad<T> x = V / T(V0);
    aad::ad<T> eta;
    aad::ad<T> e23;
    aad::ad<T> dPc_deta;
    aad::ad<T> u;
    aad::ad<T> dPc_du;
    aad::ad<T> xb;
    aad::ad<T> gamma;
    aad::ad<T> Theta;
    aad::ad<T> y;
    aad::ad<T> Dy;
    aad::ad<T> Dpy;
    aad::ad<T> Eth;
    aad::ad<T> y0;
    aad::ad<T> D0;
    aad::ad<T> Eth0;
    aad::ad<T> dE;
    aad::ad<T> Dp0;
    aad::ad<T> dgamma_dx;
    aad::ad<T> dTheta_dx;
    aad::ad<T> ddE_dx;
    aad::ad<T> dPth_dx0;
    aad::ad<T> C;
    aad::ad<T> dPth_dx1;
    aad::ad<T> result0;
    aad::ad<T> result1;
    if (bw) {
        eta = T(V0) / V;
        if (b0) {
            e23 = aad::pow(eta, T(2. / 3.));
            dPc_deta = T(1.5 * K0) * ((T(7. / 3.) * aad::pow(eta, T(4. / 3.)) - T(5. / 3.) * e23) * (T(1) + T(c) * (e23 - T(1)))
                                      + (aad::pow(eta, T(7. / 3.)) - aad::pow(eta, T(5. / 3.))) * T(2. / 3. * c) * aad::pow(eta, T(-1. / 3.)));
        } else if (b1) {
            u = aad::pow(eta, T(-1. / 3.));
            dPc_du = T(3 * K0) * aad::exp(T(a) * (T(1) - u))
                   * (T(-2) * (T(1) - u) / (u * u * u) - T(1) / (u * u) - T(a) * (T(1) - u) / (u * u));
            dPc_deta = dPc_du * (T(-1. / 3.) * u * u * u * u);
        } else {
            dPc_deta = T(K0p * K0 / (Kinfp * Kinfp) * Kinfp) * aad::pow(eta, T(Kinfp - 1)) - T((K0p - Kinfp) * K0 / Kinfp) / eta;
        }
        if (!bd) {
            out = dPc_deta * eta / rho;
        } else {
            xb = aad::pow(x, T(beta));
            gamma = T(gammainf) + T(gamma0 - gammainf) * xb;
            Theta = T(Theta0) * aad::pow(x, T(-gammainf)) * aad::exp(T((gamma0 - gammainf) / beta) * (T(1) - xb));
            y = Theta / Temp;
            Dy = debye3(y.v);
            Dpy = T(3) / aad::expm1(y) - T(3) * Dy / y;
            Eth = T(3 * n * R) * Temp * Dy;
            y0 = Theta / T(T0);
            D0 = debye3(y0.v);
            Eth0 = T(3 * n * R * T0) * D0;
            dE = Eth - Eth0;
            Dp0 = T(3) / aad::expm1(y0) - T(3) * D0 / y0;
            dgamma_dx = T((gamma0 - gammainf) * beta) * xb / x;
            dTheta_dx = -gamma * Theta / x;
            ddE_dx = T(3 * n * R) * (Dpy - Dp0) * dTheta_dx;
            dPth_dx0 = T(1E-10) * ((dgamma_dx * dE + gamma * ddE_dx) / x - gamma * dE / (x * x)) / T(V0);
            if (be) {
                C = T(1.5E-16 * n * R * e0 * g) * (Temp * Temp - T(T0 * T0)) / T(V0);
                dPth_dx1 = dPth_dx0 + C * T(g - 1) * aad::pow(x, T(g - 2));
            } else {
                dPth_dx1 = +dPth_dx0;
            }
            out = dPc_deta * eta / rho - dPth_dx1 * x / rho;
        }
    } else if (!bd) {
        out = T(0);
    } else {
        xb = aad::pow(x, T(beta));
        gamma = T(gammainf) + T(gamma0 - gammainf) * xb;
        Theta = T(Theta0) * aad::pow(x, T(-gammainf)) * aad::exp(T((gamma0 - gammainf) / beta) * (T(1) - xb));
        y = Theta / Temp;
        Dy = debye3(y.v);
        Dpy = T(3) / aad::expm1(y) - T(3) * Dy / y;
        result0 = T(1E-10) * gamma * T(3 * n * R) * (Dy - y * Dpy) / V;
        if (be) {
            result1 = result0 + T(1.5E-16 * n * R * e0) * aad::pow(x, T(g)) * T(g) / V * (T(2) * Temp);
        } else {
            result1 = +result0;
        }
        out = +result1;
    }
    // ---- reverse sweep ----
    if (bw) {
        if (!bd) {
            adj(out) = dPc_deta * eta / rho;
        } else {
            adj(out) = dPc_deta * eta / rho - dPth_dx1 * x / rho;
            if (be) {
                adj(dPth_dx1) = dPth_dx0 + C * T(g - 1) * aad::pow(x, T(g - 2));
                adj(C) = T(1.5E-16 * n * R * e0 * g) * (Temp * Temp - T(T0 * T0)) / T(V0);
            } else {
                adj(dPth_dx1) = +dPth_dx0;
            }
            adj(dPth_dx0) = T(1E-10) * ((dgamma_dx * dE + gamma * ddE_dx) / x - gamma * dE / (x * x)) / T(V0);
            adj(ddE_dx) = T(3 * n * R) * (Dpy - Dp0) * dTheta_dx;
            adj(dTheta_dx) = -gamma * Theta / x;
            adj(dgamma_dx) = T((gamma0 - gammainf) * beta) * xb / x;
            adj(Dp0) = T(3) / aad::expm1(y0) - T(3) * D0 / y0;
            adj(dE) = Eth - Eth0;
            adj(Eth0) = T(3 * n * R * T0) * D0;
            debye3_adj(y0, D0);
            adj(y0) = Theta / T(T0);
            adj(Eth) = T(3 * n * R) * Temp * Dy;
            adj(Dpy) = T(3) / aad::expm1(y) - T(3) * Dy / y;
            debye3_adj(y, Dy);
            adj(y) = Theta / Temp;
            adj(Theta) = T(Theta0) * aad::pow(x, T(-gammainf)) * aad::exp(T((gamma0 - gammainf) / beta) * (T(1) - xb));
            adj(gamma) = T(gammainf) + T(gamma0 - gammainf) * xb;
            adj(xb) = aad::pow(x, T(beta));
        }
        if (b0) {
            adj(dPc_deta) = T(1.5 * K0) * ((T(7. / 3.) * aad::pow(eta, T(4. / 3.)) - T(5. / 3.) * e23) * (T(1) + T(c) * (e23 - T(1)))
                                           + (aad::pow(eta, T(7. / 3.)) - aad::pow(eta, T(5. / 3.))) * T(2. / 3. * c) * aad::pow(eta, T(-1. / 3.)));
            adj(e23) = aad::pow(eta, T(2. / 3.));
        } else if (b1) {
            adj(dPc_deta) = dPc_du * (T(-1. / 3.) * u * u * u * u);
            adj(dPc_du) = T(3 * K0) * aad::exp(T(a) * (T(1) - u))
                        * (T(-2) * (T(1) - u) / (u * u * u) - T(1) / (u * u) - T(a) * (T(1) - u) / (u * u));
            adj(u) = aad::pow(eta, T(-1. / 3.));
        } else {
            adj(dPc_deta) = T(K0p * K0 / (Kinfp * Kinfp) * Kinfp) * aad::pow(eta, T(Kinfp - 1)) - T((K0p - Kinfp) * K0 / Kinfp) / eta;
        }
        adj(eta) = T(V0) / V;
    } else if (!bd) {
        adj(out) = T(0);
    } else {
        adj(out) = +result1;
        if (be) {
            adj(result1) = result0 + T(1.5E-16 * n * R * e0) * aad::pow(x, T(g)) * T(g) / V * (T(2) * Temp);
        } else {
            adj(result1) = +result0;
        }
        adj(result0) = T(1E-10) * gamma * T(3 * n * R) * (Dy - y * Dpy) / V;
        adj(Dpy) = T(3) / aad::expm1(y) - T(3) * Dy / y;
        debye3_adj(y, Dy);
        adj(y) = Theta / Temp;
        adj(Theta) = T(Theta0) * aad::pow(x, T(-gammainf)) * aad::exp(T((gamma0 - gammainf) / beta) * (T(1) - xb));
        adj(gamma) = T(gammainf) + T(gamma0 - gammainf) * xb;
        adj(xb) = aad::pow(x, T(beta));
    }
    adj(x) = V / T(V0);
    adj(V) = T(mmol) / rho;
}
