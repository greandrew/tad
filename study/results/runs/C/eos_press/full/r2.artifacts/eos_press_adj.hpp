// src/adjoint/eos_press_adj.hpp — adjoint of src/forward/tierC/eos_press.hpp::eos_press (derived via derive-adjoint).
// rho and the temperature are differentiated; phase is an R7 control integer in the same position. The forward's
// temperature parameter T is renamed Temp here (T is the adjoint's scalar template parameter). The phase table is R7
// (plain int/bool/double, the forward's types), in SSA form: every switch arm, default included, assigns every table
// local exactly once with the forward's value (its initialiser where the forward's case does not override it). The
// Keane arm-local R7 constant Kinfp is hoisted ahead of the branches so both sweeps of its arm see it. The branches on
// eqn, the early return on !debye and the electronic branch are recorded once in b0, b1, b2, b3 (R4); the early return
// is the b2 arm (out = +Pcold, R8), the rest of the function its else arm; branch-local ad<T> are declared ahead of
// the branches and assigned once in their arm. The two debye3 calls' arguments are held in the SSA locals y
// (Theta / Temp) and y0 (Theta / T0); debye3 is called on values in the forward sweep and debye3_adj at the mirrored
// position (composite call, §4).
#pragma once
#include <aad/aad.hpp>
#include "src/forward/tierC/debye3.hpp"
#include "src/adjoint/debye3_adj.hpp"

#include <cmath>   // NAN

template <class T>
AAD_HD void eos_press_adj(aad::ad<T>& rho, aad::ad<T>& Temp, int phase, aad::ad<T>& out) {
    // TBR: R (stmt 1) R7 constant; mFe (stmt 2) R7 constant; mSi (stmt 3) R7 constant; mMg (stmt 4) R7 constant; mO (stmt 5) R7 constant; eqn (stmt 6) R7 constant; n (stmt 6) R7 constant; debye (stmt 6) R7 constant; electronic (stmt 6) R7 constant; V0 (stmt 6) R7 constant; K0 (stmt 6) R7 constant; K0p (stmt 6) R7 constant; mmol (stmt 6) R7 constant; P0 (stmt 6) R7 constant; Theta0 (stmt 6) R7 constant; gamma0 (stmt 6) R7 constant; beta (stmt 6) R7 constant; gammainf (stmt 6) R7 constant; e0 (stmt 6) R7 constant; g (stmt 6) R7 constant; T0 (stmt 6) R7 constant; Kinfp (stmt 7) R7 constant; b0 (stmt 8) recorded once (R4); b1 (stmt 9) recorded once (R4); b2 (stmt 10) recorded once (R4); b3 (stmt 11) recorded once (R4); V (stmt 12) live; eta (stmt 13) live; Pcold (stmts 14, 15, 16) live; x (stmt 18) live; xb (stmt 19) live; gamma (stmt 20) live; Theta (stmt 21) live; y (stmt 22) live; Dy (stmt 23) live; Eth (stmt 24) live; y0 (stmt 25) live; D0 (stmt 26) live; Eth0 (stmt 27) live; Pth (stmts 28, 29) live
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
    double V0, K0, K0p, mmol, P0, Theta0, gamma0, beta, gammainf, e0, g, T0;
    switch (phase) {
    case 0:
        eqn = 2; n = 1; debye = true; electronic = false; V0 = mFe / 8.43; K0 = 177.7; K0p = 5.64; mmol = mFe; P0 = 0.0;
        Theta0 = 322; gamma0 = 2.09; beta = 1.01; gammainf = 0.0500; e0 = NAN; g = NAN; T0 = 300.0;
        break;
    case 1:
        eqn = 2; n = 1; debye = true; electronic = true; V0 = 7.957; K0 = 83.7; K0p = 5.97; mmol = mFe; P0 = 1E-4;
        Theta0 = 263; gamma0 = 2.033; beta = 1.168; gammainf = 0; e0 = 198; g = 0.884; T0 = 1811;
        break;
    case 2:
        eqn = 0; n = 7; debye = true; electronic = false; V0 = 43.67; K0 = 127.4; K0p = 4.3; mmol = 2 * mMg + mSi + 4 * mO;
        P0 = 0.0; Theta0 = 949; gamma0 = 1.066; beta = 2.225; gammainf = 0.0; e0 = NAN; g = NAN; T0 = 300.0;
        break;
    case 3:
        eqn = 0; n = 7; debye = true; electronic = false; V0 = 40.54; K0 = 169.0; K0p = 4.14; mmol = 2 * mMg + mSi + 4 * mO;
        P0 = 0.0; Theta0 = 921; gamma0 = 1.185; beta = 2.10; gammainf = 0.0; e0 = NAN; g = NAN; T0 = 300.0;
        break;
    case 4:
        eqn = 0; n = 7; debye = true; electronic = false; V0 = 39.5; K0 = 187.4; K0p = 3.98; mmol = 2 * mMg + mSi + 4 * mO;
        P0 = 0.0; Theta0 = 929; gamma0 = 1.21; beta = 1.35; gammainf = 0.0; e0 = NAN; g = NAN; T0 = 300.0;
        break;
    case 5:
        eqn = 2; n = 5; debye = true; electronic = false; V0 = 25.206; K0 = 230.05; K0p = 4.142; mmol = mMg + mSi + 3 * mO;
        P0 = -11.2; Theta0 = 1000; gamma0 = 1.506; beta = 7.02469; gammainf = 1.14821; e0 = NAN; g = NAN; T0 = 300.0;
        break;
    case 6:
        eqn = 4; n = 5; debye = true; electronic = false; V0 = 24.73; K0 = 203; K0p = 5.35; mmol = mMg + mSi + 3 * mO;
        P0 = 0.0; Theta0 = 848; gamma0 = 1.47; beta = 2.7; gammainf = 0.93; e0 = NAN; g = NAN; T0 = 300.0;
        break;
    case 7:
        eqn = 0; n = 1; debye = false; electronic = false; V0 = 19.56; K0 = 9.5; K0p = 5.3; mmol = 18.01528; P0 = 0.0;
        Theta0 = NAN; gamma0 = NAN; beta = NAN; gammainf = NAN; e0 = NAN; g = NAN; T0 = 300.0;
        break;
    case 8:
        eqn = 0; n = 1; debye = false; electronic = false; V0 = 14.17; K0 = 14.01; K0p = 4; mmol = 18.01528; P0 = 0.0;
        Theta0 = NAN; gamma0 = NAN; beta = NAN; gammainf = NAN; e0 = NAN; g = NAN; T0 = 300.0;
        break;
    case 9:
        eqn = 0; n = 1; debye = false; electronic = false; V0 = 14.17; K0 = 14.05; K0p = 4; mmol = 18.01528; P0 = 0.0;
        Theta0 = NAN; gamma0 = NAN; beta = NAN; gammainf = NAN; e0 = NAN; g = NAN; T0 = 300.0;
        break;
    case 10:
        eqn = 0; n = 1; debye = false; electronic = false; V0 = 12.49; K0 = 20.15; K0p = 4; mmol = 18.01528; P0 = 0.0;
        Theta0 = NAN; gamma0 = NAN; beta = NAN; gammainf = NAN; e0 = NAN; g = NAN; T0 = 300.0;
        break;
    case 11:
        eqn = 2; n = 1; debye = false; electronic = false; V0 = 10.18; K0 = 50.52; K0p = 4.5; mmol = 18.01528; P0 = 0.0;
        Theta0 = NAN; gamma0 = NAN; beta = NAN; gammainf = NAN; e0 = NAN; g = NAN; T0 = 300.0;
        break;
    default:
        eqn = 0; n = 1; debye = true; electronic = false; V0 = NAN; K0 = NAN; K0p = NAN; mmol = NAN; P0 = 0.0;
        Theta0 = NAN; gamma0 = NAN; beta = NAN; gammainf = NAN; e0 = NAN; g = NAN; T0 = 300.0;
        break;
    }
    const double Kinfp = 2 * (gammainf + 1. / 6.);
    const bool b0 = (eqn == 0);
    const bool b1 = (eqn == 2);
    const bool b2 = !debye;
    const bool b3 = electronic;
    aad::ad<T> V = T(mmol) / rho;
    aad::ad<T> eta = T(V0) / V;
    aad::ad<T> Pcold;
    aad::ad<T> x;
    aad::ad<T> xb;
    aad::ad<T> gamma;
    aad::ad<T> Theta;
    aad::ad<T> y;
    aad::ad<T> Dy;
    aad::ad<T> Eth;
    aad::ad<T> y0;
    aad::ad<T> D0;
    aad::ad<T> Eth0;
    aad::ad<T> Pth;
    if (b0) {
        Pcold = T(P0) + T(1.5 * K0) * (aad::pow(eta, T(7. / 3.)) - aad::pow(eta, T(5. / 3.)))
                            * (T(1) + T(0.75 * (K0p - 4)) * (aad::pow(eta, T(2. / 3.)) - T(1)));
    } else if (b1) {
        Pcold = T(P0) + T(3 * K0) * aad::pow(eta, T(2. / 3.)) * (T(1) - aad::pow(eta, T(-1. / 3.)))
                            * aad::exp(T(1.5 * (K0p - 1)) * (T(1) - aad::pow(eta, T(-1. / 3.))));
    } else {
        Pcold = T(K0p * K0 / (Kinfp * Kinfp)) * (aad::pow(eta, T(Kinfp)) - T(1))
              - T((K0p - Kinfp) * K0 / Kinfp) * aad::log(eta);
    }
    if (b2) {
        out = +Pcold;
    } else {
        x = V / T(V0);
        xb = aad::pow(x, T(beta));
        gamma = T(gammainf) + T(gamma0 - gammainf) * xb;
        Theta = T(Theta0) * aad::pow(x, T(-gammainf)) * aad::exp(T((gamma0 - gammainf) / beta) * (T(1) - xb));
        y = Theta / Temp;
        Dy = debye3(y.v);
        Eth = T(3 * n * R) * Temp * Dy;
        y0 = Theta / T(T0);
        D0 = debye3(y0.v);
        Eth0 = T(3 * n * R * T0) * D0;
        if (b3) {
            Pth = T(1E-10) * gamma * (Eth - Eth0) / V
                + T(1.5E-16 * n * R * e0) * aad::pow(x, T(g)) * T(g) / V * (Temp * Temp - T(T0 * T0));
        } else {
            Pth = T(1E-10) * gamma * (Eth - Eth0) / V;
        }
        out = Pcold + Pth;
    }
    // ---- reverse sweep ----
    if (b2) {
        adj(out) = +Pcold;
    } else {
        adj(out) = Pcold + Pth;
        if (b3) {
            adj(Pth) = T(1E-10) * gamma * (Eth - Eth0) / V
                     + T(1.5E-16 * n * R * e0) * aad::pow(x, T(g)) * T(g) / V * (Temp * Temp - T(T0 * T0));
        } else {
            adj(Pth) = T(1E-10) * gamma * (Eth - Eth0) / V;
        }
        adj(Eth0) = T(3 * n * R * T0) * D0;
        debye3_adj(y0, D0);
        adj(y0) = Theta / T(T0);
        adj(Eth) = T(3 * n * R) * Temp * Dy;
        debye3_adj(y, Dy);
        adj(y) = Theta / Temp;
        adj(Theta) = T(Theta0) * aad::pow(x, T(-gammainf)) * aad::exp(T((gamma0 - gammainf) / beta) * (T(1) - xb));
        adj(gamma) = T(gammainf) + T(gamma0 - gammainf) * xb;
        adj(xb) = aad::pow(x, T(beta));
        adj(x) = V / T(V0);
    }
    if (b0) {
        adj(Pcold) = T(P0) + T(1.5 * K0) * (aad::pow(eta, T(7. / 3.)) - aad::pow(eta, T(5. / 3.)))
                                 * (T(1) + T(0.75 * (K0p - 4)) * (aad::pow(eta, T(2. / 3.)) - T(1)));
    } else if (b1) {
        adj(Pcold) = T(P0) + T(3 * K0) * aad::pow(eta, T(2. / 3.)) * (T(1) - aad::pow(eta, T(-1. / 3.)))
                                 * aad::exp(T(1.5 * (K0p - 1)) * (T(1) - aad::pow(eta, T(-1. / 3.))));
    } else {
        adj(Pcold) = T(K0p * K0 / (Kinfp * Kinfp)) * (aad::pow(eta, T(Kinfp)) - T(1))
                   - T((K0p - Kinfp) * K0 / Kinfp) * aad::log(eta);
    }
    adj(eta) = T(V0) / V;
    adj(V) = T(mmol) / rho;
}
