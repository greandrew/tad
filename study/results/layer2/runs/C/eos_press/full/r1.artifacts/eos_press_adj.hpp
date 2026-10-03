// src/adjoint/eos_press_adj.hpp — adjoint of src/forward/tierC/eos_press.hpp::eos_press (derived via derive-adjoint).
// The forward's temperature parameter `T` is named `Temp` here: `T` is the adjoint's scalar template parameter.
// phase is an R7 int in its forward position; the switch on it sets plain double/int/bool phase constants only
// (no differentiated statement), so it appears in the forward sweep only. The constants are declared without an
// initialiser and each is assigned exactly once in every case (R1); a case assigns the forward's initial value to
// each constant the forward leaves untouched there, and default: assigns all of them. The cold-curve chain (eqn) and the
// electronic term are source-level ifs on those constants: recorded once in b1, b2, b3 (R4), arms mirrored.
// Kinfp (a plain double constant of the Keane arm) is declared ahead of the chain so both sweeps see it.
// Composite: debye3 is called on values in the forward sweep (arguments z, z0 are SSA locals), debye3_adj mirrored.
#pragma once
#include <aad/aad.hpp>
#include "src/forward/tierC/debye3.hpp"
#include "src/adjoint/debye3_adj.hpp"

#include <cmath>   // NAN

template <class T>
AAD_HD void eos_press_adj(aad::ad<T>& rho, aad::ad<T>& Temp, int phase, aad::ad<T>& out) {
    // TBR: R, mFe, mSi, mMg, mO R7 constexpr constants; eqn, n, electronic, V0, K0, K0p, mmol, P0, Theta0, gamma0, beta, gammainf, e0, g, T0 plain R7 constants assigned once in every switch case (R1); Kinfp plain R7 constant; V (stmt 1) live; eta (stmt 2) live; b1, b2 recorded once from eqn, live (R4); Pcold (stmt 3) live; x (stmt 4) live; xb (stmt 5) live; gamma (stmt 6) live; Theta (stmt 7) live; z (stmt 8) live; D (stmt 9) live; Eth (stmt 10) live; z0 (stmt 11) live; D0 (stmt 12) live; Eth0 (stmt 13) live; b3 recorded once from electronic, live (R4); Pth (stmt 14) live
    // ARGS: rho private; Temp private
    // ---- forward sweep ----
    constexpr double R = 8.31446E7;
    constexpr double mFe = 55.845;
    constexpr double mSi = 28.0855;
    constexpr double mMg = 24.305;
    constexpr double mO = 15.999;
    int eqn;
    int n;
    bool electronic;
    double V0, K0, K0p, mmol, P0, Theta0, gamma0;
    double beta, gammainf, e0, g, T0;
    switch (phase) {
    case 0:
        eqn = 2; n = 1; electronic = false;
        V0 = mFe / 8.43; K0 = 177.7; K0p = 5.64; mmol = mFe; P0 = 0.0; Theta0 = 322; gamma0 = 2.09;
        beta = 1.01; gammainf = 0.0500; e0 = NAN; g = NAN; T0 = 300.0;
        break;
    case 1:
        eqn = 2; n = 1; electronic = true;
        V0 = 7.957; K0 = 83.7; K0p = 5.97; mmol = mFe; P0 = 1E-4; Theta0 = 263; gamma0 = 2.033;
        beta = 1.168; gammainf = 0; e0 = 198; g = 0.884; T0 = 1811;
        break;
    case 2:
        eqn = 0; n = 7; electronic = false;
        V0 = 43.67; K0 = 127.4; K0p = 4.3; mmol = 2 * mMg + mSi + 4 * mO; P0 = 0.0; Theta0 = 949; gamma0 = 1.066;
        beta = 2.225; gammainf = 0.0; e0 = NAN; g = NAN; T0 = 300.0;
        break;
    case 3:
        eqn = 0; n = 7; electronic = false;
        V0 = 40.54; K0 = 169.0; K0p = 4.14; mmol = 2 * mMg + mSi + 4 * mO; P0 = 0.0; Theta0 = 921; gamma0 = 1.185;
        beta = 2.10; gammainf = 0.0; e0 = NAN; g = NAN; T0 = 300.0;
        break;
    case 4:
        eqn = 0; n = 7; electronic = false;
        V0 = 39.5; K0 = 187.4; K0p = 3.98; mmol = 2 * mMg + mSi + 4 * mO; P0 = 0.0; Theta0 = 929; gamma0 = 1.21;
        beta = 1.35; gammainf = 0.0; e0 = NAN; g = NAN; T0 = 300.0;
        break;
    case 5:
        eqn = 2; n = 5; electronic = false;
        V0 = 25.206; K0 = 230.05; K0p = 4.142; mmol = mMg + mSi + 3 * mO; P0 = -11.2; Theta0 = 1000; gamma0 = 1.506;
        beta = 7.02469; gammainf = 1.14821; e0 = NAN; g = NAN; T0 = 300.0;
        break;
    case 6:
        eqn = 4; n = 5; electronic = false;
        V0 = 24.73; K0 = 203; K0p = 5.35; mmol = mMg + mSi + 3 * mO; P0 = 0.0; Theta0 = 848; gamma0 = 1.47;
        beta = 2.7; gammainf = 0.93; e0 = NAN; g = NAN; T0 = 300.0;
        break;
    default:
        eqn = 0; n = 1; electronic = false;
        V0 = NAN; K0 = NAN; K0p = NAN; mmol = NAN; P0 = 0.0; Theta0 = NAN; gamma0 = NAN;
        beta = NAN; gammainf = NAN; e0 = NAN; g = NAN; T0 = 300.0;
        break;
    }
    const double Kinfp = 2 * (gammainf + 1. / 6.);
    aad::ad<T> V = T(mmol) / rho;
    aad::ad<T> eta = T(V0) / V;
    const bool b1 = (eqn == 0);
    const bool b2 = (eqn == 2);
    aad::ad<T> Pcold;
    if (b1) {
        Pcold = T(P0) + T(1.5 * K0) * (aad::pow(eta, T(7. / 3.)) - aad::pow(eta, T(5. / 3.)))
                            * (T(1) + T(0.75 * (K0p - 4)) * (aad::pow(eta, T(2. / 3.)) - T(1)));
    } else if (b2) {
        Pcold = T(P0) + T(3 * K0) * aad::pow(eta, T(2. / 3.)) * (T(1) - aad::pow(eta, T(-1. / 3.)))
                            * aad::exp(T(1.5 * (K0p - 1)) * (T(1) - aad::pow(eta, T(-1. / 3.))));
    } else {
        Pcold = T(K0p * K0 / (Kinfp * Kinfp)) * (aad::pow(eta, T(Kinfp)) - T(1))
              - T((K0p - Kinfp) * K0 / Kinfp) * aad::log(eta);
    }
    aad::ad<T> x = V / T(V0);
    aad::ad<T> xb = aad::pow(x, T(beta));
    aad::ad<T> gamma = T(gammainf) + T(gamma0 - gammainf) * xb;
    aad::ad<T> Theta = T(Theta0) * aad::pow(x, T(-gammainf)) * aad::exp(T((gamma0 - gammainf) / beta) * (T(1) - xb));
    aad::ad<T> z = Theta / Temp;
    aad::ad<T> D = debye3<T>(z.v);
    aad::ad<T> Eth = T(3 * n * R) * Temp * D;
    aad::ad<T> z0 = Theta / T(T0);
    aad::ad<T> D0 = debye3<T>(z0.v);
    aad::ad<T> Eth0 = T(3 * n * R * T0) * D0;
    const bool b3 = (electronic);
    aad::ad<T> Pth;
    if (b3) {
        Pth = T(1E-10) * gamma * (Eth - Eth0) / V
            + T(1.5E-16 * n * R * e0) * aad::pow(x, T(g)) * T(g) / V * (Temp * Temp - T(T0 * T0));
    } else {
        Pth = T(1E-10) * gamma * (Eth - Eth0) / V;
    }
    out = Pcold + Pth;
    // ---- reverse sweep ----
    adj(out) = Pcold + Pth;
    if (b3) {
        adj(Pth) = T(1E-10) * gamma * (Eth - Eth0) / V
                 + T(1.5E-16 * n * R * e0) * aad::pow(x, T(g)) * T(g) / V * (Temp * Temp - T(T0 * T0));
    } else {
        adj(Pth) = T(1E-10) * gamma * (Eth - Eth0) / V;
    }
    adj(Eth0) = T(3 * n * R * T0) * D0;
    debye3_adj(z0, D0);
    adj(z0) = Theta / T(T0);
    adj(Eth) = T(3 * n * R) * Temp * D;
    debye3_adj(z, D);
    adj(z) = Theta / Temp;
    adj(Theta) = T(Theta0) * aad::pow(x, T(-gammainf)) * aad::exp(T((gamma0 - gammainf) / beta) * (T(1) - xb));
    adj(gamma) = T(gammainf) + T(gamma0 - gammainf) * xb;
    adj(xb) = aad::pow(x, T(beta));
    adj(x) = V / T(V0);
    if (b1) {
        adj(Pcold) = T(P0) + T(1.5 * K0) * (aad::pow(eta, T(7. / 3.)) - aad::pow(eta, T(5. / 3.)))
                                 * (T(1) + T(0.75 * (K0p - 4)) * (aad::pow(eta, T(2. / 3.)) - T(1)));
    } else if (b2) {
        adj(Pcold) = T(P0) + T(3 * K0) * aad::pow(eta, T(2. / 3.)) * (T(1) - aad::pow(eta, T(-1. / 3.)))
                                 * aad::exp(T(1.5 * (K0p - 1)) * (T(1) - aad::pow(eta, T(-1. / 3.))));
    } else {
        adj(Pcold) = T(K0p * K0 / (Kinfp * Kinfp)) * (aad::pow(eta, T(Kinfp)) - T(1))
                   - T((K0p - Kinfp) * K0 / Kinfp) * aad::log(eta);
    }
    adj(eta) = T(V0) / V;
    adj(V) = T(mmol) / rho;
}
