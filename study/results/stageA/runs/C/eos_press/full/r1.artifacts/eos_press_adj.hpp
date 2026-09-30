// src/adjoint/eos_press_adj.hpp — adjoint of src/forward/tierC/eos_press.hpp::eos_press (derived via derive-adjoint).
// rho and the temperature are differentiated; phase is an R7 int in the same position. The forward's temperature
// parameter is named T, which would shadow the adjoint's template parameter T, so it is named Temp here (same
// position, same role). The forward's switch on phase only sets non-differentiated phase constants (R7); here each
// constant is a single const initialisation selected on phase (R1), with the forward's default-case values as the
// fallback (eqn 0, n 1, electronic false, P0 0.0, T0 300.0, NaN elsewhere). They keep the forward's own type double
// so every T(...) constant is bitwise the forward's S(...) constant (also for T = float); the switch contains no
// differentiated statement and so has no mirror. Kinfp (Keane arm only in the forward) is an R7 constant hoisted
// ahead of the branch so both sweeps' Keane arms read it. The cold-curve chain (eqn) and the electronic term are
// source-level branches recorded once in b1, b2, b3 (R4). The two debye3 calls are composite calls: debye3 on values
// in the forward sweep, debye3_adj at the mirrored positions.
#pragma once
#include <aad/aad.hpp>
#include "src/forward/tierC/debye3.hpp"
#include "src/adjoint/debye3_adj.hpp"

#include <cmath>   // NAN

template <class T>
AAD_HD void eos_press_adj(aad::ad<T>& rho, aad::ad<T>& Temp, int phase, aad::ad<T>& out) {
    // TBR: b1 recorded (R4); b2 recorded (R4); b3 recorded (R4); V (stmt 1) live; eta (stmt 2) live; Pcold (stmt 3) live; x (stmt 4) live; xb (stmt 5) live; gamma (stmt 6) live; Theta (stmt 7) live; u1 (stmt 8) live; D1 (stmt 9) live; Eth (stmt 10) live; u0 (stmt 11) live; D0 (stmt 12) live; Eth0 (stmt 13) live; Pth (stmt 14) live
    // ARGS: rho private; Temp private
    // ---- forward sweep ----
    constexpr double R = 8.31446E7;
    constexpr double mFe = 55.845;
    constexpr double mSi = 28.0855;
    constexpr double mMg = 24.305;
    constexpr double mO = 15.999;
    const int eqn = (phase == 6) ? 4 : (phase == 0 || phase == 1 || phase == 5) ? 2 : 0;
    const int n = (phase == 2 || phase == 3 || phase == 4) ? 7 : (phase == 5 || phase == 6) ? 5 : 1;
    const bool electronic = (phase == 1);
    const double V0 = phase == 0 ? mFe / 8.43 : phase == 1 ? 7.957 : phase == 2 ? 43.67 : phase == 3 ? 40.54
                    : phase == 4 ? 39.5 : phase == 5 ? 25.206 : phase == 6 ? 24.73 : double(NAN);
    const double K0 = phase == 0 ? 177.7 : phase == 1 ? 83.7 : phase == 2 ? 127.4 : phase == 3 ? 169.0
                    : phase == 4 ? 187.4 : phase == 5 ? 230.05 : phase == 6 ? 203.0 : double(NAN);
    const double K0p = phase == 0 ? 5.64 : phase == 1 ? 5.97 : phase == 2 ? 4.3 : phase == 3 ? 4.14
                     : phase == 4 ? 3.98 : phase == 5 ? 4.142 : phase == 6 ? 5.35 : double(NAN);
    const double mmol = (phase == 0 || phase == 1) ? mFe
                      : (phase == 2 || phase == 3 || phase == 4) ? 2 * mMg + mSi + 4 * mO
                      : (phase == 5 || phase == 6) ? mMg + mSi + 3 * mO : double(NAN);
    const double P0 = phase == 1 ? 1E-4 : phase == 5 ? -11.2 : 0.0;
    const double Theta0 = phase == 0 ? 322.0 : phase == 1 ? 263.0 : phase == 2 ? 949.0 : phase == 3 ? 921.0
                        : phase == 4 ? 929.0 : phase == 5 ? 1000.0 : phase == 6 ? 848.0 : double(NAN);
    const double gamma0 = phase == 0 ? 2.09 : phase == 1 ? 2.033 : phase == 2 ? 1.066 : phase == 3 ? 1.185
                        : phase == 4 ? 1.21 : phase == 5 ? 1.506 : phase == 6 ? 1.47 : double(NAN);
    const double beta = phase == 0 ? 1.01 : phase == 1 ? 1.168 : phase == 2 ? 2.225 : phase == 3 ? 2.10
                      : phase == 4 ? 1.35 : phase == 5 ? 7.02469 : phase == 6 ? 2.7 : double(NAN);
    const double gammainf = phase == 0 ? 0.0500 : (phase >= 1 && phase <= 4) ? 0.0 : phase == 5 ? 1.14821
                          : phase == 6 ? 0.93 : double(NAN);
    const double e0 = phase == 1 ? 198.0 : double(NAN);
    const double g = phase == 1 ? 0.884 : double(NAN);
    const double T0 = phase == 1 ? 1811.0 : 300.0;
    const double Kinfp = 2 * (gammainf + 1. / 6.);
    const bool b1 = (eqn == 0);
    const bool b2 = (eqn == 2);
    const bool b3 = electronic;
    aad::ad<T> V = T(mmol) / rho;
    aad::ad<T> eta = T(V0) / V;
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
    aad::ad<T> u1 = Theta / Temp;
    aad::ad<T> D1 = debye3(u1.v);
    aad::ad<T> Eth = T(3 * n * R) * Temp * D1;
    aad::ad<T> u0 = Theta / T(T0);
    aad::ad<T> D0 = debye3(u0.v);
    aad::ad<T> Eth0 = T(3 * n * R * T0) * D0;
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
    debye3_adj(u0, D0);
    adj(u0) = Theta / T(T0);
    adj(Eth) = T(3 * n * R) * Temp * D1;
    debye3_adj(u1, D1);
    adj(u1) = Theta / Temp;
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
