// src/adjoint/eos_dTdm_adj.hpp — adjoint of src/forward/tierC/eos_dTdm.hpp::eos_dTdm (derived via derive-adjoint).
// m, r, rho and the temperature are differentiated; phase is an R7 control integer in the same position. The forward's
// temperature parameter T is renamed Temp here (T is the adjoint's scalar template parameter). The phase table is R7
// (plain double/int, the forward's types), in SSA form: every switch arm, default included, assigns every table local
// exactly once with the forward's value (its initialiser where the forward's case does not override it). The forward's
// in-place overwrite of alphaP0 is SSA-renamed: its first value S(alpha0 + alpha1 * T0) is a constant, hence the plain T
// alphaP0_0 (R7, hoisted ahead of the branches so both sweeps see it), and the conditional overwrite is alphaP0_1,
// assigned once per arm of the recorded T > T0 test. The branches on thermal, T > T0 and r < 1 are recorded once in
// b0..b3 (R4), all four ahead of the branches (the predicates read only R7 constants and input values); the forward's
// early returns are the if / else chain on b0, b1 and b3, every path assigning out once. Branch-local ad<T> are declared
// ahead of the branches and assigned once in their arm. eos_dP is called on values in the forward sweep (dP0, dP1) and
// eos_dP_adj at the mirrored positions (composite call, §4).
#pragma once
#include <aad/aad.hpp>
#include "src/forward/tierC/eos_dP.hpp"
#include "src/adjoint/eos_dP_adj.hpp"

#include <cmath>   // NAN

template <class T>
AAD_HD void eos_dTdm_adj(aad::ad<T>& m, aad::ad<T>& r, aad::ad<T>& rho, aad::ad<T>& Temp, int phase, aad::ad<T>& out) {
    // TBR: alphaP0_0 (stmt 3) R7 constant, live; b0 (stmt 4) recorded once from thermal, live (R4); b1 (stmt 5) recorded once from thermal, live (R4); b2 (stmt 6) recorded once from Temp.v, live (R4); b3 (stmt 7) recorded once from r.v, live (R4); alphaP0_1 (stmt 9, one per arm) live on the b1 arm; alpha (stmt 10) live on the b1 arm; cp (stmt 11) live on the b1 arm; V (stmt 13) live; gamma (stmt 14) live; dTdV (stmt 15) live; dP0 (stmt 17) live on the !b3 arm; dP1 (stmt 18) live on the !b3 arm
    // ARGS: m private; r private; rho private; Temp private
    // ---- forward sweep ----
    constexpr double pi = 3.14159265359;
    constexpr double G = 6.67384E-8;
    constexpr double mFe = 55.845;
    constexpr double mSi = 28.0855;
    constexpr double mMg = 24.305;
    constexpr double mO = 15.999;
    double mmol, V0, gamma0, beta, gammainf;
    int thermal;
    double T0, alpha0, alpha1, cp_a, cp_b, cp_c;
    switch (phase) {
    case 0:
        mmol = mFe; V0 = mFe / 8.43; gamma0 = 2.09; beta = 1.01; gammainf = 0.0500; thermal = 6;
        T0 = 300.0; alpha0 = NAN; alpha1 = 0.0; cp_a = NAN; cp_b = 0.0; cp_c = 0.0;
        break;
    case 1:
        mmol = mFe; V0 = 7.957; gamma0 = 2.033; beta = 1.168; gammainf = 0; thermal = 6;
        T0 = 300.0; alpha0 = NAN; alpha1 = 0.0; cp_a = NAN; cp_b = 0.0; cp_c = 0.0;
        break;
    case 2:
        mmol = 2 * mMg + mSi + 4 * mO; V0 = 43.67; gamma0 = 1.066; beta = 2.225; gammainf = 0.0; thermal = 6;
        T0 = 300.0; alpha0 = NAN; alpha1 = 0.0; cp_a = NAN; cp_b = 0.0; cp_c = 0.0;
        break;
    case 3:
        mmol = 2 * mMg + mSi + 4 * mO; V0 = 40.54; gamma0 = 1.185; beta = 2.10; gammainf = 0.0; thermal = 6;
        T0 = 300.0; alpha0 = NAN; alpha1 = 0.0; cp_a = NAN; cp_b = 0.0; cp_c = 0.0;
        break;
    case 4:
        mmol = 2 * mMg + mSi + 4 * mO; V0 = 39.5; gamma0 = 1.21; beta = 1.35; gammainf = 0.0; thermal = 6;
        T0 = 300.0; alpha0 = NAN; alpha1 = 0.0; cp_a = NAN; cp_b = 0.0; cp_c = 0.0;
        break;
    case 5:
        mmol = mMg + mSi + 3 * mO; V0 = 25.206; gamma0 = 1.506; beta = 7.02469; gammainf = 1.14821; thermal = 6;
        T0 = 300.0; alpha0 = NAN; alpha1 = 0.0; cp_a = NAN; cp_b = 0.0; cp_c = 0.0;
        break;
    case 6:
        mmol = mMg + mSi + 3 * mO; V0 = 24.73; gamma0 = 1.47; beta = 2.7; gammainf = 0.93; thermal = 6;
        T0 = 300.0; alpha0 = NAN; alpha1 = 0.0; cp_a = NAN; cp_b = 0.0; cp_c = 0.0;
        break;
    case 7:
        mmol = NAN; V0 = NAN; gamma0 = NAN; beta = NAN; gammainf = NAN; thermal = 0;
        T0 = 300.0; alpha0 = NAN; alpha1 = 0.0; cp_a = NAN; cp_b = 0.0; cp_c = 0.0;
        break;
    case 8:
        mmol = NAN; V0 = NAN; gamma0 = NAN; beta = NAN; gammainf = NAN; thermal = 0;
        T0 = 300.0; alpha0 = NAN; alpha1 = 0.0; cp_a = NAN; cp_b = 0.0; cp_c = 0.0;
        break;
    case 9:
        mmol = NAN; V0 = NAN; gamma0 = NAN; beta = NAN; gammainf = NAN; thermal = 9;
        T0 = 300.0; alpha0 = 146.; alpha1 = 0.0; cp_a = 2.6; cp_b = 0.0; cp_c = 0.0;
        break;
    case 10:
        mmol = NAN; V0 = NAN; gamma0 = NAN; beta = NAN; gammainf = NAN; thermal = 9;
        T0 = 300.0; alpha0 = 115.8; alpha1 = 0.0; cp_a = 2.3; cp_b = 0.0; cp_c = 0.0;
        break;
    case 11:
        mmol = NAN; V0 = NAN; gamma0 = NAN; beta = NAN; gammainf = NAN; thermal = 0;
        T0 = 300.0; alpha0 = NAN; alpha1 = 0.0; cp_a = NAN; cp_b = 0.0; cp_c = 0.0;
        break;
    default:
        mmol = NAN; V0 = NAN; gamma0 = NAN; beta = NAN; gammainf = NAN; thermal = 6;
        T0 = 300.0; alpha0 = NAN; alpha1 = 0.0; cp_a = NAN; cp_b = 0.0; cp_c = 0.0;
        break;
    }
    const T alphaP0_0 = T(alpha0 + alpha1 * T0);
    const bool b0 = (thermal == 0);
    const bool b1 = (thermal == 9);
    const bool b2 = (Temp.v > T(T0));
    const bool b3 = (r.v < T(1));
    aad::ad<T> alphaP0_1;
    aad::ad<T> alpha;
    aad::ad<T> cp;
    aad::ad<T> V;
    aad::ad<T> gamma;
    aad::ad<T> dTdV;
    aad::ad<T> dP0;
    aad::ad<T> dP1;
    if (b0) {
        out = T(0);
    } else if (b1) {
        if (b2) {
            alphaP0_1 = T(alpha0) + T(alpha1) * Temp;
        } else {
            alphaP0_1 = alphaP0_0;
        }
        alpha = T(1E-6) * alphaP0_1;
        cp = T(cp_a) + T(cp_b) * Temp - T(cp_c) / (Temp * Temp);
        out = T(-1E-7) * (alpha * Temp * T(G) * m) / (T(4 * pi) * aad::pow(r, T(4)) * rho * cp);
    } else {
        V = T(mmol) / rho;
        gamma = T(gammainf) + T(gamma0 - gammainf) * aad::pow(V / T(V0), T(beta));
        dTdV = -gamma * Temp / V;
        if (b3) {
            out = T(0);
        } else {
            dP0 = eos_dP(rho.v, Temp.v, phase, 0);
            dP1 = eos_dP(rho.v, Temp.v, phase, 1);
            out = T(1E-10) * dTdV * T(G) * m / (T(4 * pi) * aad::pow(r, T(4))) / (rho / V * dP0 - dTdV * dP1);
        }
    }
    // ---- reverse sweep ----
    if (b0) {
        adj(out) = T(0);
    } else if (b1) {
        adj(out) = T(-1E-7) * (alpha * Temp * T(G) * m) / (T(4 * pi) * aad::pow(r, T(4)) * rho * cp);
        adj(cp) = T(cp_a) + T(cp_b) * Temp - T(cp_c) / (Temp * Temp);
        adj(alpha) = T(1E-6) * alphaP0_1;
        if (b2) {
            adj(alphaP0_1) = T(alpha0) + T(alpha1) * Temp;
        } else {
            adj(alphaP0_1) = alphaP0_0;
        }
    } else {
        if (b3) {
            adj(out) = T(0);
        } else {
            adj(out) = T(1E-10) * dTdV * T(G) * m / (T(4 * pi) * aad::pow(r, T(4))) / (rho / V * dP0 - dTdV * dP1);
            eos_dP_adj(rho, Temp, phase, 1, dP1);
            eos_dP_adj(rho, Temp, phase, 0, dP0);
        }
        adj(dTdV) = -gamma * Temp / V;
        adj(gamma) = T(gammainf) + T(gamma0 - gammainf) * aad::pow(V / T(V0), T(beta));
        adj(V) = T(mmol) / rho;
    }
}
