// src/adjoint/eos_dTdm_adj.hpp — adjoint of src/forward/tierC/eos_dTdm.hpp::eos_dTdm (derived via derive-adjoint).
// m, r, rho and the temperature are differentiated; phase is an R7 control integer in the same position. The forward's
// temperature parameter T is renamed Temp here (T is the adjoint's scalar template parameter). The phase table is R7
// (plain double, the forward's type), in SSA form: every switch arm, default included, assigns every table local exactly
// once with the forward's value (NAN, the forward's initialiser, in the default arm). The branch r < 1 is recorded once
// in b0 (R4). The two eos_dP calls inside the forward's return expression are hoisted into the SSA locals dP0 (wrt 0)
// and dP1 (wrt 1), declared ahead of the branch and assigned once in its r >= 1 arm; eos_dP is called on values in the
// forward sweep and eos_dP_adj at the mirrored position (composite call, §4).
#pragma once
#include <aad/aad.hpp>
#include "src/forward/tierC/eos_dP.hpp"
#include "src/adjoint/eos_dP_adj.hpp"

#include <cmath>   // NAN

template <class T>
AAD_HD void eos_dTdm_adj(aad::ad<T>& m, aad::ad<T>& r, aad::ad<T>& rho, aad::ad<T>& Temp, int phase, aad::ad<T>& out) {
    // TBR: pi (stmt 1) R7 constant; G (stmt 2) R7 constant; mFe (stmt 3) R7 constant; mSi (stmt 4) R7 constant; mMg (stmt 5) R7 constant; mO (stmt 6) R7 constant; mmol (stmt 7) R7 constant; V0 (stmt 7) R7 constant; gamma0 (stmt 7) R7 constant; beta (stmt 7) R7 constant; gammainf (stmt 7) R7 constant; V (stmt 8) live; gamma (stmt 9) live; dTdV (stmt 10) live; b0 (stmt 11) recorded once (R4); dP0 (stmt 13) live; dP1 (stmt 14) live
    // ARGS: m private; r private; rho private; Temp private
    // ---- forward sweep ----
    constexpr double pi = 3.14159265359;
    constexpr double G = 6.67384E-8;
    constexpr double mFe = 55.845;
    constexpr double mSi = 28.0855;
    constexpr double mMg = 24.305;
    constexpr double mO = 15.999;
    double mmol, V0, gamma0, beta, gammainf;
    switch (phase) {
    case 0: mmol = mFe; V0 = mFe / 8.43; gamma0 = 2.09; beta = 1.01; gammainf = 0.0500; break;
    case 1: mmol = mFe; V0 = 7.957; gamma0 = 2.033; beta = 1.168; gammainf = 0; break;
    case 2: mmol = 2 * mMg + mSi + 4 * mO; V0 = 43.67; gamma0 = 1.066; beta = 2.225; gammainf = 0.0; break;
    case 3: mmol = 2 * mMg + mSi + 4 * mO; V0 = 40.54; gamma0 = 1.185; beta = 2.10; gammainf = 0.0; break;
    case 4: mmol = 2 * mMg + mSi + 4 * mO; V0 = 39.5; gamma0 = 1.21; beta = 1.35; gammainf = 0.0; break;
    case 5: mmol = mMg + mSi + 3 * mO; V0 = 25.206; gamma0 = 1.506; beta = 7.02469; gammainf = 1.14821; break;
    case 6: mmol = mMg + mSi + 3 * mO; V0 = 24.73; gamma0 = 1.47; beta = 2.7; gammainf = 0.93; break;
    default: mmol = NAN; V0 = NAN; gamma0 = NAN; beta = NAN; gammainf = NAN; break;
    }
    aad::ad<T> V = T(mmol) / rho;
    aad::ad<T> gamma = T(gammainf) + T(gamma0 - gammainf) * aad::pow(V / T(V0), T(beta));
    aad::ad<T> dTdV = -gamma * Temp / V;
    const bool b0 = (r.v < T(1));
    aad::ad<T> dP0;
    aad::ad<T> dP1;
    if (b0) {
        out = T(0);
    } else {
        dP0 = eos_dP(rho.v, Temp.v, phase, 0);
        dP1 = eos_dP(rho.v, Temp.v, phase, 1);
        out = T(1E-10) * dTdV * T(G) * m / (T(4 * pi) * aad::pow(r, T(4))) / (rho / V * dP0 - dTdV * dP1);
    }
    // ---- reverse sweep ----
    if (b0) {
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
