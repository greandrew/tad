#pragma once
/// @file
/// @brief Tier C: MAGRATHEA's adiabatic temperature gradient dT/dm (port of `EOS::dTdm` with
/// `EOS::dTdV_S` and `EOS::gamma` for the Debye phases). Registry hashes the marked region only.

// Derived from MAGRATHEA (https://github.com/Huang-CL/Magrathea), src/EOS.cpp and src/EOSlist.cpp.
// Copyright (c) 2022 Huang-CL. MIT License: see LICENSE-MAGRATHEA in this directory.

#include <aad/aad.hpp>
#include "src/forward/tierC/eos_dP.hpp"

#include <cmath>   // NAN

/// @brief Temperature gradient along the adiabat with respect to enclosed mass, in K/g, of phase
/// @p phase at radius @p r: @f$\frac{dT}{dm} = \frac{10^{-10}\,(dT/dV)_S\,G m / (4\pi r^4)}
/// {(\rho/V)\,\partial P/\partial\rho|_T - (dT/dV)_S\,\partial P/\partial T|_\rho}@f$.
///
/// @f$V = m_{\rm mol}/\rho@f$, @f$(dT/dV)_S = -\gamma T/V@f$ with the Al'tshuler Grüneisen parameter
/// @f$\gamma = \gamma_\infty + (\gamma_0 - \gamma_\infty)(V/V_0)^\beta@f$, and the two partial derivatives
/// from `eos_dP` in closed form (MAGRATHEA differentiates numerically in `pPprho_T`, `pPpT_rho`). At @f$r < 1@f$ cm (the centre, a 0/0 limit)
/// the result is 0. MAGRATHEA also passes the pressure, which the Debye phases do not use; it is not an
/// argument here. The phase parameters are constants of the function (R7). G = 6.67384·10⁻⁸ and
/// π = 3.14159265359 are MAGRATHEA's constants.
/// Device use: one thread per point, all arguments private, constants uniform. The adjoint is
/// `eos_dTdm_adj` (DESIGN.md §4).
/// @tparam S scalar type (`double`, `float`, `dual<T>`)
/// @param m enclosed mass in g (differentiated)
/// @param r radius in cm, r ≥ 0 (differentiated)
/// @param rho density in g/cm³, ρ > 0 (differentiated)
/// @param T temperature in K, T > 0 (differentiated)
/// @param phase phase id 0–6 (not differentiated)
/// @return dT/dm in K/g
// AAD-FORWARD-BEGIN eos_dTdm
template <class S>
AAD_HD S eos_dTdm(S m, S r, S rho, S T, int phase) {
    constexpr double pi = 3.14159265359;   // MAGRATHEA define.h
    constexpr double G = 6.67384E-8;       // cgs
    constexpr double mFe = 55.845;         // molar masses, g/mol
    constexpr double mSi = 28.0855;
    constexpr double mMg = 24.305;
    constexpr double mO = 15.999;
    double mmol = NAN, V0 = NAN, gamma0 = NAN, beta = NAN, gammainf = NAN;   // EOSlist.cpp
    switch (phase) {
    case 0: mmol = mFe; V0 = mFe / 8.43; gamma0 = 2.09; beta = 1.01; gammainf = 0.0500; break;
    case 1: mmol = mFe; V0 = 7.957; gamma0 = 2.033; beta = 1.168; gammainf = 0; break;
    case 2: mmol = 2 * mMg + mSi + 4 * mO; V0 = 43.67; gamma0 = 1.066; beta = 2.225; gammainf = 0.0; break;
    case 3: mmol = 2 * mMg + mSi + 4 * mO; V0 = 40.54; gamma0 = 1.185; beta = 2.10; gammainf = 0.0; break;
    case 4: mmol = 2 * mMg + mSi + 4 * mO; V0 = 39.5; gamma0 = 1.21; beta = 1.35; gammainf = 0.0; break;
    case 5: mmol = mMg + mSi + 3 * mO; V0 = 25.206; gamma0 = 1.506; beta = 7.02469; gammainf = 1.14821; break;
    case 6: mmol = mMg + mSi + 3 * mO; V0 = 24.73; gamma0 = 1.47; beta = 2.7; gammainf = 0.93; break;
    default: break;
    }
    const S V = S(mmol) / rho;
    const S gamma = S(gammainf) + S(gamma0 - gammainf) * aad::pow(V / S(V0), S(beta));
    const S dTdV = -gamma * T / V;
    if (r < S(1)) {
        return S(0);
    }
    return S(1E-10) * dTdV * S(G) * m / (S(4 * pi) * aad::pow(r, S(4)))
         / (rho / V * eos_dP(rho, T, phase, 0) - dTdV * eos_dP(rho, T, phase, 1));
}
// AAD-FORWARD-END eos_dTdm
