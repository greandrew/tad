#pragma once
/// @file
/// @brief Tier C: MAGRATHEA's equation of state P(ρ, T) for the seven default core and mantle phases and the
/// five ice phases of the legacy hydrosphere (port of `EOS::Press` with `BM3`, `Vinet`, `Keane`, `DebyeT` and
/// `Pth`). Registry hashes the marked region only.

// Derived from MAGRATHEA (https://github.com/Huang-CL/Magrathea), src/EOS.cpp and src/EOSlist.cpp.
// Copyright (c) 2022 Huang-CL. MIT License: see LICENSE-MAGRATHEA in this directory.

#include <aad/aad.hpp>
#include "src/forward/tierC/debye3.hpp"

#include <cmath>   // NAN

/// @brief Pressure @f$P(\rho, T) = P_{\rm cold}(\rho) + P_{\rm th}(\rho, T)@f$ in GPa of phase @p phase, as
/// MAGRATHEA's `EOS::Press` computes it.
///
/// With @f$V = m_{\rm mol}/\rho@f$ and @f$\eta = V_0/V@f$ the cold curve is, by phase,
/// - BM3 (Fo, Wds, Rwd, Ice Ih, Ice Dummy, Ice VI, Ice VII): @f$P_0 + \tfrac32 K_0(\eta^{7/3} - \eta^{5/3})(1 + \tfrac34(K_0' - 4)(\eta^{2/3} - 1))@f$;
/// - Vinet (Fe hcp, Fe liquid, Brg, Ice X): @f$P_0 + 3K_0\eta^{2/3}(1 - \eta^{-1/3})\exp(\tfrac32(K_0' - 1)(1 - \eta^{-1/3}))@f$;
/// - Keane (PPv): @f$\frac{K_0'K_0}{K_\infty'^2}(\eta^{K_\infty'} - 1) - \frac{(K_0' - K_\infty')K_0}{K_\infty'}\ln\eta@f$,
///   @f$K_\infty' = 2(\gamma_\infty + 1/6)@f$.
///
/// The thermal pressure is the Debye model of `EOS::Pth` with the Al'tshuler Grüneisen parameter
/// @f$\gamma = \gamma_\infty + (\gamma_0 - \gamma_\infty)x^\beta@f$, @f$x = V/V_0@f$, Debye temperature
/// @f$\Theta = \Theta_0 x^{-\gamma_\infty}\exp((\gamma_0 - \gamma_\infty)(1 - x^\beta)/\beta)@f$ and
/// @f$E_{\rm th}(T) = 3nRT\,D_3(\Theta/T)@f$ (`debye3`): @f$P_{\rm th} = 10^{-10}\gamma(E_{\rm th}(T) - E_{\rm th}(T_0))/V@f$,
/// plus, for Fe liquid, the electronic term @f$1.5\cdot10^{-16} n R e_0 x^g g (T^2 - T_0^2)/V@f$.
/// The ice phases (ids 7–11) have no thermal pressure: Ice Ih, the Ice Dummy and Ice X have no thermal
/// model, and for Ice VI and VII (thermal expansion representation) `EOS::Press` returns the pressure at
/// the reference temperature; their pressure is the cold curve alone and does not depend on @p T.
/// The parameters of each phase (MAGRATHEA's `EOSlist.cpp` rows) are constants of the function (R7);
/// the phase ids are listed at `magrathea_find_phase`. An id outside 0–11 gives NaN.
/// Device use: one thread per point, all arguments private, the phase tables uniform. The adjoint is
/// `eos_press_adj` (DESIGN.md §4).
/// @tparam S scalar type (`double`, `float`, `dual<T>`)
/// @param rho density in g/cm³, ρ > 0 (differentiated)
/// @param T temperature in K, T > 0 (differentiated)
/// @param phase phase id 0–11 (not differentiated)
/// @return pressure in GPa
// AAD-FORWARD-BEGIN eos_press
template <class S>
AAD_HD S eos_press(S rho, S T, int phase) {
    constexpr double R = 8.31446E7;   // gas constant, erg/(K mol)
    constexpr double mFe = 55.845;    // molar masses, g/mol
    constexpr double mSi = 28.0855;
    constexpr double mMg = 24.305;
    constexpr double mO = 15.999;
    // EOSlist.cpp parameters: eqn 0 BM3, 2 Vinet, 4 Keane; P0 in GPa, V0 in cm^3/mol, K0 in GPa
    int eqn = 0;
    int n = 1;
    bool debye = true;         // thermal types 6 and 7 (Debye thermal pressure); false for types 0 and 9
    bool electronic = false;   // thermal type 7 (e0, g given)
    double V0 = NAN, K0 = NAN, K0p = NAN, mmol = NAN, P0 = 0.0, Theta0 = NAN, gamma0 = NAN;
    double beta = NAN, gammainf = NAN, e0 = NAN, g = NAN, T0 = 300.0;
    switch (phase) {
    case 0:   // Fe hcp (Smith)
        eqn = 2; V0 = mFe / 8.43; K0 = 177.7; K0p = 5.64; mmol = mFe; Theta0 = 322; gamma0 = 2.09;
        beta = 1.01; gammainf = 0.0500; n = 1;
        break;
    case 1:   // Fe liquid (Dorogokupets)
        eqn = 2; V0 = 7.957; K0 = 83.7; K0p = 5.97; mmol = mFe; P0 = 1E-4; Theta0 = 263; gamma0 = 2.033;
        beta = 1.168; gammainf = 0; e0 = 198; g = 0.884; n = 1; T0 = 1811; electronic = true;
        break;
    case 2:   // Fo/Ol (Dorogokupets)
        eqn = 0; V0 = 43.67; K0 = 127.4; K0p = 4.3; mmol = 2 * mMg + mSi + 4 * mO; Theta0 = 949;
        gamma0 = 1.066; beta = 2.225; gammainf = 0.0; n = 7;
        break;
    case 3:   // Wds (Dorogokupets)
        eqn = 0; V0 = 40.54; K0 = 169.0; K0p = 4.14; mmol = 2 * mMg + mSi + 4 * mO; Theta0 = 921;
        gamma0 = 1.185; beta = 2.10; gammainf = 0.0; n = 7;
        break;
    case 4:   // Rwd (Dorogokupets)
        eqn = 0; V0 = 39.5; K0 = 187.4; K0p = 3.98; mmol = 2 * mMg + mSi + 4 * mO; Theta0 = 929;
        gamma0 = 1.21; beta = 1.35; gammainf = 0.0; n = 7;
        break;
    case 5:   // Brg (Oganov)
        eqn = 2; V0 = 25.206; K0 = 230.05; K0p = 4.142; mmol = mMg + mSi + 3 * mO; P0 = -11.2; Theta0 = 1000;
        gamma0 = 1.506; beta = 7.02469; gammainf = 1.14821; n = 5;
        break;
    case 6:   // Si PPv (Sakai)
        eqn = 4; V0 = 24.73; K0 = 203; K0p = 5.35; mmol = mMg + mSi + 3 * mO; Theta0 = 848; gamma0 = 1.47;
        beta = 2.7; gammainf = 0.93; n = 5;
        break;
    case 7:   // Ice Ih (Feistel & Wagner), isothermal (type 0)
        eqn = 0; V0 = 19.56; K0 = 9.5; K0p = 5.3; mmol = 18.01528; debye = false;
        break;
    case 8:   // Ice Dummy (Ice VI ExoPlex parameters), isothermal (type 0)
        eqn = 0; V0 = 14.17; K0 = 14.01; K0p = 4; mmol = 18.01528; debye = false;
        break;
    case 9:   // Ice VI (Bezacier), thermal expansion (type 9): pressure at T0
        eqn = 0; V0 = 14.17; K0 = 14.05; K0p = 4; mmol = 18.01528; debye = false;
        break;
    case 10:   // Ice VII (Bezacier), thermal expansion (type 9): pressure at T0
        eqn = 0; V0 = 12.49; K0 = 20.15; K0p = 4; mmol = 18.01528; debye = false;
        break;
    case 11:   // Ice X (Grande), isothermal (type 0)
        eqn = 2; V0 = 10.18; K0 = 50.52; K0p = 4.5; mmol = 18.01528; debye = false;
        break;
    default:
        break;
    }
    // cold curve (EOS::BM3, EOS::Vinet, EOS::Keane)
    const S V = S(mmol) / rho;
    const S eta = S(V0) / V;
    S Pcold;
    if (eqn == 0) {
        Pcold = S(P0) + S(1.5 * K0) * (aad::pow(eta, S(7. / 3.)) - aad::pow(eta, S(5. / 3.)))
                            * (S(1) + S(0.75 * (K0p - 4)) * (aad::pow(eta, S(2. / 3.)) - S(1)));
    } else if (eqn == 2) {
        Pcold = S(P0) + S(3 * K0) * aad::pow(eta, S(2. / 3.)) * (S(1) - aad::pow(eta, S(-1. / 3.)))
                            * aad::exp(S(1.5 * (K0p - 1)) * (S(1) - aad::pow(eta, S(-1. / 3.))));
    } else {
        const double Kinfp = 2 * (gammainf + 1. / 6.);
        Pcold = S(K0p * K0 / (Kinfp * Kinfp)) * (aad::pow(eta, S(Kinfp)) - S(1))
              - S((K0p - Kinfp) * K0 / Kinfp) * aad::log(eta);
    }
    if (!debye) {
        return Pcold;   // EOS::Press adds no thermal pressure for types 0 and 9
    }
    // thermal pressure (EOS::DebyeT, EOS::Pth), thermal types 6 and 7
    const S x = V / S(V0);
    const S xb = aad::pow(x, S(beta));
    const S gamma = S(gammainf) + S(gamma0 - gammainf) * xb;
    const S Theta = S(Theta0) * aad::pow(x, S(-gammainf)) * aad::exp(S((gamma0 - gammainf) / beta) * (S(1) - xb));
    const S Eth = S(3 * n * R) * T * debye3(Theta / T);
    const S Eth0 = S(3 * n * R * T0) * debye3(Theta / S(T0));
    S Pth;
    if (electronic) {
        Pth = S(1E-10) * gamma * (Eth - Eth0) / V
            + S(1.5E-16 * n * R * e0) * aad::pow(x, S(g)) * S(g) / V * (T * T - S(T0 * T0));
    } else {
        Pth = S(1E-10) * gamma * (Eth - Eth0) / V;
    }
    return Pcold + Pth;
}
// AAD-FORWARD-END eos_press
