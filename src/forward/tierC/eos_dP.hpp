#pragma once
/// @file
/// @brief Tier C: analytic partial derivatives ∂P/∂ρ|_T and ∂P/∂T|_ρ of MAGRATHEA's equation of state
/// (`eos_press`), replacing MAGRATHEA's numerical partials (`gsl_deriv_central` in `dP_EOS`,
/// `EOS::pPprho_T`, `EOS::pPpT_rho`). Registry hashes the marked region only.

// Derived from MAGRATHEA (https://github.com/Huang-CL/Magrathea), src/EOS.cpp and src/EOSlist.cpp.
// Copyright (c) 2022 Huang-CL. MIT License: see LICENSE-MAGRATHEA in this directory.

#include <aad/aad.hpp>
#include "src/forward/tierC/debye3.hpp"

#include <cmath>   // NAN

/// @brief Partial derivative of the pressure of `eos_press` with respect to density at constant
/// temperature (@p wrt = 0) or to temperature at constant density (@p wrt = 1), in closed form.
///
/// MAGRATHEA obtains these by central differences (`gsl_deriv_central`, steps 10⁻⁴ g/cm³ and 10⁻² K);
/// this function differentiates the same equation of state analytically, a documented modification of
/// MAGRATHEA. With @f$V = m_{\rm mol}/\rho@f$, @f$\eta = V_0/V@f$ (@f$d\eta/d\rho = \eta/\rho@f$) and @f$x = V/V_0@f$
/// (@f$dx/d\rho = -x/\rho@f$):
/// - cold curve: BM3 @f$\tfrac32K_0[(\tfrac73\eta^{4/3} - \tfrac53\eta^{2/3})(1 + c(\eta^{2/3} - 1)) +
///   (\eta^{7/3} - \eta^{5/3})\,\tfrac23c\,\eta^{-1/3}]@f$, @f$c = \tfrac34(K_0' - 4)@f$; Vinet with @f$u = \eta^{-1/3}@f$:
///   @f$dP/du = 3K_0e^{a(1-u)}[-2u^{-3}(1-u) - u^{-2} - a\,u^{-2}(1-u)]@f$, @f$a = \tfrac32(K_0' - 1)@f$,
///   @f$du/d\eta = -\tfrac13u^4@f$; Keane @f$c_1K_\infty'\eta^{K_\infty'-1} - c_2/\eta@f$;
/// - Debye thermal pressure @f$P_{\rm th} = 10^{-10}\gamma\,(E_{\rm th}(T) - E_{\rm th}(T_0))/V@f$ with
///   @f$d\gamma/dx = (\gamma_0 - \gamma_\infty)\beta x^{\beta-1}@f$, @f$d\Theta/dx = -\gamma\Theta/x@f$,
///   @f$\partial E_{\rm th}/\partial\Theta = 3nR\,D_3'(\Theta/T)@f$, @f$\partial E_{\rm th}/\partial T = 3nR\,(D_3(y) - y D_3'(y))@f$,
///   @f$y = \Theta/T@f$, and @f$D_3'(y) = 3/(e^y - 1) - 3D_3(y)/y@f$ (`debye3`); for Fe liquid also the
///   electronic term @f$1.5\cdot10^{-16}nRe_0g\,x^g(T^2 - T_0^2)/V@f$.
/// The ice phases (ids 7–11) have no thermal pressure (see `eos_press`): ∂P/∂ρ is the cold curve's
/// alone and ∂P/∂T is exactly 0.
/// The phase parameters are the rows of `eos_press` (R7 constants); an id outside 0–11 gives NaN.
/// Device use: one thread per point, all arguments private, the phase tables uniform. The adjoint is
/// `eos_dP_adj` (DESIGN.md §4).
/// @tparam S scalar type (`double`, `float`, `dual<T>`)
/// @param rho density in g/cm³, ρ > 0 (differentiated)
/// @param T temperature in K, T > 0 (differentiated)
/// @param phase phase id 0–11 (not differentiated)
/// @param wrt 0: ∂P/∂ρ at constant T; 1: ∂P/∂T at constant ρ (not differentiated)
/// @return ∂P/∂ρ in GPa·cm³/g (@p wrt = 0) or ∂P/∂T in GPa/K (@p wrt = 1)
// AAD-FORWARD-BEGIN eos_dP
template <class S>
AAD_HD S eos_dP(S rho, S T, int phase, int wrt) {
    constexpr double R = 8.31446E7;   // gas constant, erg/(K mol)
    constexpr double mFe = 55.845;    // molar masses, g/mol
    constexpr double mSi = 28.0855;
    constexpr double mMg = 24.305;
    constexpr double mO = 15.999;
    // EOSlist.cpp parameters, as in eos_press: eqn 0 BM3, 2 Vinet, 4 Keane; V0 in cm^3/mol, K0 in GPa
    int eqn = 0;
    int n = 1;
    bool debye = true;         // thermal types 6 and 7 (Debye thermal pressure); false for types 0 and 9
    bool electronic = false;   // thermal type 7 (e0, g given)
    double V0 = NAN, K0 = NAN, K0p = NAN, mmol = NAN, Theta0 = NAN, gamma0 = NAN;
    double beta = NAN, gammainf = NAN, e0 = NAN, g = NAN, T0 = 300.0;
    switch (phase) {
    case 0:   // Fe hcp (Smith)
        eqn = 2; V0 = mFe / 8.43; K0 = 177.7; K0p = 5.64; mmol = mFe; Theta0 = 322; gamma0 = 2.09;
        beta = 1.01; gammainf = 0.0500; n = 1;
        break;
    case 1:   // Fe liquid (Dorogokupets)
        eqn = 2; V0 = 7.957; K0 = 83.7; K0p = 5.97; mmol = mFe; Theta0 = 263; gamma0 = 2.033;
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
        eqn = 2; V0 = 25.206; K0 = 230.05; K0p = 4.142; mmol = mMg + mSi + 3 * mO; Theta0 = 1000;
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
    case 9:   // Ice VI (Bezacier), thermal expansion (type 9)
        eqn = 0; V0 = 14.17; K0 = 14.05; K0p = 4; mmol = 18.01528; debye = false;
        break;
    case 10:   // Ice VII (Bezacier), thermal expansion (type 9)
        eqn = 0; V0 = 12.49; K0 = 20.15; K0p = 4; mmol = 18.01528; debye = false;
        break;
    case 11:   // Ice X (Grande), isothermal (type 0)
        eqn = 2; V0 = 10.18; K0 = 50.52; K0p = 4.5; mmol = 18.01528; debye = false;
        break;
    default:
        break;
    }
    const S V = S(mmol) / rho;
    const S x = V / S(V0);
    if (wrt == 0) {
        // cold curve: dP/deta, then deta/drho = eta/rho
        const S eta = S(V0) / V;
        S dPc_deta;
        if (eqn == 0) {
            const double c = 0.75 * (K0p - 4);
            const S e23 = aad::pow(eta, S(2. / 3.));
            dPc_deta = S(1.5 * K0) * ((S(7. / 3.) * aad::pow(eta, S(4. / 3.)) - S(5. / 3.) * e23) * (S(1) + S(c) * (e23 - S(1)))
                                      + (aad::pow(eta, S(7. / 3.)) - aad::pow(eta, S(5. / 3.))) * S(2. / 3. * c) * aad::pow(eta, S(-1. / 3.)));
        } else if (eqn == 2) {
            const double a = 1.5 * (K0p - 1);
            const S u = aad::pow(eta, S(-1. / 3.));
            const S dPc_du = S(3 * K0) * aad::exp(S(a) * (S(1) - u))
                           * (S(-2) * (S(1) - u) / (u * u * u) - S(1) / (u * u) - S(a) * (S(1) - u) / (u * u));
            dPc_deta = dPc_du * (S(-1. / 3.) * u * u * u * u);
        } else {
            const double Kinfp = 2 * (gammainf + 1. / 6.);
            dPc_deta = S(K0p * K0 / (Kinfp * Kinfp) * Kinfp) * aad::pow(eta, S(Kinfp - 1)) - S((K0p - Kinfp) * K0 / Kinfp) / eta;
        }
        if (!debye) {
            return dPc_deta * eta / rho;   // no thermal pressure
        }
        const S xb = aad::pow(x, S(beta));
        const S gamma = S(gammainf) + S(gamma0 - gammainf) * xb;
        const S Theta = S(Theta0) * aad::pow(x, S(-gammainf)) * aad::exp(S((gamma0 - gammainf) / beta) * (S(1) - xb));
        const S y = Theta / T;
        const S Dy = debye3(y);
        const S Dpy = S(3) / aad::expm1(y) - S(3) * Dy / y;   // D3'(y)
        // thermal pressure as a function of x = V/V0 at constant T: Pth = 1e-10 gamma dE / (x V0)
        const S Eth = S(3 * n * R) * T * Dy;
        const S y0 = Theta / S(T0);
        const S D0 = debye3(y0);
        const S Eth0 = S(3 * n * R * T0) * D0;
        const S dE = Eth - Eth0;
        const S Dp0 = S(3) / aad::expm1(y0) - S(3) * D0 / y0;
        const S dgamma_dx = S((gamma0 - gammainf) * beta) * xb / x;
        const S dTheta_dx = -gamma * Theta / x;
        const S ddE_dx = S(3 * n * R) * (Dpy - Dp0) * dTheta_dx;
        S dPth_dx = S(1E-10) * ((dgamma_dx * dE + gamma * ddE_dx) / x - gamma * dE / (x * x)) / S(V0);
        if (electronic) {
            // 1.5e-16 n R e0 g (T^2 - T0^2) x^g / V = C x^(g-1) / V0
            const S C = S(1.5E-16 * n * R * e0 * g) * (T * T - S(T0 * T0)) / S(V0);
            dPth_dx = dPth_dx + C * S(g - 1) * aad::pow(x, S(g - 2));
        }
        return dPc_deta * eta / rho - dPth_dx * x / rho;
    }
    if (!debye) {
        return S(0);   // the ice phases' pressure does not depend on T
    }
    // thermal pressure at constant density
    const S xb = aad::pow(x, S(beta));
    const S gamma = S(gammainf) + S(gamma0 - gammainf) * xb;
    const S Theta = S(Theta0) * aad::pow(x, S(-gammainf)) * aad::exp(S((gamma0 - gammainf) / beta) * (S(1) - xb));
    const S y = Theta / T;
    const S Dy = debye3(y);
    const S Dpy = S(3) / aad::expm1(y) - S(3) * Dy / y;   // D3'(y)
    S result = S(1E-10) * gamma * S(3 * n * R) * (Dy - y * Dpy) / V;
    if (electronic) {
        result = result + S(1.5E-16 * n * R * e0) * aad::pow(x, S(g)) * S(g) / V * (S(2) * T);
    }
    return result;
}
// AAD-FORWARD-END eos_dP
