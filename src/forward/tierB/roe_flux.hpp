#pragma once
/// @file
/// @brief Tier B: Roe approximate Riemann solver flux for the 1-D Euler equations with the Harten
/// entropy fix (written from the textbook specification, Session B1). Registry hashes the marked
/// region only.

#include <aad/aad.hpp>

/// @brief Numerical flux at the interface between two primitive states of an ideal gas
/// (@f$\gamma = 1.4@f$): @f$F = \tfrac12\,(f(q_L) + f(q_R)) - \tfrac12 \sum_k s_k \alpha_k r_k@f$ with
/// the physical flux @f$f(q) = (\rho u,\ \rho u^2 + p,\ u(E + p))@f$, @f$E = p/(\gamma-1) + \tfrac12\rho u^2@f$,
/// Roe averages @f$\tilde u, \tilde H@f$ (weights @f$\sqrt{\rho}@f$), @f$\tilde c = \sqrt{(\gamma-1)(\tilde H - \tfrac12\tilde u^2)}@f$,
/// eigenvalues @f$\lambda_{1,2,3} = \tilde u - \tilde c,\ \tilde u,\ \tilde u + \tilde c@f$ and wave
/// strengths @f$\alpha_k@f$ from the jumps in @f$(\rho, u, p)@f$. The acoustic waves use Harten's entropy
/// fix with @f$\delta = \varepsilon \tilde c@f$, @f$\varepsilon = 0.2@f$: @f$s_k = |\lambda_k|@f$ if
/// @f$|\lambda_k| \ge \delta@f$, else @f$(\lambda_k^2 + \delta^2)/(2\delta)@f$; the contact wave uses
/// @f$s_2 = |\lambda_2|@f$. The adjoint is `roe_flux_adj` (DESIGN.md §4: `F` is an array of output slots).
/// @tparam S scalar type (`double`, `float`, `dual<T>`)
/// @param qL left state @f$(\rho, u, p)@f$, @f$\rho, p > 0@f$ (differentiated)
/// @param qR right state @f$(\rho, u, p)@f$, @f$\rho, p > 0@f$ (differentiated)
/// @param[out] F the interface flux (mass, momentum, energy)
// AAD-FORWARD-BEGIN roe_flux
template <class S>
AAD_HD void roe_flux(const S (&qL)[3], const S (&qR)[3], S (&F)[3]) {
    constexpr double roe_gamma = 1.4;   // ratio of specific heats
    constexpr double roe_eps   = 0.2;   // Harten fix width as a fraction of the Roe sound speed
    const S rL = qL[0];
    const S uL = qL[1];
    const S pL = qL[2];
    const S rR = qR[0];
    const S uR = qR[1];
    const S pR = qR[2];
    const S EL = pL / S(roe_gamma - 1.0) + S(0.5) * rL * uL * uL;
    const S ER = pR / S(roe_gamma - 1.0) + S(0.5) * rR * uR * uR;
    const S HL = (EL + pL) / rL;
    const S HR = (ER + pR) / rR;
    // Roe averages
    const S wL = aad::sqrt(rL);
    const S wR = aad::sqrt(rR);
    const S ut = (wL * uL + wR * uR) / (wL + wR);
    const S Ht = (wL * HL + wR * HR) / (wL + wR);
    const S ct = aad::sqrt(S(roe_gamma - 1.0) * (Ht - S(0.5) * ut * ut));
    const S rt = wL * wR;
    // eigenvalues and wave strengths
    const S l1 = ut - ct;
    const S l2 = ut;
    const S l3 = ut + ct;
    const S dr = rR - rL;
    const S du = uR - uL;
    const S dp = pR - pL;
    const S a1 = (dp - rt * ct * du) / (S(2) * ct * ct);
    const S a2 = dr - dp / (ct * ct);
    const S a3 = (dp + rt * ct * du) / (S(2) * ct * ct);
    // Harten entropy fix on the acoustic waves
    const S delta = S(roe_eps) * ct;
    S s1;
    if (aad::abs(l1) >= delta) {
        s1 = aad::abs(l1);
    } else {
        s1 = (l1 * l1 + delta * delta) / (S(2) * delta);
    }
    const S s2 = aad::abs(l2);
    S s3;
    if (aad::abs(l3) >= delta) {
        s3 = aad::abs(l3);
    } else {
        s3 = (l3 * l3 + delta * delta) / (S(2) * delta);
    }
    // central flux minus upwind dissipation
    const S w1 = s1 * a1;
    const S w2 = s2 * a2;
    const S w3 = s3 * a3;
    F[0] = S(0.5) * (rL * uL + rR * uR) - S(0.5) * (w1 + w2 + w3);
    F[1] = S(0.5) * (rL * uL * uL + pL + rR * uR * uR + pR)
         - S(0.5) * (w1 * l1 + w2 * l2 + w3 * l3);
    F[2] = S(0.5) * (uL * (EL + pL) + uR * (ER + pR))
         - S(0.5) * (w1 * (Ht - ut * ct) + w2 * S(0.5) * ut * ut + w3 * (Ht + ut * ct));
}
// AAD-FORWARD-END roe_flux
