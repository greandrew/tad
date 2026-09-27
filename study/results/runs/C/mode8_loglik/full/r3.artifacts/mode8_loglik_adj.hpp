// src/adjoint/mode8_loglik_adj.hpp — adjoint of src/forward/tierC/mode8_loglik.hpp::mode8_loglik (derived via derive-adjoint).
// M, R differentiated; the observations M_obs, R_obs and uncertainties sigma_M, sigma_R are constants of the likelihood (R7),
// so they keep their forward position as plain T and receive no adjoint.
#pragma once
#include <aad/aad.hpp>

template <class T>
AAD_HD void mode8_loglik_adj(aad::ad<T>& M, aad::ad<T>& R, T M_obs, T sigma_M, T R_obs, T sigma_R, aad::ad<T>& out) {
    // TBR: chi2_mass (stmt 1) live; chi2_rad (stmt 2) live; no external state written, no snapshot
    // ARGS: M private; R private
    // ---- forward sweep ----
    aad::ad<T> chi2_mass = aad::pow((M - M_obs) / sigma_M, T(2));
    aad::ad<T> chi2_rad = aad::pow((R - R_obs) / sigma_R, T(2));
    out = T(-0.5) * (chi2_mass + chi2_rad);
    // ---- reverse sweep ----
    adj(out) = T(-0.5) * (chi2_mass + chi2_rad);
    adj(chi2_rad) = aad::pow((R - R_obs) / sigma_R, T(2));
    adj(chi2_mass) = aad::pow((M - M_obs) / sigma_M, T(2));
}
