#pragma once
/// @file
/// @brief Tier C: MAGRATHEA's Mode 8 Gaussian log-likelihood of a planet's mass and radius (the
/// likelihood expression of `log_likelihood`). Registry hashes the marked region only.

// Derived from MAGRATHEA (https://github.com/Huang-CL/Magrathea), src/compfind.cpp. Copyright (c) 2022
// Huang-CL. MIT License: see LICENSE-MAGRATHEA in this directory.

#include <aad/aad.hpp>

/// @brief @f$\ln\mathcal L = -\tfrac12\big[((M - M_{\rm obs})/\sigma_M)^2 + ((R - R_{\rm obs})/\sigma_R)^2\big]@f$,
/// as MAGRATHEA's Mode 8 `log_likelihood` evaluates it once the model radius is known.
///
/// The squares are written `pow(·, 2)` as in MAGRATHEA. The observations and their uncertainties are
/// constants of the likelihood.
/// Device use: one thread per point, all arguments private, the observations uniform. The adjoint is
/// `mode8_loglik_adj` (DESIGN.md §4).
/// @tparam S scalar type (`double`, `float`, `dual<T>`)
/// @param M planet mass in Earth masses (differentiated)
/// @param R planet radius in Earth radii (differentiated)
/// @param M_obs observed mass in Earth masses, not differentiated (R7)
/// @param sigma_M mass uncertainty, σ_M > 0, not differentiated (R7)
/// @param R_obs observed radius in Earth radii, not differentiated (R7)
/// @param sigma_R radius uncertainty, σ_R > 0, not differentiated (R7)
/// @return the log-likelihood
// AAD-FORWARD-BEGIN mode8_loglik
template <class S>
AAD_HD S mode8_loglik(S M, S R, S M_obs, S sigma_M, S R_obs, S sigma_R) {
    const S chi2_mass = aad::pow((M - M_obs) / sigma_M, S(2));
    const S chi2_rad = aad::pow((R - R_obs) / sigma_R, S(2));
    return S(-0.5) * (chi2_mass + chi2_rad);
}
// AAD-FORWARD-END mode8_loglik
