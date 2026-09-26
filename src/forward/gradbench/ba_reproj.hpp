#pragma once
/// @file
/// @brief GradBench `ba`: weighted reprojection error of one observation (Tier A, written from
/// `evals/ba/README.md` and ADBench paper §4.2, Session A2). Registry hashes the marked region only.

#include <aad/aad.hpp>

/// @brief Reprojection error of one observation, @f$e = w\,(\mathrm{project}(p, X) - m)@f$, with
/// @f$\mathrm{project}(p, X) = \mathrm{distort}(\kappa, \mathrm{p2e}(\mathrm{rodrigues}(r, X - c)))\,f + x_0@f$,
/// @f$\mathrm{distort}(\kappa, u) = u\,(1 + \kappa_1\|u\|^2 + \kappa_2\|u\|^4)@f$,
/// @f$\mathrm{p2e}(y) = y_{1:2}/y_3@f$ and
/// @f$\mathrm{rodrigues}(r, y) = y\cos\theta + (v \times y)\sin\theta + v\,(v^\top y)(1 - \cos\theta)@f$,
/// @f$\theta = \|r\|@f$, @f$v = r/\theta@f$ (ADBench paper, Eqs. 8–12). At @f$\theta = 0@f$ the
/// rotation is the first-order form @f$y + r \times y@f$ (exact value and first derivative at 0).
/// Camera layout (`adbench/defs.py`): rotation `cam[0..2]`, centre `cam[3..5]`, focal length
/// `cam[6]`, principal point `cam[7..8]`, radial distortion `cam[9..10]`.
/// The adjoint is `ba_reproj_adj` (DESIGN.md §4; `err` is an array of two pure output slots).
/// @tparam S scalar type (`double`, `float`, `dual<T>`)
/// @param cam camera parameters @f$p = [r; c; f; x_0; \kappa]@f$ (differentiated)
/// @param X the 3D point (differentiated)
/// @param w the observation's weight (differentiated)
/// @param feat the observed image point @f$m@f$ (data: not differentiated, R7)
/// @param[out] err the two reprojection-error components, each written once
// AAD-FORWARD-BEGIN ba_reproj
template <class S>
AAD_HD void ba_reproj(const S (&cam)[11], const S (&X)[3], S w, const S (&feat)[2], S (&err)[2]) {
    const S p0 = X[0] - cam[3];
    const S p1 = X[1] - cam[4];
    const S p2 = X[2] - cam[5];
    const S theta2 = cam[0] * cam[0] + cam[1] * cam[1] + cam[2] * cam[2];
    S y0, y1, y2;
    if (theta2 > S(0)) {
        const S theta = aad::sqrt(theta2);
        const S c  = aad::cos(theta);
        const S s  = aad::sin(theta);
        const S v0 = cam[0] / theta;
        const S v1 = cam[1] / theta;
        const S v2 = cam[2] / theta;
        const S vp = v0 * p0 + v1 * p1 + v2 * p2;
        y0 = p0 * c + (v1 * p2 - v2 * p1) * s + v0 * vp * (S(1) - c);
        y1 = p1 * c + (v2 * p0 - v0 * p2) * s + v1 * vp * (S(1) - c);
        y2 = p2 * c + (v0 * p1 - v1 * p0) * s + v2 * vp * (S(1) - c);
    } else {
        y0 = p0 + (cam[1] * p2 - cam[2] * p1);
        y1 = p1 + (cam[2] * p0 - cam[0] * p2);
        y2 = p2 + (cam[0] * p1 - cam[1] * p0);
    }
    const S u0   = y0 / y2;
    const S u1   = y1 / y2;
    const S rsq  = u0 * u0 + u1 * u1;
    const S dist = S(1) + cam[9] * rsq + cam[10] * rsq * rsq;
    err[0] = w * (u0 * dist * cam[6] + cam[7] - feat[0]);
    err[1] = w * (u1 * dist * cam[6] + cam[8] - feat[1]);
}
// AAD-FORWARD-END ba_reproj
