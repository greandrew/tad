#pragma once
/// @file
/// @brief Tier B: a function mixing the library's piecewise selects (`min`, `max`, `abs`) with
/// source-level branches that make the same selects, plus `atan2` and `hypot` (Session B1). Its
/// kinks and ties are the test of the branch rule and the tie conventions. Registry hashes the
/// marked region only.

#include <aad/aad.hpp>

/// @brief @f$r\,\ell + \theta\,m' + d\,\ell' + m\,e@f$ with @f$r = \mathrm{hypot}(x, y)@f$,
/// @f$\theta = \mathrm{atan2}(y, x)@f$, @f$\ell = \min(x, y)@f$, @f$m = \max(y, z)@f$,
/// @f$d = |z - x|@f$, and the branch forms @f$\ell' = x@f$ if @f$x \le y@f$ else @f$y@f$,
/// @f$m' = y@f$ if @f$y \ge z@f$ else @f$z@f$, @f$e = d - r@f$ if @f$d \ge r@f$ else 0. Ties take the
/// first argument, as the library's `min`/`max` do; `abs` takes sign(0) = +1. Kinks at
/// @f$x = y@f$, @f$y = z@f$, @f$z = x@f$, @f$d = r@f$; a jump at @f$y = 0, x < 0@f$ (atan2); the partials
/// of `hypot` and `atan2` are undefined at @f$x = y = 0@f$. The adjoint is `piecewise_mix_adj`.
/// @tparam S scalar type (`double`, `float`, `dual<T>`)
/// @param x first input (differentiated)
/// @param y second input (differentiated)
/// @param z third input (differentiated)
/// @return the combined value
// AAD-FORWARD-BEGIN piecewise_mix
template <class S>
AAD_HD S piecewise_mix(S x, S y, S z) {
    const S r  = aad::hypot(x, y);
    const S th = aad::atan2(y, x);
    const S lo = aad::min(x, y);
    const S hi = aad::max(y, z);
    const S d  = aad::abs(z - x);
    S lo2;
    if (x <= y) {
        lo2 = x;
    } else {
        lo2 = y;
    }
    S hi2;
    if (y >= z) {
        hi2 = y;
    } else {
        hi2 = z;
    }
    S e;
    if (d >= r) {
        e = d - r;
    } else {
        e = S(0);
    }
    return r * lo + th * hi2 + d * lo2 + hi * e;
}
// AAD-FORWARD-END piecewise_mix
