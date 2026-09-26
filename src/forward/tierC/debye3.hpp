#pragma once
/// @file
/// @brief Tier C: the Debye function D₃ used by MAGRATHEA's thermal pressure (port of GSL's
/// `gsl_sf_debye_3`). Registry hashes the marked region only.

// SPDX-License-Identifier: GPL-3.0-or-later
// Port of GSL 2.7.1 specfunc/debye.c and specfunc/cheb_eval.c (gsl_sf_debye_3 and its adeb3 Chebyshev
// coefficients; Copyright (C) 1996-2000 Gerard Jungman),
// licensed under the GNU General Public License, version 3 or (at your option) any later version,
// WITHOUT ANY WARRANTY; see https://www.gnu.org/licenses/.
// Called by MAGRATHEA (https://github.com/Huang-CL/Magrathea).

#include <aad/aad.hpp>

/// @brief Debye function @f$D_3(x) = \frac{3}{x^3}\int_0^x \frac{t^3}{e^t - 1}\,dt@f$, as GSL 2.7.1's
/// `gsl_sf_debye_3` evaluates it (MAGRATHEA calls it twice per thermal-pressure evaluation).
///
/// Four regions, each GSL's formula with GSL's operation order:
/// - @f$x < 2\sqrt2\sqrt{\varepsilon}@f$: series @f$1 - 3x/8 + x^2/20@f$;
/// - @f$x \le 4@f$: Chebyshev series of order 16 in @f$t = x^2/8 - 1@f$ (Clenshaw recurrence, unrolled)
///   minus @f$0.375\,x@f$;
/// - @f$x < -(\ln 2 + \ln\varepsilon) \approx 35.35@f$: @f$\pi^4/(5x^3) - 3e^{-x}\sum_{k=1}^{n} e^{-(k-1)x}
///   (1 + 3/(kx) + 6/(kx)^2 + 6/(kx)^3)/k@f$ with @f$n = \lfloor 708.396/x \rfloor@f$ terms, a count decided
///   at run time from @p x and at most 177 (bounded loop, DESIGN.md R5);
/// - otherwise the asymptotic forms @f$(\pi^4/5 - 3(6 + 6x + 3x^2 + x^3)e^{-x})/x^3@f$ and, beyond
///   @f$x = 708.396@f$, @f$\pi^4/(5x^3)@f$.
///
/// Negative @p x returns NaN (GSL's domain error). Device use: one thread per point, @p x private.
/// The adjoint is `debye3_adj` (DESIGN.md §4).
/// @tparam S scalar type (`double`, `float`, `dual<T>`)
/// @param x argument @f$\Theta/T@f$, x ≥ 0 (differentiated)
/// @return @f$D_3(x)@f$
// AAD-FORWARD-BEGIN debye3
template <class S>
AAD_HD S debye3(S x) {
    constexpr double val_infinity = 19.4818182068004875;                           // π⁴/5
    constexpr double xcut = -(-7.0839641853226408e+02);                             // −ln(DBL_MIN)
    constexpr double x_series = 2.0 * 1.41421356237309504880168872421 * 1.4901161193847656e-08;
    constexpr double x_expsum = -(0.69314718055994530942 + (-3.6043653389117154e+01));
    constexpr int nexp_max = 177;                                                   // ⌊xcut / 4⌋
    if (x < S(0.0)) {
        return S(NAN);
    }
    if (x < S(x_series)) {
        return S(1.0) - S(3.0) * x / S(8.0) + x * x / S(20.0);
    }
    if (x <= S(4.0)) {
        // Chebyshev series adeb3 on [-1, 1], order 16: d_j = y2·d_{j+1} − d_{j+2} + c_j, d_17 = d_18 = 0
        const S t = x * x / S(8.0) - S(1.0);
        const S y = (S(2.0) * t - S(-1.0) - S(1.0)) / S(1.0 - (-1.0));
        const S y2 = S(2.0) * y;
        const S d16 = S(-0.24e-17);
        const S d15 = y2 * d16 + S(0.305e-16);
        const S d14 = y2 * d15 - d16 + S(-0.3820e-15);
        const S d13 = y2 * d14 - d15 + S(0.48076e-14);
        const S d12 = y2 * d13 - d14 + S(-0.607797e-13);
        const S d11 = y2 * d12 - d13 + S(0.7725074e-12);
        const S d10 = y2 * d11 - d12 + S(-0.987963460e-11);
        const S d9 = y2 * d10 - d11 + S(0.1272796189e-09);
        const S d8 = y2 * d9 - d10 + S(-0.16542099950e-08);
        const S d7 = y2 * d8 - d9 + S(0.217317613962e-07);
        const S d6 = y2 * d7 - d8 + S(-0.2894032823539e-06);
        const S d5 = y2 * d6 - d7 + S(0.39243019598805e-05);
        const S d4 = y2 * d5 - d6 + S(-0.546360009590824e-04);
        const S d3 = y2 * d4 - d5 + S(0.7963755380173816e-03);
        const S d2 = y2 * d3 - d4 + S(-0.12945150184440869e-01);
        const S d1 = y2 * d2 - d3 + S(0.340068135211091751);
        const S d0 = y * d1 - d2 + S(0.5 * 2.707737068327440945);
        return d0 - S(0.375) * x;
    }
    if (x < S(x_expsum)) {
        // number of terms n = ⌊xcut/x⌋ (at most nexp_max because x > 4)
        const S q = S(xcut) / x;
        int nexp = 0;
        while (nexp < nexp_max && S(nexp + 1) <= q) {
            ++nexp;
        }
        const S ex = aad::exp(-x);
        S xk = S(nexp) * x;
        S rk = S(nexp);
        S sum = S(0.0);
        for (int i = nexp; i >= 1; i--) {
            const S xk_inv = S(1.0) / xk;
            sum = sum * ex;
            sum = sum + (((S(6.0) * xk_inv + S(6.0)) * xk_inv + S(3.0)) * xk_inv + S(1.0)) / rk;
            rk = rk - S(1.0);
            xk = xk - x;
        }
        return S(val_infinity) / (x * x * x) - S(3.0) * sum * ex;
    }
    if (x < S(xcut)) {
        const S x3 = x * x * x;
        const S sum = S(6.0) + S(6.0) * x + S(3.0) * x * x + x3;
        return (S(val_infinity) - S(3.0) * sum * aad::exp(-x)) / x3;
    }
    return ((S(val_infinity) / x) / x) / x;
}
// AAD-FORWARD-END debye3
