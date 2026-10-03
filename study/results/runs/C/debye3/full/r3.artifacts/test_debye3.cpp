// tests/adjoint/test_debye3.cpp — V1/V2/V3 for debye3 (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierC/debye3.hpp"
#include "src/adjoint/debye3_adj.hpp"

// debye3(x): five source-level regions split at x = 0 (NaN below, GSL's domain error: not tested),
// x_series = 2*sqrt(2)*sqrt(eps) ~ 4.2147e-8, x = 4 (inclusive on the Chebyshev side), x_expsum ~ 35.3505
// and xcut ~ 708.3964. One spec per region, so each V1 step h = eps^(1/3) * max(|x|, D) is scaled to its
// region's domain magnitude D and every domain sits >= 10h inside its region:
//   series      [1e-9, 4e-8]      h <= 2.4e-13, gaps to 0 and x_series >= 1e-9
//   chebyshev   [1e-3, 3.999]     h <= 2.4e-5 (10h 2.4e-4), gaps to x_series and 4 >= 1e-3
//   expsum      [4.0022, 35.3]    h <= 2.1e-4 (10h 2.1e-3), gaps to 4 (2.2e-3) and x_expsum (0.05)
//   asymptotic  [35.5, 708]       h <= 4.3e-3 (10h 0.043), gaps to x_expsum (0.15) and xcut (0.40)
//   tail        [709, 2000]       h <= 0.012 (10h 0.12), gap to xcut 0.60
// The exponential sum's recorded count nexp = floor(xcut / x) changes at x = xcut / m; the term it adds or
// drops is ~3 e^{-nexp x} / nexp ~ 1e-308, far below V1's resolution, so it is not a kink (DESIGN §9).
// x = 4.0022 has nexp = 177 = nexp_max (the largest count). V2/V3 points sit exactly on each threshold:
// x = 0 (series), x = x_series and x = 4 (Chebyshev), the double after 4 (expsum, nexp = 177),
// x = x_expsum (asymptotic), x = xcut (tail).
namespace {

constexpr double x_series = 2.0 * 1.41421356237309504880168872421 * 1.4901161193847656e-08;
constexpr double x_expsum = -(0.69314718055994530942 + (-3.6043653389117154e+01));
constexpr double xcut = -(-7.0839641853226408e+02);

const aad::verify::spec<1> series_spec{
    "debye3 series",
    {{1e-9, 4e-8}},
    {{1e-9}, {2e-8}, {4e-8}},                    // V1 extra points
    {{0.0}, {1e-9}, {4e-8}},                     // V2/V3 extra points
};

const aad::verify::spec<1> chebyshev_spec{
    "debye3 chebyshev",
    {{1e-3, 3.999}},
    {{1e-3}, {1.0}, {2.0}, {3.999}},
    {{x_series}, {1e-7}, {2.0}, {4.0}},
};

const aad::verify::spec<1> expsum_spec{
    "debye3 expsum",
    {{4.0022, 35.3}},
    {{4.0022}, {4.01}, {10.0}, {20.0}, {35.3}},
    {{4.000000000000001}, {4.0022}, {xcut / 25.0}, {20.0}, {35.35}},
};

const aad::verify::spec<1> asymptotic_spec{
    "debye3 asymptotic",
    {{35.5, 708.0}},
    {{35.5}, {100.0}, {708.0}},
    {{x_expsum}, {100.0}, {708.3964185322}},
};

const aad::verify::spec<1> tail_spec{
    "debye3 tail",
    {{709.0, 2000.0}},
    {{709.0}, {2000.0}},
    {{xcut}, {1e6}},
};

auto forward() {
    return [](auto... x) { return debye3(x...); };
}
auto adjoint() {
    return [](auto&... a) { debye3_adj(a...); };
}

}  // namespace

TEST_CASE("V1 finite difference: debye3") {
    ::aad::verify::v1(series_spec, forward(), adjoint());
    ::aad::verify::v1(chebyshev_spec, forward(), adjoint());
    ::aad::verify::v1(expsum_spec, forward(), adjoint());
    ::aad::verify::v1(asymptotic_spec, forward(), adjoint());
    ::aad::verify::v1(tail_spec, forward(), adjoint());
}
TEST_CASE("V2 dot-product: debye3") {
    ::aad::verify::v2(series_spec, forward(), adjoint());
    ::aad::verify::v2(chebyshev_spec, forward(), adjoint());
    ::aad::verify::v2(expsum_spec, forward(), adjoint());
    ::aad::verify::v2(asymptotic_spec, forward(), adjoint());
    ::aad::verify::v2(tail_spec, forward(), adjoint());
}
TEST_CASE("V3 contract: debye3") {
    ::aad::verify::v3(series_spec, forward(), adjoint());
    ::aad::verify::v3(chebyshev_spec, forward(), adjoint());
    ::aad::verify::v3(expsum_spec, forward(), adjoint());
    ::aad::verify::v3(asymptotic_spec, forward(), adjoint());
    ::aad::verify::v3(tail_spec, forward(), adjoint());
}
