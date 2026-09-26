// tests/adjoint/test_debye3.cpp — V1/V2/V3 for debye3 (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierC/debye3.hpp"
#include "src/adjoint/debye3_adj.hpp"

// debye3(x): arms switch at x = 0 (NaN below), x_series = 2*sqrt(2)*sqrt(eps) ~ 4.2147e-8, x = 4,
// x_expsum ~ 35.3505 and xcut ~ 708.396. The V1 step is domain-scaled (h = eps^(1/3) * max(|x|, D)), so each
// arm gets its own spec: one domain cannot give the series arm (width 4.2e-8) a step it fits in.
// The exp-sum count nexp = floor(xcut / x) changes inside arm 4; the dropped/added term is ~ e^{-nexp x} ~ e^{-708},
// far below V1's resolution, so it is not a kink (DESIGN §9). nexp = nexp_max = 177 for x <= xcut / 177 ~ 4.00224.
// Negative x returns NaN in both f and f_adj (x domain is x >= 0); V1/V3 cannot compare NaN, so no point is below 0.
// Kink clearances (10h): series spec D = 3e-4, 10h = 1.8e-8; chebyshev D = 4, 10h = 2.4e-4; expsum D = 35.35,
// 10h = 2.2e-3; asymptotic D = 708, 10h = 4.3e-2; power D = 2000, 10h = 0.121. V2/V3 points sit on each switch.
namespace {

constexpr double x_series = 2.0 * 1.41421356237309504880168872421 * 1.4901161193847656e-08;
constexpr double x_expsum = -(0.69314718055994530942 + (-3.6043653389117154e+01));
constexpr double xcut = 7.0839641853226408e+02;

const aad::verify::spec<1> spec_series{
    "debye3 series",
    {{0.0, 3e-4}},
    {{2.1e-8}, {6.5e-8}, {1e-5}},                    // V1: series arm midway; Chebyshev just above the switch
    {{0.0}, {2.1e-8}, {x_series}, {1e-5}},           // V2/V3: x = 0, on the series/Chebyshev switch
};

const aad::verify::spec<1> spec_cheb{
    "debye3 chebyshev",
    {{0.0, 4.0}},
    {{1e-3}, {0.5}, {1.0}, {2.0}, {3.0}, {3.99}},     // V1
    {{1e-3}, {2.0}, {4.0}},                          // V2/V3: x = 4 is the last Chebyshev point
};

const aad::verify::spec<1> spec_expsum{
    "debye3 expsum",
    {{4.0, 35.35}},
    {{4.0022}, {5.0}, {10.0}, {20.0}, {35.3}},       // V1: 4.0022 has nexp = nexp_max = 177
    {{4.0022}, {10.0}, {35.3}, {x_expsum}},          // V2/V3: x_expsum itself is the first asymptotic point
};

const aad::verify::spec<1> spec_asym{
    "debye3 asymptotic",
    {{35.4, 708.0}},
    {{36.0}, {50.0}, {100.0}, {700.0}},              // V1
    {{x_expsum}, {100.0}, {708.0}, {xcut}},          // V2/V3: xcut itself is the first pure-power point
};

const aad::verify::spec<1> spec_power{
    "debye3 power",
    {{708.6, 2000.0}},
    {{710.0}, {1000.0}, {2000.0}},                   // V1
    {{xcut}, {1000.0}, {2000.0}},                    // V2/V3
};

auto forward() {
    return [](auto... x) { return debye3(x...); };
}
auto adjoint() {
    return [](auto&... a) { debye3_adj(a...); };
}

}  // namespace

TEST_CASE("V1 finite difference: debye3") {
    ::aad::verify::v1(spec_series, forward(), adjoint());
    ::aad::verify::v1(spec_cheb, forward(), adjoint());
    ::aad::verify::v1(spec_expsum, forward(), adjoint());
    ::aad::verify::v1(spec_asym, forward(), adjoint());
    ::aad::verify::v1(spec_power, forward(), adjoint());
}
TEST_CASE("V2 dot-product: debye3") {
    ::aad::verify::v2(spec_series, forward(), adjoint());
    ::aad::verify::v2(spec_cheb, forward(), adjoint());
    ::aad::verify::v2(spec_expsum, forward(), adjoint());
    ::aad::verify::v2(spec_asym, forward(), adjoint());
    ::aad::verify::v2(spec_power, forward(), adjoint());
}
TEST_CASE("V3 contract: debye3") {
    ::aad::verify::v3(spec_series, forward(), adjoint());
    ::aad::verify::v3(spec_cheb, forward(), adjoint());
    ::aad::verify::v3(spec_expsum, forward(), adjoint());
    ::aad::verify::v3(spec_asym, forward(), adjoint());
    ::aad::verify::v3(spec_power, forward(), adjoint());
}
