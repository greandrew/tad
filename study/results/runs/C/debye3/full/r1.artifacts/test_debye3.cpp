// tests/adjoint/test_debye3.cpp — V1/V2/V3 for debye3 (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierC/debye3.hpp"
#include "src/adjoint/debye3_adj.hpp"

// debye3(x): five regions separated by the kinks x_series = 4.2146848510894035e-08 (series | Chebyshev),
// x = 4 (Chebyshev | exp-sum, x <= 4 is Chebyshev), x_expsum = 35.35050620855721 (exp-sum | asymptotic) and
// xcut = 708.39641853226408 (asymptotic | tail); x < 0 returns NaN (domain error, not testable by V1-V3).
// The exp-sum count nexp = floor(xcut/x) changes at x = xcut/k; the term it adds or drops is
// ~exp(-xcut) ~ 1e-308, far below V1's resolution (§9), so those points are not kinks.
// One spec per region, so the V1 step h = eps^(1/3)·max(|x|, D) follows the region's own magnitude D:
// series D = 4e-8 (h <= 2.5e-13), Chebyshev D = 3.95 (h <= 2.4e-5), exp-sum D = 35.3 (h <= 2.2e-4),
// asymptotic D = 700 (h <= 4.3e-3), tail D = 1e4 (h <= 6.1e-2). Every random domain and every V1 point sits
// >= 10h from the region's kinks. V2/V3 points sit exactly on each kink (and just off it), on x = 0 and on an
// exp-sum count boundary.
namespace {

const aad::verify::spec<1> series_spec{
    "debye3 series",
    {{1e-9, 4e-8}},
    {{1e-9}, {2e-8}, {4.0e-8}},                                   // V1: kink x_series is 2.1e-9 >> 10h away
    {{0.0}, {1e-9}, {4.2146848510894028e-08}},                    // V2/V3: x = 0, just below x_series
};

const aad::verify::spec<1> chebyshev_spec{
    "debye3 chebyshev",
    {{0.05, 3.95}},
    {{1e-3}, {1.0}, {2.5}, {3.99}},                               // V1: 3.99 is 0.01 (~400h) below x = 4
    {{4.2146848510894035e-08}, {1e-7}, {1e-3}, {3.9999999}, {4.0}},   // V2/V3: on x_series, on x = 4
};

const aad::verify::spec<1> expsum_spec{
    "debye3 expsum",
    {{4.05, 35.3}},
    {{4.01}, {7.0}, {20.0}, {35.34}},                             // V1: 4.01 and 35.34 are >= 45h off the kinks
    {{4.000000000000001}, {4.01}, {7.0839641853226408}, {35.35}, {35.350506208557}},   // V2/V3: just above 4,
                                                                  // on a count boundary (xcut/100), just below x_expsum
};

const aad::verify::spec<1> asymptotic_spec{
    "debye3 asymptotic",
    {{35.5, 700.0}},
    {{35.4}, {100.0}, {708.0}},                                   // V1: 35.4 is 0.049 (~12h) above x_expsum
    {{35.35050620855721}, {35.4}, {708.0}, {708.3964185322}},     // V2/V3: on x_expsum, just below xcut
};

const aad::verify::spec<1> tail_spec{
    "debye3 tail",
    {{710.0, 1e4}},
    {{709.1}, {1e3}, {1e4}},                                      // V1: 709.1 is 0.7 (~11h) above xcut
    {{708.39641853226408}, {708.4}, {1e6}},                       // V2/V3: on xcut
};

auto f = [](auto... x) { return debye3(x...); };
auto a = [](auto&... v) { debye3_adj(v...); };

}  // namespace

TEST_CASE("V1 finite difference: debye3") {
    ::aad::verify::v1(series_spec, f, a);
    ::aad::verify::v1(chebyshev_spec, f, a);
    ::aad::verify::v1(expsum_spec, f, a);
    ::aad::verify::v1(asymptotic_spec, f, a);
    ::aad::verify::v1(tail_spec, f, a);
}
TEST_CASE("V2 dot-product: debye3") {
    ::aad::verify::v2(series_spec, f, a);
    ::aad::verify::v2(chebyshev_spec, f, a);
    ::aad::verify::v2(expsum_spec, f, a);
    ::aad::verify::v2(asymptotic_spec, f, a);
    ::aad::verify::v2(tail_spec, f, a);
}
TEST_CASE("V3 contract: debye3") {
    ::aad::verify::v3(series_spec, f, a);
    ::aad::verify::v3(chebyshev_spec, f, a);
    ::aad::verify::v3(expsum_spec, f, a);
    ::aad::verify::v3(asymptotic_spec, f, a);
    ::aad::verify::v3(tail_spec, f, a);
}
