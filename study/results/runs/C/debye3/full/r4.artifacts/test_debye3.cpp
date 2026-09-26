// tests/adjoint/test_debye3.cpp — V1/V2/V3 for debye3 (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierC/debye3.hpp"
#include "src/adjoint/debye3_adj.hpp"

// debye3(x): six regions split at 0, x_series = 4.2146848510894035e-08, 4, x_expsum = 35.350506208557209 and
// xcut = 708.39641853226408 (recorded bools b0..b4). One spec per smooth region, so that every random point
// and its FD step x +- h stays inside one region and >= 10h from each region boundary
// (h = eps^(1/3) * max(|x|, D), D the spec's domain magnitude):
// - chebyshev [1e-3, 3.99]: h <= 2.5e-5, 10h <= 2.5e-4; 1e-3 - x_series and 4 - 3.99 both exceed it.
// - expsum [4.01, 35.3]: h <= 2.2e-4, 10h <= 2.2e-3; 0.01 and 0.05 from the boundaries.
//   The term count n = floor(xcut / x) changes at x = xcut / k inside this region; the added or dropped term
//   is ~ 3 e^{-n x} / n with n x ~ 708, i.e. ~ 1e-308, far below V1's resolution, so it is not a kink (§9).
//   V1 point xcut / 100 sits exactly on such a change.
// - asymptotic [35.5, 708.0]: h <= 4.3e-3, 10h <= 0.043; 0.15 and 0.40 from the boundaries.
// - tail [708.5, 1000]: h <= 6.1e-3, 10h <= 0.061; 0.10 from xcut.
// The series arm (0 <= x < x_series) is exercised by V2/V3 only: any V1 domain small enough to keep x - h >= 0
// and x + h < x_series has h ~ 2.5e-13, where the FD roundoff on values ~1 is ~5e-4, above V1's bound; the
// arm is the polynomial 1 - 3x/8 + x^2/20. The x < 0 arm returns NaN (value and tangent), which no V driver
// can compare; its adjoint statement is adj(out) = T(NAN), a constant (seed consumed, nothing pushed).
// V2/V3 points sit on the boundaries: 0, x_series, 4, xcut / 100 (count change), x_expsum, xcut.
namespace {

const auto fwd = [](auto... x) { return debye3(x...); };
const auto rev = [](auto&... a) { debye3_adj(a...); };

const aad::verify::spec<1> spec_chebyshev{
    "debye3 chebyshev",
    {{1e-3, 3.99}},
    {{1e-3}, {0.5}, {1.0}, {2.0}, {3.99}},                                             // V1 extra points
    {{0.0}, {1e-8}, {4.2e-8}, {4.2146848510894035e-08}, {1e-3}, {2.0}, {4.0}},         // V2/V3 extra points
};

const aad::verify::spec<1> spec_expsum{
    "debye3 expsum",
    {{4.01, 35.3}},
    {{4.01}, {5.0}, {7.0839641853226408}, {10.0}, {20.0}, {35.3}},                     // V1 extra points
    {{4.000000000000001}, {4.01}, {7.0839641853226408}, {20.0}, {35.35}},              // V2/V3 extra points
};

const aad::verify::spec<1> spec_asymptotic{
    "debye3 asymptotic",
    {{35.5, 708.0}},
    {{35.5}, {100.0}, {400.0}, {708.0}},                                               // V1 extra points
    {{35.350506208557209}, {35.5}, {100.0}, {708.0}, {708.39}},                        // V2/V3 extra points
};

const aad::verify::spec<1> spec_tail{
    "debye3 tail",
    {{708.5, 1000.0}},
    {{708.5}, {800.0}, {1000.0}},                                                      // V1 extra points
    {{708.39641853226408}, {708.5}, {1000.0}, {1e4}},                                  // V2/V3 extra points
};

}  // namespace

TEST_CASE("V1 finite difference: debye3") {
    ::aad::verify::v1(spec_chebyshev, fwd, rev);
    ::aad::verify::v1(spec_expsum, fwd, rev);
    ::aad::verify::v1(spec_asymptotic, fwd, rev);
    ::aad::verify::v1(spec_tail, fwd, rev);
}
TEST_CASE("V2 dot-product: debye3") {
    ::aad::verify::v2(spec_chebyshev, fwd, rev);
    ::aad::verify::v2(spec_expsum, fwd, rev);
    ::aad::verify::v2(spec_asymptotic, fwd, rev);
    ::aad::verify::v2(spec_tail, fwd, rev);
}
TEST_CASE("V3 contract: debye3") {
    ::aad::verify::v3(spec_chebyshev, fwd, rev);
    ::aad::verify::v3(spec_expsum, fwd, rev);
    ::aad::verify::v3(spec_asymptotic, fwd, rev);
    ::aad::verify::v3(spec_tail, fwd, rev);
}
