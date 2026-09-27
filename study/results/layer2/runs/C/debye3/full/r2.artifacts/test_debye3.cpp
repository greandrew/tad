// tests/adjoint/test_debye3.cpp — V1/V2/V3 for debye3 (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierC/debye3.hpp"
#include "src/adjoint/debye3_adj.hpp"

// debye3(x), x >= 0 (x < 0 is GSL's domain error, NaN; not tested). Branch thresholds on x (R4):
//   x_series = 2.107e-8 (series below), 4 (Chebyshev at or below), x_expsum = 35.3505 (exp-sum below),
//   xcut = 708.396 (asymptotic below, pure 1/x^3 at or above).
// One spec per region so that V1's step h = eps^(1/3) * max(|x|, D) follows the region's scale and every V1 point
// sits >= 10h from each threshold:
//   chebyshev   [0.01, 3.99]  h <= 2.4e-5,  10h = 2.4e-4 < 0.01 from x = 4
//   expsum      [4.1, 35.0]   h <= 2.1e-4,  10h = 2.1e-3 < 0.1 from 4, < 0.35 from x_expsum
//   asymptotic  [35.5, 700]   h <= 4.2e-3,  10h = 0.042 < 0.149 from x_expsum, < 8.4 from xcut
//   far         [710, 1e4]    h <= 0.061,   10h = 0.61  < 1.6 from xcut
// The exp-sum term count n = floor(xcut / x) (bounded loop, R5) changes at x = xcut / k inside the expsum domain; the
// term added or dropped there is ~ 3 exp(-xcut) ~ 1e-307, far below V1's resolution, so it is not a kink (§9).
// The series region x < 2.1e-8 cannot be resolved by V1 (h >= x would step below 0), so its points x = 0, 1e-8 are
// V2/V3 points (listed with the Chebyshev spec). V2/V3 also sit exactly on each threshold and on a count change
// (x = xcut / 100).
namespace {

constexpr double k_x_series = 2.0 * 1.41421356237309504880168872421 * 1.4901161193847656e-08;
constexpr double k_x_expsum = -(0.69314718055994530942 + (-3.6043653389117154e+01));
constexpr double k_xcut     = -(-7.0839641853226408e+02);

auto forward() {
    return [](auto... x) { return debye3(x...); };
}
auto adjoint() {
    return [](auto&... a) { debye3_adj(a...); };
}

const aad::verify::spec<1> spec_cheb{
    "debye3 chebyshev",
    {{0.01, 3.99}},
    {{0.01}, {1.0}, {3.99}},                                   // V1 extra points
    {{0.0}, {1e-8}, {k_x_series}, {0.01}, {4.0}},              // V2/V3 extra points (series, on the thresholds)
};

const aad::verify::spec<1> spec_expsum{
    "debye3 expsum",
    {{4.1, 35.0}},
    {{4.1}, {10.0}, {35.0}},                                   // V1 extra points
    {{4.000000000000001}, {k_xcut / 100.0}, {20.0}, {35.35}},  // V2/V3 extra points (just above 4, count change)
};

const aad::verify::spec<1> spec_asym{
    "debye3 asymptotic",
    {{35.5, 700.0}},
    {{35.5}, {100.0}, {700.0}},                                // V1 extra points
    {{k_x_expsum}, {708.0}},                                   // V2/V3 extra points (on x_expsum, just below xcut)
};

const aad::verify::spec<1> spec_far{
    "debye3 far",
    {{710.0, 1e4}},
    {{710.0}, {1e4}},                                          // V1 extra points
    {{k_xcut}, {1e6}},                                         // V2/V3 extra points (on xcut)
};

}  // namespace

TEST_CASE("V1 finite difference: debye3") {
    ::aad::verify::v1(spec_cheb, forward(), adjoint());
    ::aad::verify::v1(spec_expsum, forward(), adjoint());
    ::aad::verify::v1(spec_asym, forward(), adjoint());
    ::aad::verify::v1(spec_far, forward(), adjoint());
}
TEST_CASE("V2 dot-product: debye3") {
    ::aad::verify::v2(spec_cheb, forward(), adjoint());
    ::aad::verify::v2(spec_expsum, forward(), adjoint());
    ::aad::verify::v2(spec_asym, forward(), adjoint());
    ::aad::verify::v2(spec_far, forward(), adjoint());
}
TEST_CASE("V3 contract: debye3") {
    ::aad::verify::v3(spec_cheb, forward(), adjoint());
    ::aad::verify::v3(spec_expsum, forward(), adjoint());
    ::aad::verify::v3(spec_asym, forward(), adjoint());
    ::aad::verify::v3(spec_far, forward(), adjoint());
}
