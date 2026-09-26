// tests/adjoint/test_debye3.cpp — V1/V2/V3 for debye3 (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierC/debye3.hpp"
#include "src/adjoint/debye3_adj.hpp"

// debye3(x), x >= 0 (x < 0 returns NaN, which V3's value check cannot compare: not tested).
// Region boundaries (recorded branches b1 … b4): x_series = 2·√2·√ε ≈ 4.21e-8, 4, x_expsum ≈ 35.3505,
// xcut ≈ 708.396. The exp-sum arm's recorded count nexp = ⌊xcut/x⌋ changes at x = xcut/k; the
// dropped/added term is ∝ e^{-xcut} ≈ 2e-308, far below V1's resolution (§9), so it is not a kink.
// Three domains, so that the V1 step h = ε^{1/3}·max(|x|, D) fits each region:
// - small [0, 1e-4]: h ≈ 6.1e-10, 10h ≈ 6.1e-9; series point 2e-8 and Chebyshev point 1e-7 sit
//   ≥ 10h from x_series (and from 0);
// - main [0, 60]: h ≈ 3.6e-4, 10h ≈ 3.6e-3; V1 points 3.99/4.01 and 35.34/35.36 are ≥ 0.0095 from
//   the kinks at 4 and x_expsum; interior points in the Chebyshev, exp-sum and asymptotic arms;
// - large [500, 900]: h ≈ 5.5e-3, 10h ≈ 0.055; V1 points xcut ± 0.1.
// V2/V3 points sit exactly on each boundary (0, x_series, 4, x_expsum, xcut) and on a count flip
// x = xcut/21.
namespace {

constexpr double x_series = 2.0 * 1.41421356237309504880168872421 * 1.4901161193847656e-08;
constexpr double x_expsum = -(0.69314718055994530942 + (-3.6043653389117154e+01));
constexpr double xcut = -(-7.0839641853226408e+02);

const aad::verify::spec<1> spec_small{
    "debye3 small x",
    {{0.0, 1e-4}},
    {{2e-8}, {1e-7}, {1e-6}},                          // V1 extra points
    {{0.0}, {2e-8}, {x_series}, {1e-7}},              // V2/V3 extra points
};

const aad::verify::spec<1> spec_main{
    "debye3",
    {{0.0, 60.0}},
    {{0.5}, {1.3}, {2.0}, {3.99}, {4.01}, {7.08}, {10.0}, {20.0}, {33.7}, {35.34}, {35.36}, {45.0}, {60.0}},
    {{4.0}, {x_expsum}, {xcut / 21.0}, {xcut / 100.0}, {3.99}, {4.01}, {35.34}, {35.36}},
};

const aad::verify::spec<1> spec_large{
    "debye3 large x",
    {{500.0, 900.0}},
    {{600.0}, {xcut - 0.1}, {xcut + 0.1}, {800.0}},
    {{xcut}, {xcut - 0.1}, {xcut + 0.1}},
};

auto forward() {
    return [](auto... x) { return debye3(x...); };
}
auto adjoint() {
    return [](auto&... a) { debye3_adj(a...); };
}

}  // namespace

TEST_CASE("V1 finite difference: debye3") {
    ::aad::verify::v1(spec_small, forward(), adjoint());
    ::aad::verify::v1(spec_main, forward(), adjoint());
    ::aad::verify::v1(spec_large, forward(), adjoint());
}
TEST_CASE("V2 dot-product: debye3") {
    ::aad::verify::v2(spec_small, forward(), adjoint());
    ::aad::verify::v2(spec_main, forward(), adjoint());
    ::aad::verify::v2(spec_large, forward(), adjoint());
}
TEST_CASE("V3 contract: debye3") {
    ::aad::verify::v3(spec_small, forward(), adjoint());
    ::aad::verify::v3(spec_main, forward(), adjoint());
    ::aad::verify::v3(spec_large, forward(), adjoint());
}
