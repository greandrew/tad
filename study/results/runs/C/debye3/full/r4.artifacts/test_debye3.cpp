// tests/adjoint/test_debye3.cpp — V1/V2/V3 for debye3 (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierC/debye3.hpp"
#include "src/adjoint/debye3_adj.hpp"

#include <cmath>
#include <vector>

// debye3(x), x >= 0: region thresholds (recorded branches) x_series = 2 sqrt2 sqrt(eps) = 4.2147e-8 (<),
// 4 (<=), x_expsum = -(ln2 + ln eps) = 35.3505 (<), xcut = -ln(DBL_MIN) = 708.396 (<). Each region is one
// spec whose domain keeps every random point and V1 point >= 10h from the thresholds (h = eps^(1/3) *
// max(|x|, D), eps^(1/3) = 6.06e-6, D the domain magnitude). In the exponential-sum region the recorded
// count nexp = floor(xcut / x) changes at x = xcut / k; the dropped/added term is ~3 e^{-xcut} ~ 1e-308,
// far below V1's resolution, so it is not a kink (DESIGN §9) and V1 includes a point exactly on one
// (x = xcut / 100). V2/V3 points sit exactly on every threshold and one ulp on the other side.
// x < 0 (NaN, GSL's domain error) is outside the domain: V3 cannot compare NaN values.

namespace {

constexpr double x_series = 2.0 * 1.41421356237309504880168872421 * 1.4901161193847656e-08;
constexpr double x_expsum = -(0.69314718055994530942 + (-3.6043653389117154e+01));
constexpr double xcut = -(-7.0839641853226408e+02);

using pt = std::array<double, 1>;

std::vector<aad::verify::spec<1>> specs() {
    const double below_series = std::nextafter(x_series, 0.0);
    const double above_4 = std::nextafter(4.0, 5.0);
    const double below_expsum = std::nextafter(x_expsum, 0.0);
    const double below_xcut = std::nextafter(xcut, 0.0);
    return {
        // Series 1 - 3x/8 + x^2/20: 10h <= 2.5e-12, lower end 1e-9 keeps x - h >= 0.
        {"debye3 series", {{1e-9, 4.1e-8}},
         {pt{1e-9}, pt{2e-8}, pt{4.1e-8}},
         {pt{0.0}, pt{1e-12}, pt{below_series}}},
        // Chebyshev (Clenshaw, order 16) minus 0.375 x: 10h <= 2.4e-4.
        {"debye3 chebyshev", {{1e-3, 3.99}},
         {pt{1e-3}, pt{0.5}, pt{2.0}, pt{3.0}, pt{3.999}},
         {pt{x_series}, pt{1e-6}, pt{2.0}, pt{4.0}}},
        // Exponential sum with nexp = floor(xcut / x) terms (bounded loop): 10h <= 2.2e-3.
        {"debye3 exponential sum", {{4.01, 35.3}},
         {pt{4.01}, pt{xcut / 100.0}, pt{10.0}, pt{20.0}, pt{35.3}},
         {pt{above_4}, pt{xcut / 100.0}, pt{xcut / 20.0}, pt{below_expsum}}},
        // Asymptotic (pi^4/5 - 3(6 + 6x + 3x^2 + x^3) e^{-x}) / x^3: 10h <= 4.3e-2.
        {"debye3 asymptotic", {{35.5, 708.0}},
         {pt{35.5}, pt{100.0}, pt{708.0}},
         {pt{x_expsum}, pt{below_xcut}}},
        // pi^4 / (5 x^3): 10h <= 6.1e-2.
        {"debye3 large", {{709.0, 1000.0}},
         {pt{709.0}, pt{1000.0}},
         {pt{xcut}, pt{1e5}}},
    };
}

auto forward() {
    return [](auto... x) { return debye3(x...); };
}
auto adjoint() {
    return [](auto&... a) { debye3_adj(a...); };
}

}  // namespace

TEST_CASE("V1 finite difference: debye3") {
    for (const auto& s : specs()) ::aad::verify::v1(s, forward(), adjoint());
}
TEST_CASE("V2 dot-product: debye3") {
    for (const auto& s : specs()) ::aad::verify::v2(s, forward(), adjoint());
}
TEST_CASE("V3 contract: debye3") {
    for (const auto& s : specs()) ::aad::verify::v3(s, forward(), adjoint());
}
