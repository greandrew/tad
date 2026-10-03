// tests/adjoint/test_debye3.cpp — V1/V2/V3 for debye3 (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierC/debye3.hpp"
#include "src/adjoint/debye3_adj.hpp"

// debye3(x), x >= 0: six regions split at x_series = 4.2146848510894035e-08 (series | Chebyshev low),
// 2 (Chebyshev low 0.99*d0 - 0.375x | Chebyshev high d0 - 0.375x, 2 itself is low; a jump in the value),
// 4 (Chebyshev | exp-sum, 4 itself is Chebyshev), x_expsum = 35.35050620855721 (exp-sum | asymptotic) and
// xcut = 708.39641853226408 (asymptotic | pi^4/(5x^3)); x < 0 returns NaN (domain error, not tested: V3
// compares values and NaN != NaN). The regions differ in scale by ten orders of magnitude (the series region
// is 4e-8 wide), and the V1 step scales with the domain magnitude, so each region gets its own spec whose
// domain keeps every random point >= 10h from both region boundaries (h = eps^(1/3) * max(|x|, D)):
//   series     [0, 4e-8]       10h ~ 2.4e-12, 2.1e-9 below x_series
//   Cheb. low  [1e-3, 1.999]   10h ~ 1.2e-4,  1e-3 from 0 / x_series and from 2
//   Cheb. high [2.001, 3.999]  10h ~ 2.4e-4,  1e-3 from 2 and from 4
//   exp-sum    [4.01, 35.3]    10h ~ 2.1e-3,  0.01 above 4, 0.05 below x_expsum
//   asymptotic [35.4, 708.3]   10h ~ 0.043,   0.0495 above x_expsum, 0.096 below xcut
//   tail       [708.5, 1000]   10h ~ 0.061,   0.104 above xcut
// Exp-sum count n = floor(xcut / x) flips at x = xcut/m; the term added or dropped is ~exp(-xcut) ~ 1e-308,
// far below V1's resolution (DESIGN §9), so a flip is not a kink: xcut/100 is a V1 point as well as a V2/V3 one.
// V2/V3 extra points sit exactly on each region boundary (the value selects the arm on the far side).
namespace {

const auto fwd = [](auto... x) { return debye3(x...); };
const auto adj = [](auto&... a) { debye3_adj(a...); };

const aad::verify::spec<1> specs[] = {
    {"debye3 series",
     {{0.0, 4e-8}},
     {{1e-9}, {2e-8}, {4e-8}},
     {{0.0}, {2e-8}, {4.2146848510894035e-08}}},
    {"debye3 chebyshev low",
     {{1e-3, 1.999}},
     {{1e-3}, {0.5}, {1.999}},
     {{4.2146848510894035e-08}, {1e-3}, {2.0}}},
    {"debye3 chebyshev high",
     {{2.001, 3.999}},
     {{2.001}, {3.0}, {3.999}},
     {{2.0000000000000004}, {3.0}, {4.0}}},
    {"debye3 expsum",
     {{4.01, 35.3}},
     {{4.01}, {7.0839641853226408}, {20.0}, {35.3}},
     {{4.0000000000000009}, {7.0839641853226408}, {20.0}, {35.35050620855721}}},
    {"debye3 asymptotic",
     {{35.4, 708.3}},
     {{35.4}, {100.0}, {708.3}},
     {{35.35050620855721}, {100.0}, {708.39641853226408}}},
    {"debye3 tail",
     {{708.5, 1000.0}},
     {{708.5}, {1000.0}},
     {{708.39641853226408}, {1000.0}}},
};

}  // namespace

TEST_CASE("V1 finite difference: debye3") {
    for (const auto& s : specs) ::aad::verify::v1(s, fwd, adj);
}
TEST_CASE("V2 dot-product: debye3") {
    for (const auto& s : specs) ::aad::verify::v2(s, fwd, adj);
}
TEST_CASE("V3 contract: debye3") {
    for (const auto& s : specs) ::aad::verify::v3(s, fwd, adj);
}
