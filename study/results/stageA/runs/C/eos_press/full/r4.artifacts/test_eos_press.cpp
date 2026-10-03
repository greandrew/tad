// tests/adjoint/test_eos_press.cpp — V1/V2/V3 for eos_press (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierC/eos_press.hpp"
#include "src/adjoint/eos_press_adj.hpp"

// eos_press(rho, T, phase): rho, T differentiated; phase is R7, fixed per case by the wrapper lambdas below. The
// source-level branches (cold curve BM3 / Vinet / Keane, electronic term) depend on phase only, so each phase
// exercises one fixed arm: BM3 = 2, 3, 4; Vinet = 0, 1, 5; Keane = 6; electronic = 1. The input-dependent kinks
// are debye3's region boundaries in z1 = Theta(rho)/T and z0 = Theta(rho)/T0 (T0 = 300 K, 1811 K for Fe liquid):
// z = 4 (Chebyshev | exp-sum) and z = 35.35 (exp-sum | asymptotic). Domains keep every random point on one side,
// far more than 10h away (h = eps^(1/3) * max(|x|, D) ~ 6e-6 D, a relative change in z of < 1e-3):
//   Fe hcp  rho [8, 16]     T [300, 6000]   z1 <= 2.9, z0 <= 2.9
//   Fe liq  rho [6.5, 14]   T [1500, 8000]  z1 <= 0.46, z0 <= 0.38
//   Fo      rho [3.0, 4.2]  T [300, 3000]   z1, z0 <= 3.92
//   Wds     rho [3.3, 4.3]  T [300, 3000]   z1, z0 <= 3.77
//   Rwd     rho [3.5, 4.4]  T [300, 3000]   z1, z0 <= 3.87
//   Brg     rho [4.6, 6.0]  T [1000, 4000]  z1 <= 1.62, z0 in [4.06, 5.4] (exp-sum; z0 = 4 at rho ~ 4.545)
//   PPv     rho [5.4, 7.0]  T [1000, 4000]  z1 <= 1.6,  z0 in [4.10, 5.5] (exp-sum; z0 = 4 at rho ~ 5.285)
// Hand-chosen V1 points on the other side of each kink: Fo at rho = 3.2217 (Theta ~ 949) with T = 200 (z1 = 4.7,
// exp-sum), T = 28 (z1 = 33.9, exp-sum) and T = 26 (z1 = 36.5, asymptotic); Brg rho = 4.2 (z0 = 3.6) and PPv
// rho = 5.0 (z0 = 3.74), Chebyshev side. V2/V3 points sit on the kinks: Fo T = 237.25 (z1 = 4), T = 26.846
// (z1 = 35.35), Brg rho = 4.545 and PPv rho = 5.285 (z0 = 4). Phase ids outside 0-6 return NaN (not tested: V3
// compares values and NaN != NaN).
namespace {

struct phase_case {
    const char* name;
    int phase;
    aad::verify::range rho, T;
    std::vector<std::array<double, 2>> v1_points;
    std::vector<std::array<double, 2>> v23_points;
};

const phase_case cases[] = {
    {"eos_press Fe hcp", 0, {8.0, 16.0}, {300.0, 6000.0},
     {{8.43, 300.0}, {16.0, 6000.0}},
     {{8.43, 300.0}, {16.0, 6000.0}}},
    {"eos_press Fe liquid", 1, {6.5, 14.0}, {1500.0, 8000.0},
     {{7.0184, 1811.0}, {14.0, 8000.0}},
     {{7.0184, 1811.0}, {14.0, 8000.0}}},
    {"eos_press Fo", 2, {3.0, 4.2}, {300.0, 3000.0},
     {{3.2217, 200.0}, {3.2217, 28.0}, {3.2217, 26.0}, {4.2, 300.0}},
     {{3.2217, 237.25}, {3.2217, 26.846}, {3.2217, 200.0}, {4.2, 300.0}}},
    {"eos_press Wds", 3, {3.3, 4.3}, {300.0, 3000.0},
     {{3.47, 300.0}, {4.3, 3000.0}},
     {{3.47, 300.0}, {4.3, 3000.0}}},
    {"eos_press Rwd", 4, {3.5, 4.4}, {300.0, 3000.0},
     {{3.56, 300.0}, {4.4, 3000.0}},
     {{3.56, 300.0}, {4.4, 3000.0}}},
    {"eos_press Brg", 5, {4.6, 6.0}, {1000.0, 4000.0},
     {{4.2, 2000.0}, {6.0, 4000.0}},
     {{4.545, 2000.0}, {4.2, 2000.0}, {6.0, 4000.0}}},
    {"eos_press PPv", 6, {5.4, 7.0}, {1000.0, 4000.0},
     {{5.0, 2500.0}, {7.0, 4000.0}},
     {{5.285, 2500.0}, {5.0, 2500.0}, {7.0, 4000.0}}},
};

auto forward_at(const phase_case& c) {
    return [phase = c.phase](auto rho, auto T) { return eos_press(rho, T, phase); };
}
auto adjoint_at(const phase_case& c) {
    return [phase = c.phase](aad::ad<double>& rho, aad::ad<double>& T, aad::ad<double>& y) {
        eos_press_adj(rho, T, phase, y);
    };
}
aad::verify::spec<2> make_spec(const phase_case& c) {
    return aad::verify::spec<2>{c.name, {c.rho, c.T}, c.v1_points, c.v23_points};
}

}  // namespace

TEST_CASE("V1 finite difference: eos_press") {
    for (const auto& c : cases) ::aad::verify::v1(make_spec(c), forward_at(c), adjoint_at(c));
}
TEST_CASE("V2 dot-product: eos_press") {
    for (const auto& c : cases) ::aad::verify::v2(make_spec(c), forward_at(c), adjoint_at(c));
}
TEST_CASE("V3 contract: eos_press") {
    for (const auto& c : cases) ::aad::verify::v3(make_spec(c), forward_at(c), adjoint_at(c));
}
