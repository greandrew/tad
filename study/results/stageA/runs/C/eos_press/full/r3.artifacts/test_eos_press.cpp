// tests/adjoint/test_eos_press.cpp — V1/V2/V3 for eos_press (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierC/eos_press.hpp"
#include "src/adjoint/eos_press_adj.hpp"

// eos_press(rho, T, phase): rho, T differentiated; phase is an R7 int, fixed per case in the wrapper lambdas.
// The forward's own branches (cold-curve form, electronic term) depend on phase only, so every phase 0-6 gets
// its own spec; phase outside 0-6 returns NaN and is not tested (V3 compares values and NaN != NaN).
// Domains: rho from just below the reference density rho0 = mmol/V0 up to ~2.5x compression, T 300 K (Fe liquid:
// 1000 K) to several thousand K. Hand-chosen points: (rho0, T0) where eta = 1 and Eth = Eth0 (Pth = 0), and the
// domain corners (V1 and V2/V3 lists).
// Kinks: only inside debye3, at its region boundaries r = 4 (Chebyshev | exp-sum) and 35.35 (exp-sum | asymptotic),
// r = Theta/T or Theta/T0. The regions agree there to rounding (a value jump of a few ulp, below V1's resolution
// as debye3's own count flips are), so they are not V1 kinks; the hand points still keep >= 10h from them. For the
// silicates r0 = Theta(rho)/300 crosses 4 inside the rho domain (Fo near rho = 4.35): V1 points on both sides
// (Fo rho = 4.30 -> r0 ~ 3.97, rho = 4.40 -> r0 ~ 4.02; 10h in r0 ~ 1.5e-4), a V2/V3 point near the crossing.
// r1 = Theta/T reaches the exp-sum and asymptotic regions only at low T: two extra Fo specs, T in [60, 150]
// (r1 ~ 6-21, exp-sum only) and T in [15, 25] (r1 ~ 36.4-85, asymptotic only, >= 1.0 above 35.35).
namespace {

struct phase_case {
    const char* name;
    int phase;
    aad::verify::range rho, T;
    std::vector<std::array<double, 2>> v1, v23;
};

const phase_case cases[] = {
    {"eos_press Fe hcp", 0, {8.0, 20.0}, {300.0, 6000.0},
     {{8.43, 300.0}, {8.0, 300.0}, {20.0, 6000.0}, {12.0, 3000.0}},
     {{8.43, 300.0}, {8.0, 300.0}, {20.0, 6000.0}}},
    {"eos_press Fe liquid", 1, {6.5, 16.0}, {1000.0, 8000.0},
     {{55.845 / 7.957, 1811.0}, {6.5, 1000.0}, {16.0, 8000.0}, {10.0, 4000.0}},
     {{55.845 / 7.957, 1811.0}, {6.5, 1000.0}, {16.0, 8000.0}}},
    {"eos_press Fo", 2, {3.1, 5.0}, {300.0, 3000.0},
     {{140.6915 / 43.67, 300.0}, {4.30, 300.0}, {4.40, 300.0}, {4.40, 2000.0}, {5.0, 3000.0}},
     {{140.6915 / 43.67, 300.0}, {4.35, 300.0}, {3.1, 300.0}, {5.0, 3000.0}}},
    {"eos_press Wds", 3, {3.3, 5.5}, {300.0, 3000.0},
     {{140.6915 / 40.54, 300.0}, {3.3, 300.0}, {5.5, 3000.0}, {4.5, 1500.0}},
     {{140.6915 / 40.54, 300.0}, {3.3, 300.0}, {5.5, 3000.0}}},
    {"eos_press Rwd", 4, {3.4, 5.8}, {300.0, 3000.0},
     {{140.6915 / 39.5, 300.0}, {3.4, 300.0}, {5.8, 3000.0}, {4.5, 1500.0}},
     {{140.6915 / 39.5, 300.0}, {3.4, 300.0}, {5.8, 3000.0}}},
    {"eos_press Brg", 5, {3.9, 7.0}, {300.0, 5000.0},
     {{100.3875 / 25.206, 300.0}, {3.9, 300.0}, {7.0, 5000.0}, {5.5, 2500.0}},
     {{100.3875 / 25.206, 300.0}, {3.9, 300.0}, {7.0, 5000.0}}},
    {"eos_press PPv", 6, {4.0, 7.5}, {300.0, 5000.0},
     {{100.3875 / 24.73, 300.0}, {4.0, 300.0}, {7.5, 5000.0}, {6.0, 2500.0}},
     {{100.3875 / 24.73, 300.0}, {4.0, 300.0}, {7.5, 5000.0}}},
    {"eos_press Fo cold", 2, {3.1, 5.0}, {60.0, 150.0},
     {{3.1, 60.0}, {5.0, 150.0}, {4.0, 100.0}},
     {{3.1, 60.0}, {5.0, 150.0}}},
    {"eos_press Fo very cold", 2, {3.1, 5.0}, {15.0, 25.0},
     {{3.1, 25.0}, {5.0, 15.0}, {4.0, 20.0}},
     {{3.1, 25.0}, {5.0, 15.0}}},
};

auto forward_at(const phase_case& c) {
    return [p = c.phase](auto rho, auto T) { return eos_press(rho, T, p); };
}
auto adjoint_at(const phase_case& c) {
    return [p = c.phase](aad::ad<double>& rho, aad::ad<double>& T, aad::ad<double>& y) { eos_press_adj(rho, T, p, y); };
}
aad::verify::spec<2> make_spec(const phase_case& c) {
    return aad::verify::spec<2>{c.name, {c.rho, c.T}, c.v1, c.v23};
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
