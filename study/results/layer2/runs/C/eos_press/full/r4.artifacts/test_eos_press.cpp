// tests/adjoint/test_eos_press.cpp — V1/V2/V3 for eos_press (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierC/eos_press.hpp"
#include "src/adjoint/eos_press_adj.hpp"

#include <array>

// eos_press(rho, T, phase): phase is not differentiated (R7), so it is not a driver argument: each case fixes it in
// the wrapper lambdas below, one case per phase 0-6 (covers the BM3, Vinet and Keane cold-curve arms and the
// electronic / non-electronic thermal arms). Domains: rho from about the zero-pressure density rho0 = mmol / V0 up to
// strong compression, T > 0 (both enter pow / log / division, so both stay positive).
// debye3 switches arms at Theta/T = 4 and Theta/T0 = 4 (Chebyshev / exp-sum); both arms evaluate D3 to rounding, so
// the switch is not a kink of the value or of the derivative beyond rounding; the hand-chosen points still exercise
// both arms: at rho = rho0 (x = V/V0 = 1 up to rounding, so Theta = Theta0) T = 1.25 Theta0/4 (Chebyshev, Theta/T =
// 3.2) and T = 0.75 Theta0/4 (exp-sum, Theta/T = 5.33), each > 16 K from the switch, 10h_T <= 0.4 K. The V2/V3 list
// adds T = Theta0/4, on the switch. Theta/T0 may pass 4 (exp-sum for the T0 term) at the compressed end of the
// phase 2-6 domains; Theta/T stays well below the next switch (35.35) on these domains.

namespace {

struct phase_case {
    const char* name;
    int phase;
    aad::verify::range rho, T;
    double rho0, Theta0;
};

auto forward_at(const phase_case& c) {
    return [c](auto rho, auto T) { return eos_press(rho, T, c.phase); };
}

auto adjoint_at(const phase_case& c) {
    return [c](aad::ad<double>& rho, aad::ad<double>& T, aad::ad<double>& out) { eos_press_adj(rho, T, c.phase, out); };
}

aad::verify::spec<2> make_spec(const phase_case& c) {
    const std::array<double, 2> cheb{c.rho0, 1.25 * c.Theta0 / 4.0};
    const std::array<double, 2> expsum{c.rho0, 0.75 * c.Theta0 / 4.0};
    const std::array<double, 2> on_switch{c.rho0, c.Theta0 / 4.0};
    return aad::verify::spec<2>{
        c.name,
        {c.rho, c.T},
        {cheb, expsum},              // V1 extra points (>= 10h from the debye3 switch)
        {cheb, expsum, on_switch},   // V2/V3 extra points (on_switch sits on it)
    };
}

constexpr double mFe = 55.845;
constexpr double mOl = 2 * 24.305 + 28.0855 + 4 * 15.999;   // Fo / Wds / Rwd molar mass
constexpr double mPv = 24.305 + 28.0855 + 3 * 15.999;       // Brg / PPv molar mass

const phase_case cases[] = {
    {"eos_press Fe hcp", 0, {8.0, 14.0}, {300.0, 6000.0}, 8.43, 322.0},
    {"eos_press Fe liquid", 1, {6.5, 12.0}, {1000.0, 6000.0}, mFe / 7.957, 263.0},
    {"eos_press Fo", 2, {3.0, 5.0}, {300.0, 3000.0}, mOl / 43.67, 949.0},
    {"eos_press Wds", 3, {3.3, 5.0}, {300.0, 3000.0}, mOl / 40.54, 921.0},
    {"eos_press Rwd", 4, {3.4, 5.5}, {300.0, 3000.0}, mOl / 39.5, 929.0},
    {"eos_press Brg", 5, {3.9, 6.5}, {300.0, 4000.0}, mPv / 25.206, 1000.0},
    {"eos_press PPv", 6, {4.0, 7.0}, {300.0, 5000.0}, mPv / 24.73, 848.0},
};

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
