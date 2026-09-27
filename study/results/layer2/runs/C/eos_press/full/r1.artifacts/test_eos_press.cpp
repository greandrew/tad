// tests/adjoint/test_eos_press.cpp — V1/V2/V3 for eos_press (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierC/eos_press.hpp"
#include "src/adjoint/eos_press_adj.hpp"

// eos_press(rho, T, phase): the differentiated arguments are rho > 0 and T > 0; phase (0-6) is an R7 int, so it is
// not a driver argument: each case fixes it in the wrapper lambdas below (one spec per phase, so every cold-curve
// arm — BM3 phases 2-4, Vinet 0, 1, 5, Keane 6 — and the electronic term (phase 1) is exercised).
// The phase branches depend on the phase only, never on rho or T: no kink inside a case. pow/log/exp see
// eta, x > 0 for rho > 0. The only switches the inputs can move are debye3's arm switches at z = Theta/T and
// z0 = Theta/T0 equal to 4 and 35.35 (debye3_adj is verified on each arm). Theta stays below ~1850 K and T >= 300 K,
// so 35.35 is never reached; 4 lies inside the Fo, Wds, Rwd, Brg and PPv domains (z0 runs from ~3.1-3.4 at rho0 to
// ~4.2-6.1 at the densest point, z likewise at low T), so both Chebyshev and exp-sum arms are exercised. Every
// hand-chosen V1 point has z, z0 at least 0.05 from 4 (10h is ~1e-4 relative). The harness also adds its 8 seeded
// random points per phase; one could land within 10h of z = 4 (or z0 = 4) with probability ~1e-4, and debye3's
// two arms agree there to rounding, so such a point would not disturb V1.
// Domains: rho from about the zero-pressure density rho0 = mmol/V0 to ~1.7 rho0; T from 300 K (1000 K for liquid Fe)
// to 4000 K (6000 K). Hand-chosen points: rho0 and T = T0 (Pcold = P0, Pth = 0; x = 1 exactly for phase 0),
// strong compression at high T, and (V2/V3 only) phase 0 at rho0 with T = Theta0/4 = 80.5 K, z = 4 exactly on
// debye3's Chebyshev / exp-sum switch.

namespace {

struct phase_case {
    const char* name;
    int phase;
    double rho_lo, rho_hi, T_lo, T_hi;
    std::vector<std::array<double, 2>> v1;
    std::vector<std::array<double, 2>> v23;
};

auto forward_at(int phase) {
    return [phase](auto rho, auto T) { return eos_press(rho, T, phase); };
}

auto adjoint_at(int phase) {
    return [phase](aad::ad<double>& rho, aad::ad<double>& T, aad::ad<double>& out) { eos_press_adj(rho, T, phase, out); };
}

aad::verify::spec<2> make_spec(const phase_case& c) {
    return aad::verify::spec<2>{c.name, {{c.rho_lo, c.rho_hi}, {c.T_lo, c.T_hi}}, c.v1, c.v23};
}

const phase_case cases[] = {
    {"eos_press Fe hcp", 0, 8.43, 14.0, 300.0, 4000.0,
     {{8.43, 300.0}, {13.5, 3900.0}, {10.0, 1500.0}},
     {{8.43, 300.0}, {13.5, 3900.0}, {10.0, 1500.0}, {8.43, 80.5}}},
    {"eos_press Fe liquid", 1, 7.0, 12.0, 1000.0, 6000.0,
     {{55.845 / 7.957, 1811.0}, {11.8, 5900.0}, {9.0, 2500.0}},
     {{55.845 / 7.957, 1811.0}, {11.8, 5900.0}, {9.0, 2500.0}, {7.0, 1000.0}}},
    {"eos_press Fo", 2, 3.2, 5.0, 300.0, 4000.0,
     {{3.2217, 300.0}, {4.9, 3900.0}, {4.0, 1500.0}},
     {{3.2217, 300.0}, {4.9, 3900.0}, {4.0, 1500.0}}},
    {"eos_press Wds", 3, 3.45, 5.5, 300.0, 4000.0,
     {{3.4705, 300.0}, {5.4, 3900.0}, {4.5, 1500.0}},
     {{3.4705, 300.0}, {5.4, 3900.0}, {4.5, 1500.0}}},
    {"eos_press Rwd", 4, 3.55, 5.8, 300.0, 4000.0,
     {{3.5618, 300.0}, {5.7, 3900.0}, {4.5, 1500.0}},
     {{3.5618, 300.0}, {5.7, 3900.0}, {4.5, 1500.0}}},
    {"eos_press Brg", 5, 3.95, 6.5, 300.0, 4000.0,
     {{3.9828, 300.0}, {6.4, 3900.0}, {5.0, 1500.0}},
     {{3.9828, 300.0}, {6.4, 3900.0}, {5.0, 1500.0}}},
    {"eos_press PPv", 6, 4.05, 7.0, 300.0, 4000.0,
     {{4.0594, 300.0}, {6.9, 3900.0}, {5.5, 1500.0}},
     {{4.0594, 300.0}, {6.9, 3900.0}, {5.5, 1500.0}}},
};

}  // namespace

TEST_CASE("V1 finite difference: eos_press") {
    for (const auto& c : cases) ::aad::verify::v1(make_spec(c), forward_at(c.phase), adjoint_at(c.phase));
}
TEST_CASE("V2 dot-product: eos_press") {
    for (const auto& c : cases) ::aad::verify::v2(make_spec(c), forward_at(c.phase), adjoint_at(c.phase));
}
TEST_CASE("V3 contract: eos_press") {
    for (const auto& c : cases) ::aad::verify::v3(make_spec(c), forward_at(c.phase), adjoint_at(c.phase));
}
