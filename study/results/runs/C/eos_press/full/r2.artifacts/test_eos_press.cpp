// tests/adjoint/test_eos_press.cpp — V1/V2/V3 for eos_press (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierC/eos_press.hpp"
#include "src/adjoint/eos_press_adj.hpp"

// eos_press(rho, T, phase): rho, T differentiated; phase is an R7 int fixed per case in the wrapper lambdas below.
// Phases 0-6 select the cold curve (Vinet 0, 1, 5; BM3 2, 3, 4; Keane 6) and the thermal type (electronic term
// only for 1); an id outside 0-6 gives NaN and is not tested (V3 compares values, NaN != NaN). The only kinks are
// debye3's region boundaries in its two arguments Theta/T and Theta/T0 (Chebyshev <= 4 < exp-sum < 35.35 <
// asymptotic; the exp-sum count flips are below V1's resolution, see test_debye3.cpp). Domains are each phase's
// compressed range around rho0 = mmol/V0 with T >= 300; there Theta/T0 stays Chebyshev except for Brg (crosses 4
// near rho = 4.54) and PPv (near rho = 5.3), and Theta/T crosses 4 only near T = 300-420 for those two; a random
// point inside the 10h band (relative width ~1e-4) would show in V1's per-point INFO. Hand-chosen V1 points put
// Theta/T in each debye3 region (Chebyshev at high T, exp-sum at T ~ 50-300, asymptotic at T ~ 5-30), T = T0 for Fe
// liquid (Eth = Eth0, electronic factor zero) and rho = rho0 (eta = 1); all have Theta/T and Theta/T0 at >= 2 % from
// 4 and 35.35 (>> 10h). V2/V3 add points close to a boundary: Fo Theta/T ~ 4, Brg Theta/T0 ~ 4, Fe hcp Theta/T ~ 35.
namespace {

struct phase_case {
    const char* name;
    int phase;
    aad::verify::range rho, T;
    std::vector<std::array<double, 2>> v1, v23;
};

const phase_case cases[] = {
    {"eos_press Fe hcp", 0, {8.0, 14.0}, {300.0, 6000.0},
     {{10.0, 1000.0}, {10.0, 50.0}, {10.0, 5.0}, {13.5, 5500.0}, {8.43, 300.0}},
     {{10.0, 1000.0}, {10.0, 50.0}, {10.0, 5.0}, {13.5, 5500.0}, {8.43, 300.0}, {10.0, 12.65}}},
    {"eos_press Fe liquid", 1, {6.5, 13.0}, {1000.0, 6000.0},
     {{10.0, 1811.0}, {10.0, 50.0}, {10.0, 5.0}, {7.018, 3000.0}},
     {{10.0, 1811.0}, {10.0, 50.0}, {10.0, 5.0}, {7.018, 3000.0}}},
    {"eos_press Fo", 2, {3.0, 4.0}, {300.0, 2500.0},
     {{3.5, 2000.0}, {3.5, 100.0}, {3.5, 20.0}, {3.2217, 300.0}},
     {{3.5, 2000.0}, {3.5, 100.0}, {3.5, 20.0}, {3.2217, 300.0}, {3.5, 257.17}}},
    {"eos_press Wds", 3, {3.3, 4.2}, {300.0, 2500.0},
     {{3.8, 2000.0}, {3.8, 100.0}, {3.8, 20.0}},
     {{3.8, 2000.0}, {3.8, 100.0}, {3.8, 20.0}}},
    {"eos_press Rwd", 4, {3.4, 4.4}, {300.0, 2500.0},
     {{4.0, 2000.0}, {4.0, 100.0}, {4.0, 20.0}},
     {{4.0, 2000.0}, {4.0, 100.0}, {4.0, 20.0}}},
    {"eos_press Brg", 5, {3.9, 6.0}, {300.0, 4500.0},
     {{4.0, 2000.0}, {4.0, 100.0}, {5.5, 300.0}, {5.5, 30.0}},
     {{4.0, 2000.0}, {4.0, 100.0}, {5.5, 300.0}, {5.5, 30.0}, {4.54, 300.0}}},
    {"eos_press PPv", 6, {4.8, 6.5}, {300.0, 5000.0},
     {{5.0, 2000.0}, {5.0, 100.0}, {6.3, 300.0}, {6.3, 30.0}},
     {{5.0, 2000.0}, {5.0, 100.0}, {6.3, 300.0}, {6.3, 30.0}}},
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
