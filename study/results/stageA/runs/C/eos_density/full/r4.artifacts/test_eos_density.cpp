// tests/adjoint/test_eos_density.cpp — V1/V2/V3 for eos_density (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierC/eos_density.hpp"
#include "src/adjoint/eos_density_adj.hpp"

// eos_density(P, T, rho_guess, phase): P (microbar), T (K) and rho_guess (g/cm^3) differentiated; phase is an R7
// control integer, fixed per case in the wrapper lambdas below (ids 0-6; an unknown id or an out-of-range / non-finite
// input gives NaN, which V3 cannot compare, so those arms are not tested). Every case has two specs: a valid guess
// (rho_guess >= 0.5 with a positive slope eos_dP there, so the iteration starts at the guess) and the default start
// (rho_guess in [-1, 0.4], MAGRATHEA's -1 flag). Domains are each phase's MAGRATHEA stability range, restricted where the
// Newton iteration from the default start converges within 100 iterations (Fe hcp and Fe liquid fail at ~10 GPa and
// T >= 4500 K, so their P starts higher). Kinks: the start switch rho_guess < 0.5 (V1 points 0.49 / 0.51, >> 10h =
// 1.5e-3 away; at 0.51 the slope is negative on Fe hcp and Fo, so both take the default start, 0.51 through
// d_guess < 0) and the slope test at the guess (guess 5 on Fe hcp, slope -5.1, takes the default start);
// the converged root does not depend on the start, the step limits, the Newton/limited branches or the iteration count
// beyond the 1e-11 stopping tolerance, far below V1's resolution (DESIGN §9). Fe liquid is the only phase with
// below_P0 reachable (P0 = 1e-4 GPa = 1e6 microbar): the "below P0" spec (P <= 9e5, rho = start) and the "above P0"
// spec (P >= 1.01e6) keep V1 points >= 1e3 microbar from the flip with h <= 12; V2/V3 sit exactly on it (P = 1e6,
// Pg == P0 is not below). V2/V3 also take P = 0 (Fo at its zero-pressure density) and rho_guess = 0.5 exactly.
namespace {

struct density_case {
    const char* name;
    int phase;
    aad::verify::range P, T, g;
    std::vector<std::array<double, 3>> v1;
    std::vector<std::array<double, 3>> v23;
};

const density_case cases[] = {
    {"eos_density 0 Fe hcp guess", 0, {2e11, 3e13}, {300.0, 4000.0}, {7.5, 25.0},
     {{1e12, 1000.0, 0.49}, {1e12, 1000.0, 0.51}, {1e12, 1000.0, 5.0}, {2.5e13, 3500.0, 24.0}},
     {{1e12, 1000.0, 0.5}, {1e12, 1000.0, 5.0}}},
    {"eos_density 0 Fe hcp default", 0, {2e11, 3e13}, {300.0, 4000.0}, {-1.0, 0.4},
     {{3e12, 2000.0, -1.0}}, {{3e12, 2000.0, -1.0}}},
    {"eos_density 1 Fe liquid guess", 1, {5e11, 3e13}, {2000.0, 8000.0}, {7.0, 25.0},
     {{2e12, 4000.0, 12.0}}, {{2e12, 4000.0, 0.5}}},
    {"eos_density 1 Fe liquid default", 1, {5e11, 3e13}, {2000.0, 8000.0}, {-1.0, 0.4},
     {{2e12, 4000.0, -1.0}}, {{2e12, 4000.0, -1.0}}},
    {"eos_density 1 Fe liquid below P0", 1, {1e2, 9e5}, {1811.0, 4000.0}, {0.6, 12.0},
     {{5e5, 3000.0, -1.0}, {9.99e5, 2500.0, 7.0}, {9.99e5, 2500.0, -1.0}}, {{9e5, 2500.0, 0.5}}},
    {"eos_density 1 Fe liquid above P0", 1, {1.01e6, 2e6}, {1811.0, 3000.0}, {-1.0, 0.4},
     {{1.001e6, 2000.0, -1.0}}, {{1e6, 2000.0, -1.0}, {1e6, 2000.0, 0.5}}},
    {"eos_density 2 Fo guess", 2, {5e9, 2e11}, {300.0, 2500.0}, {3.0, 4.5},
     {{5e10, 1000.0, 0.49}, {5e10, 1000.0, 0.51}}, {{0.0, 300.0, 3.2}, {5e10, 1000.0, 0.5}}},
    {"eos_density 2 Fo default", 2, {5e9, 2e11}, {300.0, 2500.0}, {-1.0, 0.4},
     {{1e11, 1500.0, -1.0}}, {{0.0, 300.0, -1.0}}},
    {"eos_density 3 Wds guess", 3, {5e10, 3e11}, {300.0, 2500.0}, {3.3, 5.0}, {}, {}},
    {"eos_density 3 Wds default", 3, {5e10, 3e11}, {300.0, 2500.0}, {-1.0, 0.4}, {}, {}},
    {"eos_density 4 Rwd guess", 4, {1e11, 4e11}, {300.0, 2500.0}, {3.4, 5.2}, {}, {}},
    {"eos_density 4 Rwd default", 4, {1e11, 4e11}, {300.0, 2500.0}, {-1.0, 0.4}, {}, {}},
    {"eos_density 5 Brg guess", 5, {2e11, 1.5e12}, {300.0, 4000.0}, {3.9, 6.5}, {}, {}},
    {"eos_density 5 Brg default", 5, {2e11, 1.5e12}, {300.0, 4000.0}, {-1.0, 0.4}, {}, {}},
    {"eos_density 6 PPv guess", 6, {8e11, 3e13}, {300.0, 6000.0}, {4.0, 15.0}, {}, {}},
    {"eos_density 6 PPv default", 6, {8e11, 3e13}, {300.0, 6000.0}, {-1.0, 0.4}, {}, {}},
};

auto forward_at(const density_case& c) {
    return [ph = c.phase](auto P, auto T, auto rho_guess) { return eos_density(P, T, rho_guess, ph); };
}
auto adjoint_at(const density_case& c) {
    return [ph = c.phase](aad::ad<double>& P, aad::ad<double>& T, aad::ad<double>& rho_guess, aad::ad<double>& y) {
        eos_density_adj(P, T, rho_guess, ph, y);
    };
}
aad::verify::spec<3> make_spec(const density_case& c) {
    return aad::verify::spec<3>{c.name, {c.P, c.T, c.g}, c.v1, c.v23};
}

}  // namespace

TEST_CASE("V1 finite difference: eos_density") {
    for (const auto& c : cases) ::aad::verify::v1(make_spec(c), forward_at(c), adjoint_at(c));
}
TEST_CASE("V2 dot-product: eos_density") {
    for (const auto& c : cases) ::aad::verify::v2(make_spec(c), forward_at(c), adjoint_at(c));
}
TEST_CASE("V3 contract: eos_density") {
    for (const auto& c : cases) ::aad::verify::v3(make_spec(c), forward_at(c), adjoint_at(c));
}
