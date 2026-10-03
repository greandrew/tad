// tests/adjoint/test_eos_density.cpp — V1/V2/V3 for eos_density (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierC/eos_density.hpp"
#include "src/adjoint/eos_density_adj.hpp"

// eos_density(P, T, rho_guess, phase): P (microbar), T (K) and rho_guess (g/cm^3) differentiated; phase is an R7
// control integer, so it is not a driver argument: each case fixes it in the wrapper lambdas below (ids 0-6; an unknown
// id, a non-finite or out-of-range P, and a non-converged iteration give NaN, which V3 cannot compare, so they are not
// tested). Domains: P over each phase's MAGRATHEA pressure range (well inside [0, 1e16], >= 10h from 0), T from 300 K
// (Fe liquid from 2000 K), rho_guess from -1 (MAGRATHEA's "no guess", reset) to above the phase's densest root, so the
// random points mix the reset start (rho_guess < 0.5, or eos_dP(rho_guess) < 0 on the low-density spinodal branch) with
// user guesses on either side of the root (limited steps 0.95 / 1.05 and plain Newton steps); the seeded points include
// spinodal resets (e.g. Fo rho_guess ~ 1.1, 2.6, where the rho_guess adjoint is exactly 0).
// Value-dependent switches: the reset decision, the step limits, the Newton count n (R5) and debye3's regions inside
// eos_press / eos_dP. Every one of them changes only the path to the same root, i.e. the result by at most the stopping
// tolerance's residual (|drho| < 1e-11 rho with quadratic convergence: ~1e-22 rho after the last step), far below V1's
// resolution at h = eps^(1/3) * max(|x|, D) (DESIGN §9), so they are not V1 kinks. The one real kink is the
// below-P0 branch of Fe liquid (P0 = 1e-4 GPa = 1e6 microbar; the other phases have P0 <= 0 <= P): there the residual is
// the constant P0 - P, the slope 0, no Newton step is taken and the result is the start point, so it jumps at
// rho_guess = 0.5 (reset) and at P = 1e6. That regime is its own case with P in [100, 9e5] and rho_guess in [0.6, 12],
// V1 points >= 10h from both thresholds, and P = 0, rho_guess = 0.5, P = 1e6 exactly in V2/V3 only.
// Hand points per phase: rho_guess = -1 (reset) at low and high P and T; a guess below the root (upward limited steps),
// a guess above it (downward limited steps); V2/V3 add P = 0 at T = 300 K (for the P0 = 0 phases the reset start
// mmol / V0 is the root: f = 0, one zero Newton step, n = 1; Fe liquid's P = 0 is below P0; Brg's root lies above it).
namespace {

struct phase_case {
    const char* name;
    int phase;
    double P_lo, P_hi, T_lo, T_hi, g_lo, g_hi;
    std::vector<std::array<double, 3>> v1;
    std::vector<std::array<double, 3>> v23;
};

const phase_case cases[] = {
    {"eos_density 0 Fe hcp", 0, 1e11, 3.6e12, 300.0, 4000.0, -1.0, 16.0,
     {{1e11, 300.0, -1.0}, {3.6e12, 4000.0, -1.0}, {2e12, 2000.0, 9.0}, {2e12, 2000.0, 16.0}, {5e11, 300.0, 1.0}},
     {{0.0, 300.0, -1.0}, {1e11, 300.0, -1.0}, {3.6e12, 4000.0, -1.0}, {2e12, 2000.0, 9.0}, {2e12, 2000.0, 16.0}}},
    {"eos_density 1 Fe liquid", 1, 1e11, 3.6e12, 2000.0, 5000.0, -1.0, 16.0,
     {{1e11, 2000.0, -1.0}, {3.6e12, 5000.0, -1.0}, {2e12, 3000.0, 9.0}, {2e12, 3000.0, 16.0}},
     {{1e11, 2000.0, -1.0}, {3.6e12, 5000.0, -1.0}, {2e12, 3000.0, 9.0}, {2e12, 3000.0, 16.0}}},
    {"eos_density 1 Fe liquid below P0", 1, 100.0, 9e5, 2000.0, 5000.0, 0.6, 12.0,
     {{100.0, 2000.0, -1.0}, {9e5, 5000.0, -1.0}, {5e5, 3000.0, 7.0}, {5e5, 3000.0, 0.6}},
     {{0.0, 2000.0, -1.0}, {0.0, 3000.0, 0.5}, {5e5, 3000.0, 0.5}, {9e5, 5000.0, -1.0}, {5e5, 3000.0, 7.0}}},
    {"eos_density 2 Fo", 2, 1e9, 1.4e11, 300.0, 2000.0, -1.0, 4.5,
     {{1e9, 300.0, -1.0}, {1.4e11, 2000.0, -1.0}, {5e10, 1000.0, 1.0}, {5e10, 1000.0, 3.0}, {5e10, 1000.0, 4.5}},
     {{0.0, 300.0, -1.0}, {1e9, 300.0, -1.0}, {5e10, 1000.0, 1.0}, {5e10, 1000.0, 3.0}, {5e10, 1000.0, 4.5}}},
    {"eos_density 3 Wds", 3, 1e10, 2.5e11, 300.0, 2500.0, -1.0, 5.0,
     {{1e10, 300.0, -1.0}, {2.5e11, 2500.0, -1.0}, {1.5e11, 1500.0, 3.4}, {1.5e11, 1500.0, 5.0}},
     {{0.0, 300.0, -1.0}, {1e10, 300.0, -1.0}, {1.5e11, 1500.0, 3.4}, {1.5e11, 1500.0, 5.0}}},
    {"eos_density 4 Rwd", 4, 1e10, 2.5e11, 300.0, 2500.0, -1.0, 5.2,
     {{1e10, 300.0, -1.0}, {2.5e11, 2500.0, -1.0}, {1.5e11, 1500.0, 3.5}, {1.5e11, 1500.0, 5.2}},
     {{0.0, 300.0, -1.0}, {1e10, 300.0, -1.0}, {1.5e11, 1500.0, 3.5}, {1.5e11, 1500.0, 5.2}}},
    {"eos_density 5 Brg", 5, 2e11, 1.3e12, 300.0, 4000.0, -1.0, 7.0,
     {{2e11, 300.0, -1.0}, {1.3e12, 4000.0, -1.0}, {8e11, 2500.0, 4.0}, {8e11, 2500.0, 7.0}},
     {{0.0, 300.0, -1.0}, {2e11, 300.0, -1.0}, {8e11, 2500.0, 4.0}, {8e11, 2500.0, 7.0}}},
    {"eos_density 6 PPv", 6, 1e12, 1e13, 300.0, 4000.0, -1.0, 12.0,
     {{1e12, 300.0, -1.0}, {1e13, 4000.0, -1.0}, {4e12, 2500.0, 4.5}, {4e12, 2500.0, 12.0}},
     {{0.0, 300.0, -1.0}, {1e12, 300.0, -1.0}, {4e12, 2500.0, 4.5}, {4e12, 2500.0, 12.0}}},
};

auto forward_at(const phase_case& c) {
    return [ph = c.phase](auto P, auto T, auto g) { return eos_density(P, T, g, ph); };
}
auto adjoint_at(const phase_case& c) {
    return [ph = c.phase](aad::ad<double>& P, aad::ad<double>& T, aad::ad<double>& g, aad::ad<double>& y) {
        eos_density_adj(P, T, g, ph, y);
    };
}
aad::verify::spec<3> make_spec(const phase_case& c) {
    return aad::verify::spec<3>{c.name, {{c.P_lo, c.P_hi}, {c.T_lo, c.T_hi}, {c.g_lo, c.g_hi}}, c.v1, c.v23};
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
