// tests/adjoint/test_eos_density.cpp — V1/V2/V3 for eos_density (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierC/eos_density.hpp"
#include "src/adjoint/eos_density_adj.hpp"

// eos_density(P, T, rho_guess, phase): P (microbar), T (K) and rho_guess (g/cm^3) differentiated; phase is an R7
// control integer, so it is not a driver argument: each case fixes it in the wrapper lambdas below (ids 0-6).
// The NaN returns (P or T not finite, P outside [0, 1e16], no convergence) are not tested: V3 cannot compare NaN.
// Cases per phase select the start-point arm through the rho_guess domain:
//   reset  rho_guess in [-1, 0.4] (< 0.5: default start mmol/V0 + Pg/1e3; the result does not depend on rho_guess);
//   guess  rho_guess over the phase's density range (eos_dP > 0 there: Newton starts at rho_guess; guesses above the
//          root take steps limited to 0.95 rho, the default start below the root steps limited to 1.05 rho);
//   slope  rho_guess >= 0.5 where eos_dP(rho_guess, T) < 0 (phases 0 and 2): the slope reset to the default start.
// Phase 1 (Fe liquid, P0 = 1e-4 GPa) also has below-P0 cases, P < 1e6 microbar: residual constant, slope 0, the
// Newton step is skipped (df == 0), one iteration; the result is the default start or rho_guess.
// P and T domains are MAGRATHEA's range for each phase where the root exists and eos_dP > 0 at it (Fe liquid from
// 1000 K and Fo to 3000 K: at 1-10 GPa and higher T the EOS has no root and the result is NaN).
// Kinks: below_P0 flips at P = 1e6 microbar (phase 1 only); the below-P0 domain [1e4, 9e5] keeps it >> 10h away
// (h = eps^(1/3) * 9e5 = 5.4 microbar) and the other phase 1 cases start at 1e11. The start-point switch
// (rho_guess = 0.5, the sign of eos_dP at the guess), the step-limit branches and the recorded count n change the
// iterates but not the converged root beyond the stopping tolerance (|drho| < 1e-16 + 1e-11 rho, and the returned
// iterate's error is quadratic in that step), far below V1's resolution (DESIGN §9), so they are not kinks.
// V1 hand points: domain corners (lowest P / T, highest P / T). V2/V3 hand points add P = 0 (the domain end: at
// T = T0 = 300 K phases 0 and 2-6 have the reference-state root rho0 = mmol/V0), rho_guess = 0.5 exactly, a guess
// equal to the root at the reference state (f = 0: converged after one zero step, rho == rho0), and for phase 1
// P = 1e6 exactly (Pg == P0, the first point above the below-P0 arm).
namespace {

struct phase_case {
    const char* name;
    int phase;
    double P_lo, P_hi, T_lo, T_hi, g_lo, g_hi;
    std::vector<std::array<double, 3>> v1;
    std::vector<std::array<double, 3>> v23;
};

const phase_case cases[] = {
    {"eos_density 0 Fe hcp reset", 0, 1e11, 5e12, 300.0, 4000.0, -1.0, 0.4,
     {{1e11, 300.0, -1.0}, {5e12, 4000.0, 0.4}},
     {{0.0, 300.0, -1.0}, {5e12, 4000.0, 0.4}}},
    {"eos_density 0 Fe hcp guess", 0, 1e11, 5e12, 300.0, 4000.0, 8.0, 23.0,
     {{1e11, 300.0, 23.0}, {5e12, 4000.0, 8.0}, {3.3e12, 3000.0, 13.0}},
     {{0.0, 300.0, 8.43}, {0.0, 300.0, 23.0}, {5e12, 4000.0, 8.0}}},
    {"eos_density 0 Fe hcp slope", 0, 1e11, 5e12, 300.0, 4000.0, 1.0, 5.0,
     {{1e11, 300.0, 1.0}, {5e12, 4000.0, 5.0}},
     {{0.0, 300.0, 0.5}, {5e12, 4000.0, 5.0}}},
    {"eos_density 1 Fe liquid reset", 1, 1e11, 5e12, 1000.0, 4000.0, -1.0, 0.4,
     {{1e11, 1000.0, -1.0}, {5e12, 4000.0, 0.4}},
     {{1e6, 1811.0, -1.0}, {5e12, 4000.0, 0.4}}},
    {"eos_density 1 Fe liquid guess", 1, 1e11, 5e12, 1000.0, 4000.0, 7.0, 22.0,
     {{1e11, 1000.0, 22.0}, {5e12, 4000.0, 7.0}},
     {{1e6, 1811.0, 7.0183486238532113}, {1e6, 1811.0, 22.0}, {5e12, 4000.0, 7.0}}},
    {"eos_density 1 Fe liquid below P0 reset", 1, 1e4, 9e5, 300.0, 5000.0, -1.0, 0.4,
     {{1e4, 300.0, -1.0}, {9e5, 5000.0, 0.4}},
     {{0.0, 300.0, -1.0}, {9e5, 5000.0, 0.4}}},
    {"eos_density 1 Fe liquid below P0 guess", 1, 1e4, 9e5, 300.0, 5000.0, 7.0, 22.0,
     {{1e4, 300.0, 22.0}, {9e5, 5000.0, 7.0}},
     {{0.0, 300.0, 0.5}, {9e5, 5000.0, 7.0}}},
    {"eos_density 2 Fo reset", 2, 1e9, 2e11, 300.0, 3000.0, -1.0, 0.4,
     {{1e9, 300.0, -1.0}, {2e11, 3000.0, 0.4}},
     {{0.0, 300.0, -1.0}, {2e11, 3000.0, 0.4}}},
    {"eos_density 2 Fo guess", 2, 1e9, 2e11, 300.0, 3000.0, 3.2, 6.8,
     {{1e9, 300.0, 6.8}, {2e11, 3000.0, 3.2}},
     {{0.0, 300.0, 3.2216968170368672}, {0.0, 300.0, 6.8}, {2e11, 3000.0, 3.2}}},
    {"eos_density 2 Fo slope", 2, 1e9, 2e11, 300.0, 3000.0, 1.0, 1.7,
     {{1e9, 300.0, 1.0}, {2e11, 3000.0, 1.7}},
     {{0.0, 300.0, 0.5}, {2e11, 3000.0, 1.7}}},
    {"eos_density 3 Wds reset", 3, 1e9, 3e11, 300.0, 4000.0, -1.0, 0.4,
     {{1e9, 300.0, -1.0}, {3e11, 4000.0, 0.4}},
     {{0.0, 300.0, -1.0}, {3e11, 4000.0, 0.4}}},
    {"eos_density 3 Wds guess", 3, 1e9, 3e11, 300.0, 4000.0, 3.4, 7.3,
     {{1e9, 300.0, 7.3}, {3e11, 4000.0, 3.4}},
     {{0.0, 300.0, 3.4704366058214107}, {0.0, 300.0, 7.3}, {3e11, 4000.0, 3.4}}},
    {"eos_density 4 Rwd reset", 4, 1e9, 3e11, 300.0, 4000.0, -1.0, 0.4,
     {{1e9, 300.0, -1.0}, {3e11, 4000.0, 0.4}},
     {{0.0, 300.0, -1.0}, {3e11, 4000.0, 0.4}}},
    {"eos_density 4 Rwd guess", 4, 1e9, 3e11, 300.0, 4000.0, 3.5, 7.5,
     {{1e9, 300.0, 7.5}, {3e11, 4000.0, 3.5}},
     {{0.0, 300.0, 3.5618101265822784}, {0.0, 300.0, 7.5}, {3e11, 4000.0, 3.5}}},
    {"eos_density 5 Brg reset", 5, 1e9, 1.5e12, 300.0, 4000.0, -1.0, 0.4,
     {{1e9, 300.0, -1.0}, {1.5e12, 4000.0, 0.4}},
     {{0.0, 300.0, -1.0}, {1.5e12, 4000.0, 0.4}}},
    {"eos_density 5 Brg guess", 5, 1e9, 1.5e12, 300.0, 4000.0, 3.9, 8.4,
     {{1e9, 300.0, 8.4}, {1.5e12, 4000.0, 3.9}},
     {{0.0, 300.0, 8.4}, {1.5e12, 4000.0, 3.9}}},
    {"eos_density 6 PPv reset", 6, 5e11, 5e12, 300.0, 4000.0, -1.0, 0.4,
     {{5e11, 300.0, -1.0}, {5e12, 4000.0, 0.4}},
     {{0.0, 300.0, -1.0}, {5e12, 4000.0, 0.4}}},
    {"eos_density 6 PPv guess", 6, 5e11, 5e12, 300.0, 4000.0, 4.0, 35.0,
     {{5e11, 300.0, 35.0}, {5e12, 4000.0, 4.0}},
     {{0.0, 300.0, 4.0593408815204208}, {0.0, 300.0, 35.0}, {5e12, 4000.0, 4.0}}},
};

auto forward_at(const phase_case& c) {
    return [ph = c.phase](auto P, auto T, auto rho_guess) { return eos_density(P, T, rho_guess, ph); };
}
auto adjoint_at(const phase_case& c) {
    return [ph = c.phase](aad::ad<double>& P, aad::ad<double>& T, aad::ad<double>& rho_guess, aad::ad<double>& y) {
        eos_density_adj(P, T, rho_guess, ph, y);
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
