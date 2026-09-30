// tests/adjoint/test_eos_density.cpp — V1/V2/V3 for eos_density (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierC/eos_density.hpp"
#include "src/adjoint/eos_density_adj.hpp"

// eos_density(P, T, rho_guess, phase): P (microbar), T (K) and rho_guess (g/cm^3) differentiated; phase is an R7
// control integer, so it is not a driver argument: each case fixes it in the wrapper lambdas below (ids 0-6; an
// unknown id or P outside [0, 1e16] gives NaN, which V3 cannot compare, so those arms are exercised only as far as
// V2/V3 allow: not at all). Two start modes per phase: "default" (rho_guess in [-1, 0.4], below 0.5, so the start is
// mmol/V0 + P/1e3 and the rho_guess adjoint is 0) and "guess" (rho_guess near the root, so the start is rho_guess).
// Pressure ranges follow the golden MAGRATHEA points of tests/primal/test_eos_density.cpp for each phase.
// Kinks: (a) P = 0 / 1e16 (NaN arms): domains stay inside, P = 0 appears in V2/V3 only; (b) rho_guess = 0.5 (reset):
// the default domain ends at 0.4 and guess domains start above 3, >> 10h away; (c) below_P0, Pg < P0: only Fe liquid
// (P0 = 1e-4 GPa, P < 1e6 microbar); its below-P0 cases use P in [0, 5e5] (10h <= 30 microbar) and the flip point
// P = 1e6 is a V2/V3 point; below P0 the slope is 0, so no Newton step is taken and rho is the start value (guess:
// d rho / d rho_guess = 1); (d) the Newton path (step limits, iteration count, R5): the converged density moves by
// far less than V1 resolves when the path changes (DESIGN §9), as the stopping test is 1e-11 relative on a
// quadratically converging iteration; (e) debye3's region switches inside eos_press / eos_dP: continuous to rounding.
namespace {

struct phase_case {
    const char* name;
    int phase;
    double P_lo, P_hi, T_lo, T_hi, g_lo, g_hi;
    std::vector<std::array<double, 3>> v1;
    std::vector<std::array<double, 3>> v23;
};

const phase_case cases[] = {
    {"eos_density 0 Fe hcp default", 0, 2e11, 9e12, 300.0, 4000.0, -1.0, 0.4,
     {{1202403744690.0334, 300.0, -1.0}, {8801402886124.5508, 3200.0, -1.0}},
     {{0.0, 300.0, -1.0}, {1202403744690.0334, 300.0, -1.0}}},
    {"eos_density 0 Fe hcp guess", 0, 1e12, 5e12, 300.0, 4000.0, 11.0, 16.0,
     {{4376356676588.9673, 608.93177680783731, 14.792279053146308}, {1603572484919.2114, 458.93589672229547, 11.957654774957351}},
     {{4376356676588.9673, 608.93177680783731, 14.792279053146308}, {3674195093966.0728, 578.36429024947427, 14.222123689493703}}},
    {"eos_density 1 Fe liquid default", 1, 1e11, 4.5e12, 1500.0, 5000.0, -1.0, 0.4,
     {{494643004531.47052, 3200.0, -1.0}},
     {{1e6, 3000.0, -1.0}, {494643004531.47052, 3200.0, -1.0}}},
    {"eos_density 1 Fe liquid guess", 1, 5e11, 2e12, 2000.0, 5000.0, 9.0, 12.0,
     {{1920694180142.6604, 3200.0, 11.573256880733943}},
     {{1e6, 3000.0, 7.5}, {1920694180142.6604, 3200.0, 11.573256880733943}}},
    {"eos_density 1 Fe liquid below P0 default", 1, 0.0, 5e5, 2000.0, 5000.0, -1.0, 0.4,
     {{2e5, 3000.0, -1.0}},
     {{0.0, 2000.0, -1.0}, {1e6, 3000.0, -1.0}}},
    {"eos_density 1 Fe liquid below P0 guess", 1, 0.0, 5e5, 2000.0, 5000.0, 6.0, 9.0,
     {{2e5, 3000.0, 7.5}},
     {{0.0, 2000.0, 7.5}, {1e6, 3000.0, 7.5}}},
    {"eos_density 2 Fo default", 2, 1e9, 1.5e11, 300.0, 2000.0, -1.0, 0.4,
     {{75296439497.357101, 316.27243989751901, -1.0}},
     {{100000.0, 300.0, -1.0}, {0.0, 300.0, -1.0}}},
    {"eos_density 2 Fo guess", 2, 1e10, 1.5e11, 300.0, 2000.0, 3.2, 3.7,
     {{75296439497.357101, 316.27243989751901, 3.3872655294623448}, {103370826391.83026, 321.31843463801039, 3.4535878448327408}},
     {{100000.0, 300.0, 3.2216970699172753}, {103370826391.83026, 321.31843463801039, 3.4535878448327408}}},
    {"eos_density 3 Wds default", 3, 1e11, 2e12, 300.0, 3000.0, -1.0, 0.4,
     {{947404338076.4043, 300.0, -1.0}},
     {{0.0, 300.0, -1.0}, {947404338076.4043, 300.0, -1.0}}},
    {"eos_density 3 Wds guess", 3, 2e11, 1e12, 300.0, 3000.0, 3.8, 5.5,
     {{947404338076.4043, 1500.0, 4.2}},
     {{947404338076.4043, 1500.0, 4.2}}},
    {"eos_density 4 Rwd default", 4, 1e11, 2e12, 300.0, 3000.0, -1.0, 0.4,
     {{1023266097591.4507, 300.0, -1.0}},
     {{0.0, 300.0, -1.0}, {1023266097591.4507, 300.0, -1.0}}},
    {"eos_density 4 Rwd guess", 4, 2e11, 1e12, 300.0, 3000.0, 3.9, 5.0,
     {{241870578842.16061, 341.06581355568454, 3.9533375346277118}},
     {{241870691848.06982, 341.06582832660587, 4.4899401167002768}}},
    {"eos_density 5 Brg default", 5, 2e11, 7e12, 300.0, 4000.0, -1.0, 0.4,
     {{1144866112069.7659, 300.0, -1.0}},
     {{0.0, 300.0, -1.0}, {1144866112069.7659, 300.0, -1.0}}},
    {"eos_density 5 Brg guess", 5, 1e12, 3e12, 300.0, 4000.0, 5.2, 6.8,
     {{1154753559009.6982, 426.51807825993586, 5.3806449113188624}},
     {{1154753559009.6982, 426.51807825993586, 5.3806449113188624}}},
    {"eos_density 6 PPv default", 6, 1e12, 7e12, 300.0, 4000.0, -1.0, 0.4,
     {{3421378995992.9297, 300.0, -1.0}},
     {{0.0, 300.0, -1.0}, {3421378995992.9297, 300.0, -1.0}}},
    {"eos_density 6 PPv guess", 6, 1e12, 3e12, 300.0, 4000.0, 5.4, 7.0,
     {{1291253582136.9932, 436.92105277494039, 5.516559584626723}},
     {{1154856820593.6008, 426.52596614197523, 5.3807352241494311}}},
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
