// tests/adjoint/test_eos_density.cpp — V1/V2/V3 for eos_density (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierC/eos_density.hpp"
#include "src/adjoint/eos_density_adj.hpp"

// eos_density(P, T, rho_guess, phase): P (microbar), T (K) and rho_guess (g/cm^3) differentiated; phase is an R7
// control integer, so it is not a driver argument: each case fixes it in the wrapper lambdas below (ids 0-6). NaN
// outputs (non-finite inputs, P outside [0, 1e16], no convergence in 100 iterations) cannot be compared by V1-V3,
// so the domains keep every point on the converging path; the NaN arms are exercised by the primal test.
// Domains: P and T span the golden rows of tests/primal/test_eos_density.cpp for each phase, with P >= 1e9 so that
// P - h stays >= 0 (h = eps^(1/3) * max(|P|, D) <= 6e7 microbar); rho_guess from -1 (MAGRATHEA's "no guess", the
// default start) up to above the densest root, so the random points take both arms of the rho_guess < 0.5 test;
// Brg's guesses start at 3.5 (a guess just above 0.5 at P ~ 5e12 needs more than 100 limited 5 % steps and the forward
// returns NaN), its default start is covered by a hand point at rho_guess = -1. A guess of exactly 0.5 sits in V2/V3
// only where the forward converges from it (Fe hcp, PPv).
// Value-dependent switches inside the domain: the start (rho_guess < 0.5, or eos_dP(rho_guess) < 0), the zero-slope
// test, the step limiter (0.95 / 1.05 of the previous iterate) and the recorded iteration count n. None of them moves
// the converged density by more than the stopping tolerance (Newton converges quadratically: the last accepted step is
// < 1e-11 rho and the returned iterate is at rounding distance from the root), far below V1's resolution at h, so
// they are treated as the count flips of DESIGN §9 and not as kinks. The one kink with a jump is below_P0
// (P < P0 = 1e-4 GPa, phase 1 only), where the residual is the constant P0 - P, the slope zero and the start is
// returned: it gets its own case with a P domain below 1e6 microbar (V1 at P <= 9e5, 10h <= 54 microbar from P = 1e6
// and from P = 0), with rho_guess on both sides of 0.5 (10h <= 7.2e-4 g/cm^3 from it). V2/V3 add points exactly on
// thresholds: P = 0, P = 1e6 in phase 1 (below_P0 false by equality), rho_guess = 0.5, and golden rows whose guess is
// the root (one iteration, exit on rho == rho0 or on the first step).
namespace {

struct phase_case {
    const char* name;
    int phase;
    double P_lo, P_hi, T_lo, T_hi, g_lo, g_hi;
    std::vector<std::array<double, 3>> v1;
    std::vector<std::array<double, 3>> v23;
};

const phase_case cases[] = {
    {"eos_density 0 Fe hcp", 0, 1e11, 9e12, 300.0, 4000.0, -1.0, 20.0,
     {{7432689596213.7568, 707.08043067030599, 16.882851357230034}, {1202403744690.0334, 300.0, -1.0},
      {8888890225481.623, 1500.0, -1.0}, {4376356676588.9673, 608.93177680783731, 14.792279053146308}},
     {{0.0, 300.0, -1.0}, {227000148305.46033, 3200.0, -1.0}, {4376356676588.9673, 608.93177680783731, 0.5}}},
    {"eos_density 1 Fe liquid", 1, 1e10, 4.5e12, 300.0, 5000.0, -1.0, 20.0,
     {{107564063589.86874, 3200.0, 6.8077981651376147}, {494643004531.47052, 300.0, 9.1905275229357812},
      {4600121714044.5332, 1500.0, 14.296376146788992}, {1866675887671.7527, 650.0, -1.0}},
     {{1e6, 1811.0, 7.0}, {2882520324.8545427, 300.0, 7.4885779816513773}}},
    {"eos_density 1 Fe liquid below P0", 1, 1e3, 9e5, 300.0, 5000.0, -1.0, 12.0,
     {{5e5, 1000.0, 7.0}, {5e5, 1000.0, -1.0}, {1e4, 3000.0, 0.6}},
     {{0.0, 300.0, 7.0}, {0.0, 300.0, -1.0}, {5e5, 1000.0, 0.5}, {999999.0, 2000.0, 9.0}}},
    {"eos_density 2 Fo", 2, 1e9, 4.8e12, 300.0, 4000.0, -1.0, 7.0,
     {{75296439497.357101, 316.27243989751901, 3.3872655294623448}, {732748017033.57544, 300.0, -1.0},
      {2174046930197.0796, 1500.0, 5.0}, {4834530176803.9727, 1500.0, -1.0}},
     {{100000.0, 300.0, 3.2216970699172753}, {0.0, 300.0, 3.2216968170368672},
      {812966017463.974, 3200.0, 4.3492907029997712}}},
    {"eos_density 3 Wds", 3, 1e9, 6e12, 300.0, 4000.0, -1.0, 7.5,
     {{106368811961.00735, 321.79854924588625, 3.6693152826497997}, {947404338076.4043, 300.0, -1.0},
      {2750055766019.686, 1500.0, -1.0}, {6021344033864.9492, 3200.0, 7.0}},
     {{0.0, 300.0, -1.0}, {106368811961.00735, 321.79854924588625, 3.6693152826497997}}},
    {"eos_density 4 Rwd", 4, 1e9, 6.1e12, 300.0, 4000.0, -1.0, 7.5,
     {{241870691848.06982, 341.06582832660587, 4.4899401167002768}, {1023266097591.4507, 300.0, 4.6641903607594939},
      {6173845252588.4648, 1500.0, -1.0}},
     {{0.0, 300.0, 3.4549558227848101}, {358667314408.66736, 3200.0, 3.8004514050632912}}},
    {"eos_density 5 Brg", 5, 1e10, 6.8e12, 300.0, 4000.0, 3.5, 8.5,
     {{1154753559009.6982, 426.51807825993586, 5.3806449113188624}, {878554263146.92529, 404.35721938675277, -1.0},
      {6943239108896.835, 1500.0, 8.0}},
     {{94205412375.224503, 3200.0, 3.9826826945965248}, {3309588087488.4385, 300.0, 6.7705605808140916}}},
    {"eos_density 6 PPv", 6, 1e9, 7e12, 300.0, 4000.0, -1.0, 9.0,
     {{1291253582136.9932, 436.92105277494039, 5.516559584626723}, {7772054185876.1172, 714.82090872150081, -1.0},
      {3507582529161.1299, 1500.0, -1.0}},
     {{0.0, 300.0, -1.0}, {7066243360208.3936, 300.0, 0.5}}},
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
