// tests/adjoint/test_eos_press.cpp — V1/V2/V3 for eos_press (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierC/eos_press.hpp"
#include "src/adjoint/eos_press_adj.hpp"

// eos_press(rho, T, phase): rho (g/cm^3) and T (K) differentiated; phase is an R7 control integer, so it is not a
// driver argument: each case fixes it in the wrapper lambdas below (ids 0-11; an unknown id gives NaN, which V3
// cannot compare, so it is not tested). The eqn / debye / electronic branches are decided by the phase alone, so
// within one case they are not kinks; every arm is covered: BM3 (2, 3, 4, 7-10), Vinet (0, 1, 5, 11), Keane (6),
// Debye thermal pressure (0-6), electronic term (1), no thermal pressure (7-11, where dP/dT = 0 exactly).
// Domains for phases 0-6 are those of test_eos_dP.cpp: rho from the zero-pressure density rho0 = mmol / V0 up to
// deep-interior compression, T from 300 K. Ice domains start just below rho0 (0.921, 1.271, 1.271, 1.442, 1.770
// g/cm^3 for ids 7-11) and reach a few times the compression; T is arbitrary for them (no dependence).
// The only value-dependent switches are debye3's regions, at y = Theta/T and y0 = Theta/T0 equal to 4 (Chebyshev |
// exp-sum; x_series and 35.35 are not reached: Theta < 10^4 K, T >= 300 K) and its exp-sum count flips. D3 is
// continuous across them to double rounding, a jump far below V1's resolution at h = eps^(1/3) * max(|x|, D)
// (DESIGN §9). V1 hand points still keep y0 on each side of 4 with a margin >> 10h in rho (10h <= 2.1e-3 g/cm^3);
// V2/V3 add a point with rho near the y0 = 4 crossing at T = T0 = 300 K (there y = y0) and, for PPv, one near y = 4
// at high rho. Also in both lists: the reference state (rho0, T0), where Eth = Eth0 exactly.
namespace {

struct phase_case {
    const char* name;
    int phase;
    double rho_lo, rho_hi, T_lo, T_hi;
    std::vector<std::array<double, 2>> v1;
    std::vector<std::array<double, 2>> v23;
};

const phase_case cases[] = {
    {"eos_press 0 Fe hcp", 0, 8.0, 23.0, 300.0, 4000.0,
     {{8.43, 300.0}, {12.0, 1500.0}, {21.0, 300.0}, {23.0, 300.0}},
     {{8.43, 300.0}, {12.0, 1500.0}, {22.39, 300.0}, {23.0, 306.25}}},
    {"eos_press 1 Fe liquid", 1, 7.0, 22.0, 300.0, 5000.0,
     {{7.0183486238532113, 1811.0}, {12.0, 300.0}, {21.349932416960669, 3200.0}},
     {{7.0183486238532113, 1811.0}, {12.0, 300.0}, {21.349932416960669, 3200.0}}},
    {"eos_press 2 Fo", 2, 3.2, 6.8, 300.0, 4000.0,
     {{3.2216968170368672, 300.0}, {4.2, 300.0}, {4.5, 300.0}, {6.0, 2000.0}},
     {{3.2216968170368672, 300.0}, {4.360, 300.0}, {6.0, 2000.0}}},
    {"eos_press 3 Wds", 3, 3.4, 7.3, 300.0, 4000.0,
     {{3.4704366058214107, 300.0}, {4.5, 300.0}, {4.9, 300.0}, {6.5, 2500.0}},
     {{3.4704366058214107, 300.0}, {4.6908, 300.0}, {6.5, 2500.0}}},
    {"eos_press 4 Rwd", 4, 3.5, 7.5, 300.0, 4000.0,
     {{3.5618101265822784, 300.0}, {4.3, 300.0}, {4.9, 300.0}, {6.5, 2500.0}},
     {{3.5618101265822784, 300.0}, {4.5697, 300.0}, {6.5, 2500.0}}},
    {"eos_press 5 Brg", 5, 3.9, 8.4, 300.0, 4000.0,
     {{3.9826826945965248, 300.0}, {4.3, 300.0}, {4.8, 300.0}, {7.0, 3000.0}},
     {{3.9826826945965248, 300.0}, {4.5446, 300.0}, {7.0, 3000.0}}},
    {"eos_press 6 PPv", 6, 4.0, 35.0, 300.0, 4000.0,
     {{4.0593408815204208, 300.0}, {5.0, 300.0}, {5.6, 300.0}, {34.72134444091779, 2629.8994293511628}},
     {{4.0593408815204208, 300.0}, {5.2845, 300.0}, {35.0, 1912.5}, {34.72134444091779, 2629.8994293511628}}},
    {"eos_press 7 Ice Ih", 7, 0.9, 1.3, 100.0, 1000.0,
     {{0.921026, 300.0}, {1.1, 200.0}, {1.3, 800.0}},
     {{0.921026, 300.0}, {0.9, 100.0}, {1.3, 1000.0}}},
    {"eos_press 8 Ice Dummy", 8, 1.2, 3.0, 100.0, 1000.0,
     {{1.271368, 300.0}, {2.0, 200.0}, {3.0, 800.0}},
     {{1.271368, 300.0}, {1.2, 100.0}, {3.0, 1000.0}}},
    {"eos_press 9 Ice VI", 9, 1.2, 3.0, 100.0, 1000.0,
     {{1.271368, 300.0}, {2.0, 200.0}, {3.0, 800.0}},
     {{1.271368, 300.0}, {1.2, 100.0}, {3.0, 1000.0}}},
    {"eos_press 10 Ice VII", 10, 1.4, 4.0, 100.0, 1000.0,
     {{1.442376, 300.0}, {2.5, 200.0}, {4.0, 800.0}},
     {{1.442376, 300.0}, {1.4, 100.0}, {4.0, 1000.0}}},
    {"eos_press 11 Ice X", 11, 1.7, 6.0, 100.0, 1000.0,
     {{1.769674, 300.0}, {3.5, 200.0}, {6.0, 800.0}},
     {{1.769674, 300.0}, {1.7, 100.0}, {6.0, 1000.0}}},
};

auto forward_at(const phase_case& c) {
    return [ph = c.phase](auto rho, auto T) { return eos_press(rho, T, ph); };
}
auto adjoint_at(const phase_case& c) {
    return [ph = c.phase](aad::ad<double>& rho, aad::ad<double>& T, aad::ad<double>& y) { eos_press_adj(rho, T, ph, y); };
}
aad::verify::spec<2> make_spec(const phase_case& c) {
    return aad::verify::spec<2>{c.name, {{c.rho_lo, c.rho_hi}, {c.T_lo, c.T_hi}}, c.v1, c.v23};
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
