// tests/adjoint/test_eos_dP.cpp — V1/V2/V3 for eos_dP (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierC/eos_dP.hpp"
#include "src/adjoint/eos_dP_adj.hpp"

// eos_dP(rho, T, phase, wrt): rho (g/cm^3) and T (K) differentiated; phase and wrt are R7 control integers, so they
// are not driver arguments: each case fixes them in the wrapper lambdas below (ids 0-6 x wrt 0/1; an unknown id gives
// NaN, which V3 cannot compare, so it is not tested). The wrt / eqn / electronic branches are decided by the case
// alone, so within one case they are not kinks. Domains are eos_press's (test_eos_press.cpp): rho from the
// zero-pressure density rho0 = mmol / V0 up to deep-interior compression, T from 300 K.
// The only value-dependent switches are debye3's regions, at y = Theta/T and (wrt = 0 only) y0 = Theta/T0 equal to 4
// (Chebyshev | exp-sum; x_series and 35.35 are not reached: Theta < 10^4 K, T >= 300 K) and its exp-sum count flips.
// D3 is continuous across them to double rounding, a jump far below V1's resolution at h = eps^(1/3) * max(|x|, D)
// (DESIGN §9). V1 hand points still keep y0 on each side of 4 with a margin >> 10h in rho (10h <= 2.1e-3 g/cm^3),
// the same points as eos_press (Theta(rho) is the same function); V2/V3 add a point with rho near the y0 = 4 crossing
// at T = T0 = 300 K (there y = y0) and, for PPv, one near y = 4 at high rho. Also in both lists: the reference state
// (rho0, T0), where Eth = Eth0 exactly.
namespace {

struct phase_case {
    const char* name;
    int phase;
    int wrt;
    double rho_lo, rho_hi, T_lo, T_hi;
    std::vector<std::array<double, 2>> v1;
    std::vector<std::array<double, 2>> v23;
};

#define EOS_DP_CASES(WRT, TAG)                                                                                      \
    {"eos_dP 0 Fe hcp " TAG, 0, WRT, 8.0, 23.0, 300.0, 4000.0,                                                     \
     {{8.43, 300.0}, {12.0, 1500.0}, {21.0, 300.0}, {23.0, 300.0}},                                                \
     {{8.43, 300.0}, {12.0, 1500.0}, {22.39, 300.0}, {23.0, 306.25}}},                                             \
    {"eos_dP 1 Fe liquid " TAG, 1, WRT, 7.0, 22.0, 300.0, 5000.0,                                                  \
     {{7.0183486238532113, 1811.0}, {12.0, 300.0}, {21.349932416960669, 3200.0}},                                  \
     {{7.0183486238532113, 1811.0}, {12.0, 300.0}, {21.349932416960669, 3200.0}}},                                 \
    {"eos_dP 2 Fo " TAG, 2, WRT, 3.2, 6.8, 300.0, 4000.0,                                                          \
     {{3.2216968170368672, 300.0}, {4.2, 300.0}, {4.5, 300.0}, {6.0, 2000.0}},                                     \
     {{3.2216968170368672, 300.0}, {4.360, 300.0}, {6.0, 2000.0}}},                                                \
    {"eos_dP 3 Wds " TAG, 3, WRT, 3.4, 7.3, 300.0, 4000.0,                                                         \
     {{3.4704366058214107, 300.0}, {4.5, 300.0}, {4.9, 300.0}, {6.5, 2500.0}},                                     \
     {{3.4704366058214107, 300.0}, {4.6908, 300.0}, {6.5, 2500.0}}},                                               \
    {"eos_dP 4 Rwd " TAG, 4, WRT, 3.5, 7.5, 300.0, 4000.0,                                                         \
     {{3.5618101265822784, 300.0}, {4.3, 300.0}, {4.9, 300.0}, {6.5, 2500.0}},                                     \
     {{3.5618101265822784, 300.0}, {4.5697, 300.0}, {6.5, 2500.0}}},                                               \
    {"eos_dP 5 Brg " TAG, 5, WRT, 3.9, 8.4, 300.0, 4000.0,                                                         \
     {{3.9826826945965248, 300.0}, {4.3, 300.0}, {4.8, 300.0}, {7.0, 3000.0}},                                     \
     {{3.9826826945965248, 300.0}, {4.5446, 300.0}, {7.0, 3000.0}}},                                               \
    {"eos_dP 6 PPv " TAG, 6, WRT, 4.0, 35.0, 300.0, 4000.0,                                                        \
     {{4.0593408815204208, 300.0}, {5.0, 300.0}, {5.6, 300.0}, {34.72134444091779, 2629.8994293511628}},           \
     {{4.0593408815204208, 300.0}, {5.2845, 300.0}, {35.0, 1912.5}, {34.72134444091779, 2629.8994293511628}}}

const phase_case cases[] = {EOS_DP_CASES(0, "drho"), EOS_DP_CASES(1, "dT")};

#undef EOS_DP_CASES

auto forward_at(const phase_case& c) {
    return [ph = c.phase, w = c.wrt](auto rho, auto T) { return eos_dP(rho, T, ph, w); };
}
auto adjoint_at(const phase_case& c) {
    return [ph = c.phase, w = c.wrt](aad::ad<double>& rho, aad::ad<double>& T, aad::ad<double>& y) {
        eos_dP_adj(rho, T, ph, w, y);
    };
}
aad::verify::spec<2> make_spec(const phase_case& c) {
    return aad::verify::spec<2>{c.name, {{c.rho_lo, c.rho_hi}, {c.T_lo, c.T_hi}}, c.v1, c.v23};
}

}  // namespace

TEST_CASE("V1 finite difference: eos_dP") {
    for (const auto& c : cases) ::aad::verify::v1(make_spec(c), forward_at(c), adjoint_at(c));
}
TEST_CASE("V2 dot-product: eos_dP") {
    for (const auto& c : cases) ::aad::verify::v2(make_spec(c), forward_at(c), adjoint_at(c));
}
TEST_CASE("V3 contract: eos_dP") {
    for (const auto& c : cases) ::aad::verify::v3(make_spec(c), forward_at(c), adjoint_at(c));
}
