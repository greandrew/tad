// tests/adjoint/test_eos_dP.cpp — V1/V2/V3 for eos_dP (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierC/eos_dP.hpp"
#include "src/adjoint/eos_dP_adj.hpp"

#include <string>

// eos_dP(rho, T, phase, wrt): rho (g/cm^3) and T (K) differentiated; phase and wrt are R7 control integers, so they
// are not driver arguments: each case fixes them in the wrapper lambdas below (phase ids 0-6 x wrt 0 / 1; an unknown
// id gives NaN, which V3 cannot compare, so it is not tested). The wrt / eqn / electronic branches are decided by
// the control integers alone, so within one case they are not kinks. Domains are MAGRATHEA's range for each phase
// (as in test_eos_press.cpp): rho from the zero-pressure density rho0 = mmol / V0 up to deep-interior compression,
// T from 300 K. The only value-dependent switches are debye3's regions, at y = Theta/T and (wrt = 0 only)
// y0 = Theta/T0 equal to 4, and its exp-sum count flips; D3 is continuous across them to double rounding, a jump
// far below V1's resolution at h = eps^(1/3) * max(|x|, D) (DESIGN §9). V1 hand points still keep y0 on each side
// of 4 with a margin >> 10h in rho (10h <= 2.1e-3 g/cm^3); V2/V3 add a point with rho near the y0 = 4 crossing at
// T = T0 = 300 K (there y = y0), and for PPv one near y = 4 at high rho. Also in both lists: the reference state
// (rho0, T0), where Eth = Eth0 exactly.
namespace {

struct phase_case {
    const char* name;
    int phase;
    double rho_lo, rho_hi, T_lo, T_hi;
    std::vector<std::array<double, 2>> v1;
    std::vector<std::array<double, 2>> v23;
};

const phase_case cases[] = {
    {"0 Fe hcp", 0, 8.0, 23.0, 300.0, 4000.0,
     {{8.43, 300.0}, {12.0, 1500.0}, {21.0, 300.0}, {23.0, 300.0}},
     {{8.43, 300.0}, {12.0, 1500.0}, {22.39, 300.0}, {23.0, 306.25}}},
    {"1 Fe liquid", 1, 7.0, 22.0, 300.0, 5000.0,
     {{7.0183486238532113, 1811.0}, {12.0, 300.0}, {21.349932416960669, 3200.0}},
     {{7.0183486238532113, 1811.0}, {12.0, 300.0}, {21.349932416960669, 3200.0}}},
    {"2 Fo", 2, 3.2, 6.8, 300.0, 4000.0,
     {{3.2216968170368672, 300.0}, {4.2, 300.0}, {4.5, 300.0}, {6.0, 2000.0}},
     {{3.2216968170368672, 300.0}, {4.360, 300.0}, {6.0, 2000.0}}},
    {"3 Wds", 3, 3.4, 7.3, 300.0, 4000.0,
     {{3.4704366058214107, 300.0}, {4.5, 300.0}, {4.9, 300.0}, {6.5, 2500.0}},
     {{3.4704366058214107, 300.0}, {4.6908, 300.0}, {6.5, 2500.0}}},
    {"4 Rwd", 4, 3.5, 7.5, 300.0, 4000.0,
     {{3.5618101265822784, 300.0}, {4.3, 300.0}, {4.9, 300.0}, {6.5, 2500.0}},
     {{3.5618101265822784, 300.0}, {4.5697, 300.0}, {6.5, 2500.0}}},
    {"5 Brg", 5, 3.9, 8.4, 300.0, 4000.0,
     {{3.9826826945965248, 300.0}, {4.3, 300.0}, {4.8, 300.0}, {7.0, 3000.0}},
     {{3.9826826945965248, 300.0}, {4.5446, 300.0}, {7.0, 3000.0}}},
    {"6 PPv", 6, 4.0, 35.0, 300.0, 4000.0,
     {{4.0593408815204208, 300.0}, {5.0, 300.0}, {5.6, 300.0}, {34.72134444091779, 2629.8994293511628}},
     {{4.0593408815204208, 300.0}, {5.2845, 300.0}, {35.0, 1912.5}, {34.72134444091779, 2629.8994293511628}}},
};

auto forward_at(const phase_case& c, int wrt) {
    return [ph = c.phase, wrt](auto rho, auto T) { return eos_dP(rho, T, ph, wrt); };
}
auto adjoint_at(const phase_case& c, int wrt) {
    return [ph = c.phase, wrt](aad::ad<double>& rho, aad::ad<double>& T, aad::ad<double>& y) {
        eos_dP_adj(rho, T, ph, wrt, y);
    };
}
// Names live for the whole run (spec stores a const char*); they also seed the random points per (phase, wrt).
const std::string& case_name(const phase_case& c, int wrt) {
    static std::vector<std::string> names = [] {
        std::vector<std::string> v;
        for (int w = 0; w < 2; ++w)
            for (const auto& k : cases) v.push_back(std::string("eos_dP ") + k.name + " wrt=" + std::to_string(w));
        return v;
    }();
    return names[std::size_t(wrt) * (sizeof(cases) / sizeof(cases[0])) + std::size_t(c.phase)];
}
aad::verify::spec<2> make_spec(const phase_case& c, int wrt) {
    return aad::verify::spec<2>{case_name(c, wrt).c_str(), {{c.rho_lo, c.rho_hi}, {c.T_lo, c.T_hi}}, c.v1, c.v23};
}

}  // namespace

TEST_CASE("V1 finite difference: eos_dP") {
    for (int wrt = 0; wrt < 2; ++wrt)
        for (const auto& c : cases) ::aad::verify::v1(make_spec(c, wrt), forward_at(c, wrt), adjoint_at(c, wrt));
}
TEST_CASE("V2 dot-product: eos_dP") {
    for (int wrt = 0; wrt < 2; ++wrt)
        for (const auto& c : cases) ::aad::verify::v2(make_spec(c, wrt), forward_at(c, wrt), adjoint_at(c, wrt));
}
TEST_CASE("V3 contract: eos_dP") {
    for (int wrt = 0; wrt < 2; ++wrt)
        for (const auto& c : cases) ::aad::verify::v3(make_spec(c, wrt), forward_at(c, wrt), adjoint_at(c, wrt));
}
