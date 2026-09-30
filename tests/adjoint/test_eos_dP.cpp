// tests/adjoint/test_eos_dP.cpp — V1/V2/V3 for eos_dP (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierC/eos_dP.hpp"
#include "src/adjoint/eos_dP_adj.hpp"

#include <string>

// eos_dP(rho, T, phase, wrt): rho (g/cm^3) and T (K) differentiated; phase and wrt are R7 control integers, so they are
// not driver arguments: each case fixes them in the wrapper lambdas below. Every phase 0-11 is run with wrt = 0 (dP/drho)
// and wrt = 1 (dP/dT); an unknown id gives NaN, which V3 cannot compare, so it is not tested. The wrt / eqn / debye /
// electronic branches are decided by (phase, wrt) alone, so within one case they are not kinks. For the ice phases
// (7-11) wrt = 1 is the constant-0 arm (out = T(0)) and wrt = 0 the cold curve alone.
// Domains of phases 0-6 and their hand points are those of test_eos_press.cpp (MAGRATHEA's range for each phase: rho
// from the zero-pressure density rho0 = mmol / V0, T from 300 K); the value-dependent switches are the same: debye3's
// regions at y = Theta/T and y0 = Theta/T0 equal to 4 (D3 continuous across them to double rounding, far below V1's
// resolution), for which the V1 hand points keep y0 on each side of 4 with a margin >> 10h in rho and the V2/V3 lists add
// a point near the crossing (and for PPv one near y = 4 at high rho). Also in both lists: the reference state (rho0, T0).
// Ice domains: from rho0 = 18.01528 / V0 up to the golden rows of tests/primal/test_eos_dP_water.cpp; no value-dependent
// branch, the hand point is the reference density.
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
    {"7 Ice Ih", 7, 0.92, 0.96, 150.0, 500.0,
     {{18.01528 / 19.56, 300.0}}, {{18.01528 / 19.56, 300.0}}},
    {"8 Ice Dummy", 8, 1.27, 1.40, 150.0, 500.0,
     {{18.01528 / 14.17, 300.0}}, {{18.01528 / 14.17, 300.0}}},
    {"9 Ice VI", 9, 1.27, 1.50, 150.0, 500.0,
     {{18.01528 / 14.17, 300.0}}, {{18.01528 / 14.17, 300.0}}},
    {"10 Ice VII", 10, 1.45, 2.50, 150.0, 500.0,
     {{18.01528 / 12.49, 300.0}}, {{18.01528 / 12.49, 300.0}}},
    {"11 Ice X", 11, 1.8, 4.5, 150.0, 500.0,
     {{18.01528 / 10.18, 300.0}}, {{18.01528 / 10.18, 300.0}}},
};

// spec names seed the random points, so each (phase, wrt) case gets its own name (owned by the caller's string).
std::string case_name(const phase_case& c, int wrt) {
    return std::string("eos_dP ") + c.name + (wrt == 0 ? " d/drho" : " d/dT");
}
auto forward_at(const phase_case& c, int wrt) {
    return [ph = c.phase, wrt](auto rho, auto T) { return eos_dP(rho, T, ph, wrt); };
}
auto adjoint_at(const phase_case& c, int wrt) {
    return [ph = c.phase, wrt](aad::ad<double>& rho, aad::ad<double>& T, aad::ad<double>& y) { eos_dP_adj(rho, T, ph, wrt, y); };
}
aad::verify::spec<2> make_spec(const phase_case& c, const std::string& name) {
    return aad::verify::spec<2>{name.c_str(), {{c.rho_lo, c.rho_hi}, {c.T_lo, c.T_hi}}, c.v1, c.v23};
}

}  // namespace

TEST_CASE("V1 finite difference: eos_dP") {
    for (const auto& c : cases)
        for (int wrt = 0; wrt < 2; ++wrt) {
            const std::string name = case_name(c, wrt);
            ::aad::verify::v1(make_spec(c, name), forward_at(c, wrt), adjoint_at(c, wrt));
        }
}
TEST_CASE("V2 dot-product: eos_dP") {
    for (const auto& c : cases)
        for (int wrt = 0; wrt < 2; ++wrt) {
            const std::string name = case_name(c, wrt);
            ::aad::verify::v2(make_spec(c, name), forward_at(c, wrt), adjoint_at(c, wrt));
        }
}
TEST_CASE("V3 contract: eos_dP") {
    for (const auto& c : cases)
        for (int wrt = 0; wrt < 2; ++wrt) {
            const std::string name = case_name(c, wrt);
            ::aad::verify::v3(make_spec(c, name), forward_at(c, wrt), adjoint_at(c, wrt));
        }
}
