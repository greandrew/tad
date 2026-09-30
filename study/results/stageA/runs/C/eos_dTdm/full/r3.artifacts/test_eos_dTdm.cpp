// tests/adjoint/test_eos_dTdm.cpp — V1/V2/V3 for eos_dTdm (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierC/eos_dTdm.hpp"
#include "src/adjoint/eos_dTdm_adj.hpp"

// eos_dTdm(m, r, rho, T, phase): m (g), r (cm), rho (g/cm^3), T (K) differentiated; phase is an R7 control integer,
// fixed per case in the wrapper lambdas (ids 0-6; an unknown id gives NaN, which V3 cannot compare, so it is not
// tested). rho and T use eos_dP's domains and hand points (test_eos_dP.cpp), which place debye3's y = 4 / y0 = 4
// region boundaries (inherited through eos_dP; D3 continuous across them to double rounding) >> 10h from the V1 points.
// m and r enter only as the factor m / r^4, so their domain is chosen for the output's magnitude, not for physics:
// |dT/dm| ~ 1e-18 * m / r^4 across the phases, so at planetary scale (m ~ 1e27 g, r ~ 1e8 cm) the output is ~1e-25
// and the harness's max(1, ...) scales would make V1-V3 vacuous. m in [1e19, 1e21] g and r in [1.1, 3] cm give
// |dT/dm| ~ 0.3 ... 1e3, where the bounds act relatively.
// The branch r < 1 (early return 0) is a kink at r = 1. The formula-arm cases keep r >= 1.1 (0.1 >> 10h = 1.8e-4 cm
// from it); separate constant-arm cases take r in [0, 0.9] (r = 0 included). V2/V3 add r = 1 exactly (formula arm,
// since 1 < 1 is false) and r = 1 - 2^-53 (constant arm).
namespace {

struct phase_case {
    const char* name;
    int phase;
    double r_lo, r_hi, rho_lo, rho_hi, T_lo, T_hi;
    std::vector<std::array<double, 4>> v1;
    std::vector<std::array<double, 4>> v23;
};

constexpr double m_lo = 1e19, m_hi = 1e21;
constexpr double r_below = 0.99999999999999989;   // 1 - 2^-53, the largest double below the kink

const phase_case cases[] = {
    {"eos_dTdm 0 Fe hcp", 0, 1.1, 3.0, 8.0, 23.0, 300.0, 4000.0,
     {{1e20, 2.0, 8.43, 300.0}, {1e20, 1.5, 12.0, 1500.0}, {5e20, 2.5, 21.0, 300.0}, {5e20, 2.5, 23.0, 300.0}},
     {{1e20, 2.0, 8.43, 300.0}, {1e20, 1.0, 12.0, 1500.0}, {5e20, 2.5, 22.39, 300.0}, {5e20, 2.5, 23.0, 306.25}}},
    {"eos_dTdm 1 Fe liquid", 1, 1.1, 3.0, 7.0, 22.0, 300.0, 5000.0,
     {{1e20, 2.0, 7.0183486238532113, 1811.0}, {1e20, 1.5, 12.0, 300.0}, {5e20, 2.5, 21.349932416960669, 3200.0}},
     {{1e20, 2.0, 7.0183486238532113, 1811.0}, {1e20, 1.0, 12.0, 300.0}, {5e20, 2.5, 21.349932416960669, 3200.0}}},
    {"eos_dTdm 2 Fo", 2, 1.1, 3.0, 3.2, 6.8, 300.0, 4000.0,
     {{1e20, 2.0, 3.2216968170368672, 300.0}, {1e20, 1.5, 4.2, 300.0}, {5e20, 2.5, 4.5, 300.0}, {5e20, 2.5, 6.0, 2000.0}},
     {{1e20, 2.0, 3.2216968170368672, 300.0}, {1e20, 1.0, 4.360, 300.0}, {5e20, 2.5, 6.0, 2000.0}}},
    {"eos_dTdm 3 Wds", 3, 1.1, 3.0, 3.4, 7.3, 300.0, 4000.0,
     {{1e20, 2.0, 3.4704366058214107, 300.0}, {1e20, 1.5, 4.5, 300.0}, {5e20, 2.5, 4.9, 300.0}, {5e20, 2.5, 6.5, 2500.0}},
     {{1e20, 2.0, 3.4704366058214107, 300.0}, {1e20, 1.0, 4.6908, 300.0}, {5e20, 2.5, 6.5, 2500.0}}},
    {"eos_dTdm 4 Rwd", 4, 1.1, 3.0, 3.5, 7.5, 300.0, 4000.0,
     {{1e20, 2.0, 3.5618101265822784, 300.0}, {1e20, 1.5, 4.3, 300.0}, {5e20, 2.5, 4.9, 300.0}, {5e20, 2.5, 6.5, 2500.0}},
     {{1e20, 2.0, 3.5618101265822784, 300.0}, {1e20, 1.0, 4.5697, 300.0}, {5e20, 2.5, 6.5, 2500.0}}},
    {"eos_dTdm 5 Brg", 5, 1.1, 3.0, 3.9, 8.4, 300.0, 4000.0,
     {{1e20, 2.0, 3.9826826945965248, 300.0}, {1e20, 1.5, 4.3, 300.0}, {5e20, 2.5, 4.8, 300.0}, {5e20, 2.5, 7.0, 3000.0}},
     {{1e20, 2.0, 3.9826826945965248, 300.0}, {1e20, 1.0, 4.5446, 300.0}, {5e20, 2.5, 7.0, 3000.0}}},
    {"eos_dTdm 6 PPv", 6, 1.1, 3.0, 4.0, 35.0, 300.0, 4000.0,
     {{1e20, 2.0, 4.0593408815204208, 300.0}, {1e20, 1.5, 5.0, 300.0}, {5e20, 2.5, 5.6, 300.0},
      {5e20, 2.5, 34.72134444091779, 2629.8994293511628}},
     {{1e20, 2.0, 4.0593408815204208, 300.0}, {1e20, 1.0, 5.2845, 300.0}, {5e20, 2.5, 35.0, 1912.5},
      {5e20, 2.5, 34.72134444091779, 2629.8994293511628}}},
    {"eos_dTdm 0 Fe hcp centre", 0, 0.0, 0.9, 8.0, 23.0, 300.0, 4000.0,
     {{1e20, 0.0, 12.0, 1500.0}, {1e20, 0.5, 21.0, 300.0}, {1e20, 0.9, 12.0, 3000.0}},
     {{1e20, 0.0, 12.0, 1500.0}, {1e20, r_below, 12.0, 1500.0}}},
    {"eos_dTdm 1 Fe liquid centre", 1, 0.0, 0.9, 7.0, 22.0, 300.0, 5000.0,
     {{1e20, 0.5, 12.0, 300.0}},
     {{1e20, 0.0, 12.0, 300.0}, {1e20, r_below, 12.0, 3000.0}}},
    {"eos_dTdm 6 PPv centre", 6, 0.0, 0.9, 4.0, 35.0, 300.0, 4000.0,
     {{1e20, 0.5, 5.0, 300.0}},
     {{1e20, 0.0, 5.0, 300.0}, {1e20, r_below, 30.0, 2000.0}}},
};

auto forward_at(const phase_case& c) {
    return [ph = c.phase](auto m, auto r, auto rho, auto T) { return eos_dTdm(m, r, rho, T, ph); };
}
auto adjoint_at(const phase_case& c) {
    return [ph = c.phase](aad::ad<double>& m, aad::ad<double>& r, aad::ad<double>& rho, aad::ad<double>& T,
                          aad::ad<double>& y) { eos_dTdm_adj(m, r, rho, T, ph, y); };
}
aad::verify::spec<4> make_spec(const phase_case& c) {
    return aad::verify::spec<4>{
        c.name, {{m_lo, m_hi}, {c.r_lo, c.r_hi}, {c.rho_lo, c.rho_hi}, {c.T_lo, c.T_hi}}, c.v1, c.v23};
}

}  // namespace

TEST_CASE("V1 finite difference: eos_dTdm") {
    for (const auto& c : cases) ::aad::verify::v1(make_spec(c), forward_at(c), adjoint_at(c));
}
TEST_CASE("V2 dot-product: eos_dTdm") {
    for (const auto& c : cases) ::aad::verify::v2(make_spec(c), forward_at(c), adjoint_at(c));
}
TEST_CASE("V3 contract: eos_dTdm") {
    for (const auto& c : cases) ::aad::verify::v3(make_spec(c), forward_at(c), adjoint_at(c));
}
