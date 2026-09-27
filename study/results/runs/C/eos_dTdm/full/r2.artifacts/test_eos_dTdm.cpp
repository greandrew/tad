// tests/adjoint/test_eos_dTdm.cpp — V1/V2/V3 for eos_dTdm (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierC/eos_dTdm.hpp"
#include "src/adjoint/eos_dTdm_adj.hpp"

// eos_dTdm(m, r, rho, T, phase): m (g), r (cm), rho (g/cm^3), T (K) differentiated; phase is an R7 control integer, so
// it is not a driver argument: each case fixes it in the wrapper lambdas below (ids 0-6; an unknown id gives NaN,
// which V3 cannot compare, so it is not tested). rho and T domains and hand points are eos_dP's (test_eos_dP.cpp),
// including its debye3 y = 4 / y0 = 4 boundary points (the only value-dependent switches inside eos_dP, continuous to
// rounding). The one source-level kink is the early return at r = 1 cm:
// - "interior" cases: m in [1e24, 6e28] g, r in [1e7, 1.3e9] cm (planetary scales); r >= 1e7 is >> 10h (10h <= 7.9e4 cm)
//   from the kink, so every point takes the r >= 1 arm;
// - "centre" cases: m in [0, 1e6] g, r in [0, 0.95] cm, so every random point takes the r < 1 arm (dT/dm = 0); V1 adds
//   r = 1.05 (other arm) and r = 0, both >= 10h (10h ~ 6.4e-5 cm) from r = 1; V2/V3 add r = 1 exactly (r < 1 false:
//   the formula arm), the largest double below 1 (the zero arm) and r = 0;
// - "amplified" cases: see below.
namespace {

struct phase_case {
    const char* name;
    int phase;
    double m_lo, m_hi, r_lo, r_hi, rho_lo, rho_hi, T_lo, T_hi;
    std::vector<std::array<double, 4>> v1;
    std::vector<std::array<double, 4>> v23;
};

constexpr double below1 = 0.99999999999999989;   // nextafter(1.0, 0.0)

#define EOS_DTDM_CASES(TAG, MLO, MHI, RLO, RHI, M, RA, RB, RC, RD)                                                   \
    {"eos_dTdm 0 Fe hcp " TAG, 0, MLO, MHI, RLO, RHI, 8.0, 23.0, 300.0, 4000.0,                                      \
     {{M, RA, 8.43, 300.0}, {M, RB, 12.0, 1500.0}, {M, RA, 21.0, 300.0}, {M, RB, 23.0, 300.0}},                     \
     {{M, RC, 8.43, 300.0}, {M, RD, 12.0, 1500.0}, {M, RC, 22.39, 300.0}, {M, RD, 23.0, 306.25}, {M, 0.0, 12.0, 1500.0}}}, \
    {"eos_dTdm 1 Fe liquid " TAG, 1, MLO, MHI, RLO, RHI, 7.0, 22.0, 300.0, 5000.0,                                   \
     {{M, RA, 7.0183486238532113, 1811.0}, {M, RB, 12.0, 300.0}, {M, RA, 21.349932416960669, 3200.0}},             \
     {{M, RC, 7.0183486238532113, 1811.0}, {M, RD, 12.0, 300.0}, {M, RC, 21.349932416960669, 3200.0},              \
      {M, 0.0, 12.0, 300.0}}},                                                                                      \
    {"eos_dTdm 2 Fo " TAG, 2, MLO, MHI, RLO, RHI, 3.2, 6.8, 300.0, 4000.0,                                           \
     {{M, RA, 3.2216968170368672, 300.0}, {M, RB, 4.2, 300.0}, {M, RA, 4.5, 300.0}, {M, RB, 6.0, 2000.0}},          \
     {{M, RC, 3.2216968170368672, 300.0}, {M, RD, 4.360, 300.0}, {M, RC, 6.0, 2000.0}, {M, 0.0, 4.5, 300.0}}},      \
    {"eos_dTdm 3 Wds " TAG, 3, MLO, MHI, RLO, RHI, 3.4, 7.3, 300.0, 4000.0,                                          \
     {{M, RA, 3.4704366058214107, 300.0}, {M, RB, 4.5, 300.0}, {M, RA, 4.9, 300.0}, {M, RB, 6.5, 2500.0}},          \
     {{M, RC, 3.4704366058214107, 300.0}, {M, RD, 4.6908, 300.0}, {M, RC, 6.5, 2500.0}, {M, 0.0, 4.9, 300.0}}},     \
    {"eos_dTdm 4 Rwd " TAG, 4, MLO, MHI, RLO, RHI, 3.5, 7.5, 300.0, 4000.0,                                          \
     {{M, RA, 3.5618101265822784, 300.0}, {M, RB, 4.3, 300.0}, {M, RA, 4.9, 300.0}, {M, RB, 6.5, 2500.0}},          \
     {{M, RC, 3.5618101265822784, 300.0}, {M, RD, 4.5697, 300.0}, {M, RC, 6.5, 2500.0}, {M, 0.0, 4.9, 300.0}}},     \
    {"eos_dTdm 5 Brg " TAG, 5, MLO, MHI, RLO, RHI, 3.9, 8.4, 300.0, 4000.0,                                          \
     {{M, RA, 3.9826826945965248, 300.0}, {M, RB, 4.3, 300.0}, {M, RA, 4.8, 300.0}, {M, RB, 7.0, 3000.0}},          \
     {{M, RC, 3.9826826945965248, 300.0}, {M, RD, 4.5446, 300.0}, {M, RC, 7.0, 3000.0}, {M, 0.0, 4.8, 300.0}}},     \
    {"eos_dTdm 6 PPv " TAG, 6, MLO, MHI, RLO, RHI, 4.0, 35.0, 300.0, 4000.0,                                         \
     {{M, RA, 4.0593408815204208, 300.0}, {M, RB, 5.0, 300.0}, {M, RA, 5.6, 300.0},                                 \
      {M, RB, 34.72134444091779, 2629.8994293511628}},                                                              \
     {{M, RC, 4.0593408815204208, 300.0}, {M, RD, 5.2845, 300.0}, {M, RC, 35.0, 1912.5},                            \
      {M, RD, 34.72134444091779, 2629.8994293511628}, {M, 0.0, 5.6, 300.0}}}

// interior: every hand point at planetary r (both V1 r values and both V2/V3 r values >> 10h from r = 1; the extra
// V2/V3 point r = 0 is the centre's zero arm at planetary m). centre: V1 r = 1.05 (formula arm) and r = 0 (zero arm),
// V2/V3 r = 1 exactly (formula arm) and below1 (zero arm), plus r = 0.
// amplified: at planetary scales |dT/dm| ~ 1e-25 K/g, so V1/V2 compare against their absolute floor of 1; with
// m in [1e27, 1e28] g and r in [1.5, 4] cm (r >> 1 + 10h, 10h = 2.4e-4 cm) |f| ~ 1e6-1e9, so the r, rho and T
// components and V2 are relative checks. (dT/dm is linear in m with dT/dm/m < 1e-17 at any r >= 1, so the
// m component stays below the floor in every case.) V2/V3 add r = 1 exactly and below1 at this m.
const phase_case cases[] = {
    EOS_DTDM_CASES("interior", 1e24, 6e28, 1e7, 1.3e9, 3e27, 3.2e8, 6.4e8, 1.0e8, 1.2e9),
    EOS_DTDM_CASES("centre", 0.0, 1e6, 0.0, 0.95, 5e5, 1.05, 0.0, 1.0, below1),
    EOS_DTDM_CASES("amplified", 1e27, 1e28, 1.5, 4.0, 5e27, 1.5, 3.0, 1.0, below1),
};

#undef EOS_DTDM_CASES

auto forward_at(const phase_case& c) {
    return [ph = c.phase](auto m, auto r, auto rho, auto T) { return eos_dTdm(m, r, rho, T, ph); };
}
auto adjoint_at(const phase_case& c) {
    return [ph = c.phase](aad::ad<double>& m, aad::ad<double>& r, aad::ad<double>& rho, aad::ad<double>& T,
                          aad::ad<double>& y) { eos_dTdm_adj(m, r, rho, T, ph, y); };
}
aad::verify::spec<4> make_spec(const phase_case& c) {
    return aad::verify::spec<4>{c.name, {{c.m_lo, c.m_hi}, {c.r_lo, c.r_hi}, {c.rho_lo, c.rho_hi}, {c.T_lo, c.T_hi}},
                                c.v1, c.v23};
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
