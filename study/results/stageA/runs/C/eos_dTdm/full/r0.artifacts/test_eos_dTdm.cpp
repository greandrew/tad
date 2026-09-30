// tests/adjoint/test_eos_dTdm.cpp — V1/V2/V3 for eos_dTdm (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierC/eos_dTdm.hpp"
#include "src/adjoint/eos_dTdm_adj.hpp"

// eos_dTdm(m, r, rho, T, phase): m (g), r (cm), rho (g/cm^3) and T (K) differentiated; phase is an R7 control integer,
// so it is not a driver argument: each case fixes it in the wrapper lambdas below (ids 0-6; an unknown id gives NaN,
// which V3 cannot compare, so it is not tested). rho and T domains and points are eos_dP's (test_eos_dP.cpp), whose
// debye3 region switches (continuous to double rounding) are the only value-dependent switches besides r < 1.
// Output unit: dT/dm in cgs is ~1e-25 K/g and its gradient 1e-52 .. 1e-26, below the harness's floor of 1 in every
// scale (V1 max(1, |fd|, |f|/D_i), V2 max(1, ..), V3 max(1, ..)), which would make every check vacuous. The wrappers
// therefore report the output in units of 2^-186 K/g (y' = K y, K = 2^186 ~ 9.8e55, a power of two so the rescaling is
// exact): the forward lambda returns K * eos_dTdm, the adjoint lambda seeds eos_dTdm_adj with K * ybar' and returns
// y.v' = K * y.v. With the outer domains below |K f| / D_i >= 1 for every argument, so V1 is the harness's relative,
// unit-invariant check on every component. The inputs are not rescaled.
// The source-level branch r < 1 is the one kink. Each (phase, point set) has two cases:
// - "outer": r in [2e8, 4e8] cm, m in [1e27, 3e27] g (planetary interiors), all on the r >= 1 arm; V1 hand points are
//   eos_dP's V1 (rho, T) points (both sides of debye3's y0 = 4), V2/V3 add eos_dP's V2/V3 points and the domain corner.
// - "centre": r in [0, 0.9] cm, m in [0, 100] g, the r < 1 arm (result 0, all derivatives 0); h_r = eps^(1/3) * 0.9
//   = 5.5e-6, so the random points and the V1 hand point r = 0.5 are >= 10h from r = 1. V2/V3 add r = 0 (the centre),
//   r = 1 - 1e-7 and r = 1 exactly (on the kink, the r >= 1 arm is taken).
namespace {

constexpr double K = 0x1p186;   // output unit 2^-186 K/g (see above)

struct phase_case {
    const char* name;
    int phase;
    double m_lo, m_hi, r_lo, r_hi, rho_lo, rho_hi, T_lo, T_hi;
    std::vector<std::array<double, 4>> v1;
    std::vector<std::array<double, 4>> v23;
};

#define EOS_DTDM_CASES(PH, TAG, RLO, RHI, TLO, THI, RHO0, T0, RHO1, T1)                                            \
    {"eos_dTdm " #PH " " TAG " outer", PH, 1e27, 3e27, 2e8, 4e8, RLO, RHI, TLO, THI,                               \
     {{2e27, 3e8, RHO0, T0}, {1.5e27, 2.5e8, RHO1, T1}},                                                           \
     {{2e27, 3e8, RHO0, T0}, {1.5e27, 2.5e8, RHO1, T1}, {3e27, 2e8, RHI, THI}}},                                   \
    {"eos_dTdm " #PH " " TAG " centre", PH, 0.0, 100.0, 0.0, 0.9, RLO, RHI, TLO, THI,                              \
     {{10.0, 0.5, RHO0, T0}},                                                                                      \
     {{0.0, 0.0, RHO0, T0}, {50.0, 1.0 - 1e-7, RHO1, T1}, {50.0, 1.0, RHO0, T0}, {50.0, 1.0, RHO1, T1}}}

const phase_case cases[] = {
    EOS_DTDM_CASES(0, "Fe hcp", 8.0, 23.0, 300.0, 4000.0, 8.43, 300.0, 21.0, 300.0),
    EOS_DTDM_CASES(0, "Fe hcp hot", 8.0, 23.0, 300.0, 4000.0, 12.0, 1500.0, 23.0, 300.0),
    EOS_DTDM_CASES(1, "Fe liquid", 7.0, 22.0, 300.0, 5000.0, 7.0183486238532113, 1811.0, 12.0, 300.0),
    EOS_DTDM_CASES(1, "Fe liquid hot", 7.0, 22.0, 300.0, 5000.0, 21.349932416960669, 3200.0, 12.0, 300.0),
    EOS_DTDM_CASES(2, "Fo", 3.2, 6.8, 300.0, 4000.0, 4.2, 300.0, 4.5, 300.0),
    EOS_DTDM_CASES(2, "Fo hot", 3.2, 6.8, 300.0, 4000.0, 3.2216968170368672, 300.0, 6.0, 2000.0),
    EOS_DTDM_CASES(3, "Wds", 3.4, 7.3, 300.0, 4000.0, 4.5, 300.0, 4.9, 300.0),
    EOS_DTDM_CASES(3, "Wds hot", 3.4, 7.3, 300.0, 4000.0, 3.4704366058214107, 300.0, 6.5, 2500.0),
    EOS_DTDM_CASES(4, "Rwd", 3.5, 7.5, 300.0, 4000.0, 4.3, 300.0, 4.9, 300.0),
    EOS_DTDM_CASES(4, "Rwd hot", 3.5, 7.5, 300.0, 4000.0, 3.5618101265822784, 300.0, 6.5, 2500.0),
    EOS_DTDM_CASES(5, "Brg", 3.9, 8.4, 300.0, 4000.0, 4.3, 300.0, 4.8, 300.0),
    EOS_DTDM_CASES(5, "Brg hot", 3.9, 8.4, 300.0, 4000.0, 3.9826826945965248, 300.0, 7.0, 3000.0),
    EOS_DTDM_CASES(6, "PPv", 4.0, 35.0, 300.0, 4000.0, 5.0, 300.0, 5.6, 300.0),
    EOS_DTDM_CASES(6, "PPv hot", 4.0, 35.0, 300.0, 4000.0, 4.0593408815204208, 300.0, 34.72134444091779, 2629.8994293511628),
};

#undef EOS_DTDM_CASES

auto forward_at(const phase_case& c) {
    return [ph = c.phase](auto m, auto r, auto rho, auto T) {
        using S = decltype(m);
        return S(K) * eos_dTdm(m, r, rho, T, ph);
    };
}
auto adjoint_at(const phase_case& c) {
    return [ph = c.phase](aad::ad<double>& m, aad::ad<double>& r, aad::ad<double>& rho, aad::ad<double>& T,
                          aad::ad<double>& y) {
        y.a *= K;   // seed for y = f from the seed for y' = K f
        eos_dTdm_adj(m, r, rho, T, ph, y);
        y.v *= K;   // report y' = K f
    };
}
aad::verify::spec<4> make_spec(const phase_case& c) {
    return aad::verify::spec<4>{c.name,
                                {{c.m_lo, c.m_hi}, {c.r_lo, c.r_hi}, {c.rho_lo, c.rho_hi}, {c.T_lo, c.T_hi}},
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
