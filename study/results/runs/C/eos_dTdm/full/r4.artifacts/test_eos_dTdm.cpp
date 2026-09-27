// tests/adjoint/test_eos_dTdm.cpp — V1/V2/V3 for eos_dTdm (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierC/eos_dTdm.hpp"
#include "src/adjoint/eos_dTdm_adj.hpp"

#include <string>

// eos_dTdm(m, r, rho, T, phase): m (g), r (cm), rho (g/cm^3), T (K) differentiated; phase is an R7 control integer,
// fixed per case in the wrapper lambdas (ids 0-6; an unknown id gives NaN, which V3 cannot compare, so it is not
// tested). The one source-level branch is r < 1 (value jumps from 0 to the adiabat gradient), so each phase has
// three cases:
//  - planetary: m in [1e25, 6e27], r in [1e8, 7e8] (else arm; h_r ~ 4e3 cm, so the kink at r = 1 is unreachable).
//    Here dT/dm ~ 1e-25 and its gradient smaller still, below the harness's absolute floors (max(1, ...)), so this
//    case exercises the physical range and V3's exact checks only;
//  - scaled near centre: m in [1e24, 1e26], r in [1.5, 10] (else arm; |f| ~ 1e2 .. 4e7, so V1 on r, rho, T and
//    V2 on all four components are relative checks; h_r <= 6e-5, 10h <= 6e-4), V1 hand point r = 1.01 (0.01 from
//    the kink), V2/V3 point exactly on it (r = 1, else arm);
//  - centre: m in [0, 1e3], r in [0, 0.9] (then arm, gradient 0), V1 hand point r = 0.99 (10h ~ 6e-5), V2/V3
//    points just below the kink and at r = 0.
// rho/T domains and (rho, T) hand points are eos_dP's (test_eos_dP.cpp): they keep debye3's y = Theta/T and
// y0 = Theta/T0 region switches (continuous to double rounding) >> 10h in rho for V1, and put V2/V3 points on them.
namespace {

using pt2 = std::array<double, 2>;
using pt4 = std::array<double, 4>;

struct phase_row {
    const char* name;
    int phase;
    double rho_lo, rho_hi, T_lo, T_hi;
    std::vector<pt2> v1;    // (rho, T); the first is the reference state (rho0, T0)
    std::vector<pt2> v23;
};

const phase_row rows[] = {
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

struct dtdm_case {
    std::string name;
    int phase;
    aad::verify::range dom[4];
    std::vector<pt4> v1;
    std::vector<pt4> v23;
};

std::vector<pt4> lift(const std::vector<pt2>& p, double m, double r) {
    std::vector<pt4> out;
    for (const auto& q : p) out.push_back({m, r, q[0], q[1]});
    return out;
}

std::vector<dtdm_case> make_cases() {
    std::vector<dtdm_case> cs;
    for (const auto& w : rows) {
        const pt2 ref = w.v1.front();
        const aad::verify::range rho{w.rho_lo, w.rho_hi}, T{w.T_lo, w.T_hi};
        cs.push_back({std::string("eos_dTdm ") + w.name + " planetary", w.phase,
                      {{1e25, 6e27}, {1e8, 7e8}, rho, T}, lift(w.v1, 3e27, 4e8), lift(w.v23, 3e27, 4e8)});
        cs.push_back({std::string("eos_dTdm ") + w.name + " scaled near centre", w.phase,
                      {{1e24, 1e26}, {1.5, 10.0}, rho, T},
                      {{1e25, 1.01, ref[0], ref[1]}},
                      {{1e25, 1.0, ref[0], ref[1]}}});
        cs.push_back({std::string("eos_dTdm ") + w.name + " centre", w.phase,
                      {{0.0, 1e3}, {0.0, 0.9}, rho, T},
                      {{10.0, 0.99, ref[0], ref[1]}},
                      {{10.0, 0.9999999999999999, ref[0], ref[1]}, {0.0, 0.0, ref[0], ref[1]}}});
    }
    return cs;
}

const std::vector<dtdm_case> cases = make_cases();

auto forward_at(const dtdm_case& c) {
    return [ph = c.phase](auto m, auto r, auto rho, auto T) { return eos_dTdm(m, r, rho, T, ph); };
}
auto adjoint_at(const dtdm_case& c) {
    return [ph = c.phase](aad::ad<double>& m, aad::ad<double>& r, aad::ad<double>& rho, aad::ad<double>& T,
                          aad::ad<double>& y) { eos_dTdm_adj(m, r, rho, T, ph, y); };
}
aad::verify::spec<4> make_spec(const dtdm_case& c) {
    return aad::verify::spec<4>{c.name.c_str(), {c.dom[0], c.dom[1], c.dom[2], c.dom[3]}, c.v1, c.v23};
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
