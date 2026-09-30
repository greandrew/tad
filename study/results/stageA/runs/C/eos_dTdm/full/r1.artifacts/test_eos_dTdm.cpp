// tests/adjoint/test_eos_dTdm.cpp — V1/V2/V3 for eos_dTdm (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierC/eos_dTdm.hpp"
#include "src/adjoint/eos_dTdm_adj.hpp"

#include <string>

// eos_dTdm(m, r, rho, T, phase): m (g), r (cm), rho (g/cm^3), T (K) differentiated; phase is an R7 control integer,
// fixed per case in the wrapper lambdas below (ids 0-6; an unknown id gives NaN, which V3 cannot compare).
// The source-level branch is r < 1 (early return 0). Three r regimes per phase:
//   interior — r in [1e7, 6.4e8] cm, m in [1e25, 6e27] g: MAGRATHEA's use; dT/dm ~ 1e-24 K/g, so the harness's
//              absolute floor makes this regime a smoke test of values and contract only;
//   near     — r in [1.01, 10] cm, same m: dT/dm up to ~1e10 K/g, so the rho, T and r components are checked at
//              V1's relative 1e-6 and resolved in V2's dot product (dT/dm/m, the m component, stays < 1e-16 at
//              every r >= 1 and is below the harness floor in all regimes). 10h in r is 6.1e-4; the lower bound
//              1.01 keeps random points 1.6e1 * 10h from the kink; the V1 hand point r = 1.01 likewise; V2/V3 add
//              r = 1 exactly (the r >= 1 arm);
//   centre   — r in [0, 0.9] cm: the zero arm; V1 hand point r = 0.99 (10h = 5.4e-5), V2/V3 add r = 1 - 1e-7.
// rho and T domains and the (rho, T) hand points are eos_dP's (test_eos_dP.cpp), which keep debye3's region
// switches at Theta/T = 4 and Theta/T0 = 4 on each side with a margin >> 10h in rho (the switches are continuous to
// double rounding, far below V1's resolution); combined here with m = 5.97e27 and one r per regime.
namespace {

struct phase_rt {
    const char* tag;
    int phase;
    double rho_lo, rho_hi, T_lo, T_hi;
    std::vector<std::array<double, 2>> v1;
    std::vector<std::array<double, 2>> v23;
};

const phase_rt phases[] = {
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

struct regime {
    const char* tag;
    aad::verify::range m, r;
    double r_v1, r_v23;   // r of the hand points (V1: >= 10h from r = 1; V2/V3: on or next to it)
};

const regime regimes[] = {
    {"interior", {1e25, 6e27}, {1e7, 6.4e8}, 3e8, 6.4e8},
    {"near", {1e25, 6e27}, {1.01, 10.0}, 1.01, 1.0},
    {"centre", {1e25, 6e27}, {0.0, 0.9}, 0.99, 1.0 - 1e-7},
};

constexpr double m_hand = 5.97e27;

struct dtdm_case {
    int phase;
    aad::verify::spec<4> s;
};

std::vector<std::array<double, 4>> lift(const std::vector<std::array<double, 2>>& rt, double r) {
    std::vector<std::array<double, 4>> out;
    for (const auto& p : rt) out.push_back({m_hand, r, p[0], p[1]});
    return out;
}

const std::vector<dtdm_case>& cases() {
    static std::vector<std::string> names;
    static std::vector<dtdm_case> all;
    if (all.empty()) {
        names.reserve(std::size(phases) * std::size(regimes));   // stable c_str() for spec::name
        for (const auto& ph : phases) {
            for (const auto& rg : regimes) {
                names.push_back(std::string("eos_dTdm ") + ph.tag + " " + rg.tag);
                auto v1 = lift(ph.v1, rg.r_v1);
                auto v23 = lift(ph.v23, rg.r_v23);
                all.push_back({ph.phase,
                               aad::verify::spec<4>{names.back().c_str(),
                                                    {rg.m, rg.r, {ph.rho_lo, ph.rho_hi}, {ph.T_lo, ph.T_hi}},
                                                    v1, v23}});
            }
        }
    }
    return all;
}

auto forward_at(const dtdm_case& c) {
    return [ph = c.phase](auto m, auto r, auto rho, auto T) { return eos_dTdm(m, r, rho, T, ph); };
}
auto adjoint_at(const dtdm_case& c) {
    return [ph = c.phase](aad::ad<double>& m, aad::ad<double>& r, aad::ad<double>& rho, aad::ad<double>& T,
                          aad::ad<double>& y) { eos_dTdm_adj(m, r, rho, T, ph, y); };
}

}  // namespace

TEST_CASE("V1 finite difference: eos_dTdm") {
    for (const auto& c : cases()) ::aad::verify::v1(c.s, forward_at(c), adjoint_at(c));
}
TEST_CASE("V2 dot-product: eos_dTdm") {
    for (const auto& c : cases()) ::aad::verify::v2(c.s, forward_at(c), adjoint_at(c));
}
TEST_CASE("V3 contract: eos_dTdm") {
    for (const auto& c : cases()) ::aad::verify::v3(c.s, forward_at(c), adjoint_at(c));
}
