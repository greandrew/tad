// tests/adjoint/test_eos_dTdm.cpp — V1/V2/V3 for eos_dTdm (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierC/eos_dTdm.hpp"
#include "src/adjoint/eos_dTdm_adj.hpp"

#include <string>
#include <vector>

// eos_dTdm(m, r, rho, T, phase): m (g), r (cm), rho (g/cm^3) and T (K) differentiated; phase is an R7 control integer,
// so it is not a driver argument: each case fixes it in the wrapper lambdas below (ids 0-11; an unknown id gives NaN,
// which V3 cannot compare, so it is not tested). The thermal-type branches are decided by the phase alone, so within one
// case they are not kinks.
// m and r enter only through the factor m / r^4. In the planet model (m ~ 1e27 g, r ~ 1e8 cm) dT/dm is ~1e-24 K/g, where
// V1's and V2's floors of 1 would make every comparison vacuous; the random domain therefore takes m in [1e20, 1e21] and
// r in [1.5, 3] cm (r >= 1, off the centre branch), which puts |dT/dm| at 1-1e3 on the same code path, so the r, rho and
// T components are checked at V1's relative resolution. (dT/dm / m <= 3e-18 whenever r >= 1, so the m component stays
// below V1's absolute floor at any admissible point; it is a single linear factor.) One realistic point
// (m = 2e27, r = 4e8) per case is in both lists.
// Debye phases (0-6): rho/T domains and (rho, T) hand points of test_eos_dP.cpp (debye3's y = 4 and y0 = 4 region
// boundaries, D3 continuous across them far below V1's resolution; V1 points keep y0 on each side of 4 with margin >> 10h).
// The value-dependent switch r < 1 (the centre, result 0): V1 points at r = 0, 0.5 (h_r = eps^(1/3) * 3 = 1.8e-5, so both
// are >= 10h below 1 and r = 0 stays on the centre arm on both sides) and at r = 1.01 (>> 10h above); V2/V3 add r = 1
// exactly (the formula arm) and r = 0.5.
// Ice VI/VII (9, 10; thermal expansion): switch T > T0 = 300 K; alpha1 = 0, so both arms give the same value and
// derivative (no kink in fact); V1 points at T = 250 and 400 (>> 10h = 0.03 K from 300), V2/V3 at T = 300 exactly. This
// branch has no centre arm, so r >= 1 throughout. Ice Ih, Dummy, X (7, 8, 11; no thermal model): result 0 for every
// argument; hand points include r = 0.
namespace {

using pt = std::array<double, 4>;

struct phase_case {
    const char* name;
    int phase;
    double rho_lo, rho_hi, T_lo, T_hi;
    std::vector<pt> v1;
    std::vector<pt> v23;
};

constexpr double mh = 5e20;   // hand-point mass and radius on the checked scale
constexpr double rh = 2.0;
constexpr double mR = 2e27;   // realistic planet-interior mass and radius
constexpr double rR = 4e8;

// Debye phase: the eos_dP (rho, T) hand points at (mh, rh), plus the centre and realistic points at (rho0, 300 K).
phase_case debye_case(const char* name, int phase, double rho_lo, double rho_hi, double T_lo, double T_hi, double rho0,
                      std::vector<std::array<double, 2>> v1, std::vector<std::array<double, 2>> v23) {
    phase_case c{name, phase, rho_lo, rho_hi, T_lo, T_hi, {}, {}};
    for (const auto& p : v1) c.v1.push_back({mh, rh, p[0], p[1]});
    for (const auto& p : v23) c.v23.push_back({mh, rh, p[0], p[1]});
    c.v1.push_back({mh, 0.0, rho0, 300.0});
    c.v1.push_back({mh, 0.5, rho0, 300.0});
    c.v1.push_back({mh, 1.01, rho0, 300.0});
    c.v1.push_back({mR, rR, rho0, 300.0});
    c.v23.push_back({mh, 0.0, rho0, 300.0});
    c.v23.push_back({mh, 0.5, rho0, 300.0});
    c.v23.push_back({mh, 1.0, rho0, 300.0});
    c.v23.push_back({mR, rR, rho0, 300.0});
    return c;
}

// Ice phase: reference density at T below, at (V2/V3 only) and above T0 = 300 K, plus a realistic point; the
// isothermal phases also get r = 0.
phase_case ice_case(const char* name, int phase, double rho_lo, double rho_hi, double rho0, bool centre_ok) {
    phase_case c{name, phase, rho_lo, rho_hi, 150.0, 500.0, {}, {}};
    c.v1 = {{mh, rh, rho0, 250.0}, {mh, rh, rho0, 400.0}, {mR, rR, rho0, 300.0}};
    c.v23 = {{mh, rh, rho0, 250.0}, {mh, rh, rho0, 300.0}, {mh, rh, rho0, 400.0}, {mR, rR, rho0, 300.0}};
    if (centre_ok) {
        c.v1.push_back({mh, 0.0, rho0, 300.0});
        c.v23.push_back({mh, 0.0, rho0, 300.0});
    }
    return c;
}

const std::vector<phase_case> cases = {
    debye_case("0 Fe hcp", 0, 8.0, 23.0, 300.0, 4000.0, 8.43,
               {{8.43, 300.0}, {12.0, 1500.0}, {21.0, 300.0}, {23.0, 300.0}},
               {{8.43, 300.0}, {12.0, 1500.0}, {22.39, 300.0}, {23.0, 306.25}}),
    debye_case("1 Fe liquid", 1, 7.0, 22.0, 300.0, 5000.0, 7.0183486238532113,
               {{7.0183486238532113, 1811.0}, {12.0, 300.0}, {21.349932416960669, 3200.0}},
               {{7.0183486238532113, 1811.0}, {12.0, 300.0}, {21.349932416960669, 3200.0}}),
    debye_case("2 Fo", 2, 3.2, 6.8, 300.0, 4000.0, 3.2216968170368672,
               {{3.2216968170368672, 300.0}, {4.2, 300.0}, {4.5, 300.0}, {6.0, 2000.0}},
               {{3.2216968170368672, 300.0}, {4.360, 300.0}, {6.0, 2000.0}}),
    debye_case("3 Wds", 3, 3.4, 7.3, 300.0, 4000.0, 3.4704366058214107,
               {{3.4704366058214107, 300.0}, {4.5, 300.0}, {4.9, 300.0}, {6.5, 2500.0}},
               {{3.4704366058214107, 300.0}, {4.6908, 300.0}, {6.5, 2500.0}}),
    debye_case("4 Rwd", 4, 3.5, 7.5, 300.0, 4000.0, 3.5618101265822784,
               {{3.5618101265822784, 300.0}, {4.3, 300.0}, {4.9, 300.0}, {6.5, 2500.0}},
               {{3.5618101265822784, 300.0}, {4.5697, 300.0}, {6.5, 2500.0}}),
    debye_case("5 Brg", 5, 3.9, 8.4, 300.0, 4000.0, 3.9826826945965248,
               {{3.9826826945965248, 300.0}, {4.3, 300.0}, {4.8, 300.0}, {7.0, 3000.0}},
               {{3.9826826945965248, 300.0}, {4.5446, 300.0}, {7.0, 3000.0}}),
    debye_case("6 PPv", 6, 4.0, 35.0, 300.0, 4000.0, 4.0593408815204208,
               {{4.0593408815204208, 300.0}, {5.0, 300.0}, {5.6, 300.0}, {34.72134444091779, 2629.8994293511628}},
               {{4.0593408815204208, 300.0}, {5.2845, 300.0}, {35.0, 1912.5}, {34.72134444091779, 2629.8994293511628}}),
    ice_case("7 Ice Ih", 7, 0.92, 0.96, 18.01528 / 19.56, true),
    ice_case("8 Ice Dummy", 8, 1.27, 1.40, 18.01528 / 14.17, true),
    ice_case("9 Ice VI", 9, 1.27, 1.50, 18.01528 / 14.17, false),
    ice_case("10 Ice VII", 10, 1.45, 2.50, 18.01528 / 12.49, false),
    ice_case("11 Ice X", 11, 1.8, 4.5, 18.01528 / 10.18, true),
};

// spec names seed the random points, so each phase gets its own name (owned by the caller's string).
std::string case_name(const phase_case& c) { return std::string("eos_dTdm ") + c.name; }
auto forward_at(const phase_case& c) {
    return [ph = c.phase](auto m, auto r, auto rho, auto T) { return eos_dTdm(m, r, rho, T, ph); };
}
auto adjoint_at(const phase_case& c) {
    return [ph = c.phase](aad::ad<double>& m, aad::ad<double>& r, aad::ad<double>& rho, aad::ad<double>& T,
                          aad::ad<double>& y) { eos_dTdm_adj(m, r, rho, T, ph, y); };
}
aad::verify::spec<4> make_spec(const phase_case& c, const std::string& name) {
    return aad::verify::spec<4>{name.c_str(), {{1e20, 1e21}, {1.5, 3.0}, {c.rho_lo, c.rho_hi}, {c.T_lo, c.T_hi}}, c.v1,
                                c.v23};
}

}  // namespace

TEST_CASE("V1 finite difference: eos_dTdm") {
    for (const auto& c : cases) {
        const std::string name = case_name(c);
        ::aad::verify::v1(make_spec(c, name), forward_at(c), adjoint_at(c));
    }
}
TEST_CASE("V2 dot-product: eos_dTdm") {
    for (const auto& c : cases) {
        const std::string name = case_name(c);
        ::aad::verify::v2(make_spec(c, name), forward_at(c), adjoint_at(c));
    }
}
TEST_CASE("V3 contract: eos_dTdm") {
    for (const auto& c : cases) {
        const std::string name = case_name(c);
        ::aad::verify::v3(make_spec(c, name), forward_at(c), adjoint_at(c));
    }
}
