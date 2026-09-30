// tests/adjoint/test_eos_dP.cpp — V1/V2/V3 for eos_dP (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierC/eos_dP.hpp"
#include "src/adjoint/eos_dP_adj.hpp"

// eos_dP(rho, T, phase, wrt): rho (g/cm^3) and T (K) differentiated; phase and wrt are R7 control integers, so they
// are not driver arguments: each case fixes both in the wrapper lambdas below (phase ids 0-11, wrt 0 and 1; an
// unknown id gives NaN, which V3 cannot compare, so it is not tested). The eqn / debye / electronic branches are
// decided by the phase alone and the wrt branch by wrt, so within one case they are not kinks. For the ice phases
// (7-11) wrt = 1 is identically 0 (checks that the arm pushes nothing), wrt = 0 the cold curve alone.
// Domains for phases 0-6 and their hand points are those of test_eos_press.cpp: the only value-dependent switches
// are debye3's regions at y = Theta/T and y0 = Theta/T0 equal to 4 (and its exp-sum count flips), where D3 is
// continuous to double rounding; V1 hand points keep y0 on each side of 4 with a margin >> 10h in rho, V2/V3 add a
// point near the y0 = 4 crossing at T = T0 = 300 K and, for PPv, one near y = 4 at high rho. Also in both lists: the
// reference state (rho0, T0), where Eth = Eth0 and the thermal terms cancel. Ice domains run from about the
// zero-pressure density rho0 = mmol / V0 (hand point) up to beyond the golden rows of
// tests/primal/test_eos_dP_water.cpp (a second hand point is one of those rows).
namespace {

struct phase_case {
    const char* name;
    int phase;
    int wrt;
    double rho_lo, rho_hi, T_lo, T_hi;
    std::vector<std::array<double, 2>> v1;
    std::vector<std::array<double, 2>> v23;
};

const phase_case cases[] = {
    {"eos_dP 0 Fe hcp drho", 0, 0, 8.0, 23.0, 300.0, 4000.0,
     {{8.43, 300.0}, {12.0, 1500.0}, {21.0, 300.0}, {23.0, 300.0}},
     {{8.43, 300.0}, {12.0, 1500.0}, {22.39, 300.0}, {23.0, 306.25}}},
    {"eos_dP 0 Fe hcp dT", 0, 1, 8.0, 23.0, 300.0, 4000.0,
     {{8.43, 300.0}, {12.0, 1500.0}, {21.0, 300.0}, {23.0, 300.0}},
     {{8.43, 300.0}, {12.0, 1500.0}, {22.39, 300.0}, {23.0, 306.25}}},
    {"eos_dP 1 Fe liquid drho", 1, 0, 7.0, 22.0, 300.0, 5000.0,
     {{7.0183486238532113, 1811.0}, {12.0, 300.0}, {21.349932416960669, 3200.0}},
     {{7.0183486238532113, 1811.0}, {12.0, 300.0}, {21.349932416960669, 3200.0}}},
    {"eos_dP 1 Fe liquid dT", 1, 1, 7.0, 22.0, 300.0, 5000.0,
     {{7.0183486238532113, 1811.0}, {12.0, 300.0}, {21.349932416960669, 3200.0}},
     {{7.0183486238532113, 1811.0}, {12.0, 300.0}, {21.349932416960669, 3200.0}}},
    {"eos_dP 2 Fo drho", 2, 0, 3.2, 6.8, 300.0, 4000.0,
     {{3.2216968170368672, 300.0}, {4.2, 300.0}, {4.5, 300.0}, {6.0, 2000.0}},
     {{3.2216968170368672, 300.0}, {4.360, 300.0}, {6.0, 2000.0}}},
    {"eos_dP 2 Fo dT", 2, 1, 3.2, 6.8, 300.0, 4000.0,
     {{3.2216968170368672, 300.0}, {4.2, 300.0}, {4.5, 300.0}, {6.0, 2000.0}},
     {{3.2216968170368672, 300.0}, {4.360, 300.0}, {6.0, 2000.0}}},
    {"eos_dP 3 Wds drho", 3, 0, 3.4, 7.3, 300.0, 4000.0,
     {{3.4704366058214107, 300.0}, {4.5, 300.0}, {4.9, 300.0}, {6.5, 2500.0}},
     {{3.4704366058214107, 300.0}, {4.6908, 300.0}, {6.5, 2500.0}}},
    {"eos_dP 3 Wds dT", 3, 1, 3.4, 7.3, 300.0, 4000.0,
     {{3.4704366058214107, 300.0}, {4.5, 300.0}, {4.9, 300.0}, {6.5, 2500.0}},
     {{3.4704366058214107, 300.0}, {4.6908, 300.0}, {6.5, 2500.0}}},
    {"eos_dP 4 Rwd drho", 4, 0, 3.5, 7.5, 300.0, 4000.0,
     {{3.5618101265822784, 300.0}, {4.3, 300.0}, {4.9, 300.0}, {6.5, 2500.0}},
     {{3.5618101265822784, 300.0}, {4.5697, 300.0}, {6.5, 2500.0}}},
    {"eos_dP 4 Rwd dT", 4, 1, 3.5, 7.5, 300.0, 4000.0,
     {{3.5618101265822784, 300.0}, {4.3, 300.0}, {4.9, 300.0}, {6.5, 2500.0}},
     {{3.5618101265822784, 300.0}, {4.5697, 300.0}, {6.5, 2500.0}}},
    {"eos_dP 5 Brg drho", 5, 0, 3.9, 8.4, 300.0, 4000.0,
     {{3.9826826945965248, 300.0}, {4.3, 300.0}, {4.8, 300.0}, {7.0, 3000.0}},
     {{3.9826826945965248, 300.0}, {4.5446, 300.0}, {7.0, 3000.0}}},
    {"eos_dP 5 Brg dT", 5, 1, 3.9, 8.4, 300.0, 4000.0,
     {{3.9826826945965248, 300.0}, {4.3, 300.0}, {4.8, 300.0}, {7.0, 3000.0}},
     {{3.9826826945965248, 300.0}, {4.5446, 300.0}, {7.0, 3000.0}}},
    {"eos_dP 6 PPv drho", 6, 0, 4.0, 35.0, 300.0, 4000.0,
     {{4.0593408815204208, 300.0}, {5.0, 300.0}, {5.6, 300.0}, {34.72134444091779, 2629.8994293511628}},
     {{4.0593408815204208, 300.0}, {5.2845, 300.0}, {35.0, 1912.5}, {34.72134444091779, 2629.8994293511628}}},
    {"eos_dP 6 PPv dT", 6, 1, 4.0, 35.0, 300.0, 4000.0,
     {{4.0593408815204208, 300.0}, {5.0, 300.0}, {5.6, 300.0}, {34.72134444091779, 2629.8994293511628}},
     {{4.0593408815204208, 300.0}, {5.2845, 300.0}, {35.0, 1912.5}, {34.72134444091779, 2629.8994293511628}}},
    {"eos_dP 7 Ice Ih drho", 7, 0, 0.9, 1.3, 200.0, 800.0,
     {{0.92103, 218.0}, {0.94032743675286912, 218.0}},
     {{0.92103, 218.0}, {0.94032743675286912, 218.0}}},
    {"eos_dP 7 Ice Ih dT", 7, 1, 0.9, 1.3, 200.0, 800.0,
     {{0.92103, 218.0}, {0.94032743675286912, 218.0}},
     {{0.92103, 218.0}, {0.94032743675286912, 218.0}}},
    {"eos_dP 8 Ice Dummy drho", 8, 0, 1.25, 2.0, 200.0, 800.0,
     {{1.27137, 218.0}, {1.3252916331759206, 218.0}},
     {{1.27137, 218.0}, {1.3252916331759206, 218.0}}},
    {"eos_dP 8 Ice Dummy dT", 8, 1, 1.25, 2.0, 200.0, 800.0,
     {{1.27137, 218.0}, {1.3252916331759206, 218.0}},
     {{1.27137, 218.0}, {1.3252916331759206, 218.0}}},
    {"eos_dP 9 Ice VI drho", 9, 0, 1.25, 2.0, 200.0, 800.0,
     {{1.27137, 300.0}, {1.428139974918307, 231.07949016547664}},
     {{1.27137, 300.0}, {1.428139974918307, 231.07949016547664}}},
    {"eos_dP 9 Ice VI dT", 9, 1, 1.25, 2.0, 200.0, 800.0,
     {{1.27137, 300.0}, {1.428139974918307, 231.07949016547664}},
     {{1.27137, 300.0}, {1.428139974918307, 231.07949016547664}}},
    {"eos_dP 10 Ice VII drho", 10, 0, 1.4, 3.0, 200.0, 800.0,
     {{1.44238, 300.0}, {2.2421502024193618, 393.30367928979871}},
     {{1.44238, 300.0}, {2.2421502024193618, 393.30367928979871}}},
    {"eos_dP 10 Ice VII dT", 10, 1, 1.4, 3.0, 200.0, 800.0,
     {{1.44238, 300.0}, {2.2421502024193618, 393.30367928979871}},
     {{1.44238, 300.0}, {2.2421502024193618, 393.30367928979871}}},
    {"eos_dP 11 Ice X drho", 11, 0, 1.7, 4.0, 200.0, 800.0,
     {{1.76967, 300.0}, {3.5, 600.0}},
     {{1.76967, 300.0}, {3.5, 600.0}}},
    {"eos_dP 11 Ice X dT", 11, 1, 1.7, 4.0, 200.0, 800.0,
     {{1.76967, 300.0}, {3.5, 600.0}},
     {{1.76967, 300.0}, {3.5, 600.0}}},
};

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
