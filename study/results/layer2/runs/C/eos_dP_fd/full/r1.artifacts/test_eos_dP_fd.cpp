// tests/adjoint/test_eos_dP_fd.cpp — V1/V2/V3 for eos_dP_fd (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierC/eos_dP_fd.hpp"
#include "src/adjoint/eos_dP_fd_adj.hpp"

// eos_dP_fd(rho, T, P, phase, wrt): rho, T, P differentiated; phase and wrt are R7 and fixed per spec, one spec per
// (phase 0-6, wrt 0/1), so both arms of the recorded b1 (wrt == 0) and every eos_press cold-curve / thermal arm run.
// Domains: rho, T as in test_eos_press.cpp (physical densities around each phase's reference density, T >= 300 K,
// T >= T0 = 1811 K for Fe liquid); P in [0, 100] GPa (the subtracted target pressure).
// Kink |f| (e3, e5, f3, f5) at P = P_EOS(x +- h): hand-chosen V1 (and V2/V3) points per phase at one (rho, T) with
// P_EOS = 26..65 GPa (phase 0 (10, 2000) 61.8; 1 (9, 3000) 51.5; 2 (3.7, 1000) 25.9; 3 (3.9, 1000) 27.8;
// 4 (4, 1000) 30.4; 5 (4.8, 1000) 55.5; 6 (4.9, 1000) 64.9 GPa), with P = 0 (every f > 0) and P = 100 (every f < 0),
// >= 25 GPa from the crossing against 10 h_P = 6e-3 GPa.
// Noise-decided kinks: branches b2 (second pass) and b3 (keep it), and the tie of max(|r5/h|, |r3/h|) in dy (dy feeds
// round -> h_opt -> r_opt, so its arm reaches the derivative only under b2). All three are decided on GSL's
// rounding/truncation estimates, which at these steps move with rounding noise (|r5| and |r3| differ by O(h^2)), so no
// point can be placed >= 10h from their flips. Under b2, ||r5| - |r3|| = |r5 - r3| = trunc*h > round*h, so the max's
// arm is set by the truncation term and flips only together with b2. V2/V3 points on each arm, found by evaluating the
// forward's predicates on a 25x25x{0,30,100} grid of each domain (100x100x{0,30,100} for the max at wrt = rho): b2
// false, b2 true/b3 true, b2 true/b3 false, and under b2 |r5| >= |r3| (max takes its first argument) and |r3| > |r5|
// (second argument), per (phase, wrt) where the grid has one (wrt = rho, phases 2-4: b2 true on the whole grid; phases
// 2-3 also b3 true throughout; wrt = rho, phases 1-4: |r3| wins at every b2 point, phase 6: |r5| at every b2 point).
namespace {

template <int PH, int W>
auto forward() {
    return [](auto rho, auto T, auto P) { return eos_dP_fd(rho, T, P, PH, W); };
}
template <int PH, int W>
auto adjoint() {
    return [](aad::ad<double>& rho, aad::ad<double>& T, aad::ad<double>& P, aad::ad<double>& y) {
        eos_dP_fd_adj(rho, T, P, PH, W, y);
    };
}

using pts = std::vector<std::array<double, 3>>;

// max arm under b2 per spec (V2/V3 points): |r5| first argument, |r3| second argument.
const aad::verify::spec<3> s00{"eos_dP_fd phase 0 wrt rho", {{8.5, 14.0}, {300.0, 6000.0}, {0.0, 100.0}},
    pts{{10.0, 2000.0, 0.0}, {10.0, 2000.0, 100.0}},
    pts{{10.0, 2000.0, 0.0}, {10.0, 2000.0, 100.0},
        {10.333333333333334, 537.5, 0.0}, {8.5, 300.0, 0.0} /* |r3| */, {8.5, 537.5, 100.0},
        {12.0, 875.75757575757575, 100.0} /* |r5| */}};
const aad::verify::spec<3> s01{"eos_dP_fd phase 0 wrt T", {{8.5, 14.0}, {300.0, 6000.0}, {0.0, 100.0}},
    pts{{10.0, 2000.0, 0.0}, {10.0, 2000.0, 100.0}},
    pts{{10.0, 2000.0, 0.0}, {10.0, 2000.0, 100.0},
        {8.5, 300.0, 30.0}, {8.9583333333333339, 2675.0, 30.0} /* |r3| */, {8.5, 300.0, 0.0} /* |r5| */}};
const aad::verify::spec<3> s10{"eos_dP_fd phase 1 wrt rho", {{7.0, 12.5}, {1811.0, 8000.0}, {0.0, 100.0}},
    pts{{9.0, 3000.0, 0.0}, {9.0, 3000.0, 100.0}},
    pts{{9.0, 3000.0, 0.0}, {9.0, 3000.0, 100.0},
        {9.75, 2068.875, 0.0}, {7.0, 1811.0, 0.0} /* |r3| */, {7.6875, 2842.5, 30.0}}};
const aad::verify::spec<3> s11{"eos_dP_fd phase 1 wrt T", {{7.0, 12.5}, {1811.0, 8000.0}, {0.0, 100.0}},
    pts{{9.0, 3000.0, 0.0}, {9.0, 3000.0, 100.0}},
    pts{{9.0, 3000.0, 0.0}, {9.0, 3000.0, 100.0},
        {7.0, 1811.0, 0.0}, {9.2916666666666661, 6194.875, 100.0} /* |r3| */, {7.229166666666667, 5937.0, 30.0},
        {9.2916666666666661, 7742.125, 100.0} /* |r5| */}};
const aad::verify::spec<3> s20{"eos_dP_fd phase 2 wrt rho", {{3.2, 4.2}, {300.0, 2500.0}, {0.0, 100.0}},
    pts{{3.7, 1000.0, 0.0}, {3.7, 1000.0, 100.0}},
    pts{{3.7, 1000.0, 0.0}, {3.7, 1000.0, 100.0},
        {3.2000000000000002, 300.0, 0.0} /* |r3| */}};
const aad::verify::spec<3> s21{"eos_dP_fd phase 2 wrt T", {{3.2, 4.2}, {300.0, 2500.0}, {0.0, 100.0}},
    pts{{3.7, 1000.0, 0.0}, {3.7, 1000.0, 100.0}},
    pts{{3.7, 1000.0, 0.0}, {3.7, 1000.0, 100.0},
        {3.2000000000000002, 300.0, 30.0}, {3.2000000000000002, 300.0, 0.0} /* |r5| */,
        {3.7416666666666667, 1308.3333333333335, 30.0}, {3.7000000000000002, 2133.333333333333, 30.0} /* |r3| */}};
const aad::verify::spec<3> s30{"eos_dP_fd phase 3 wrt rho", {{3.4, 4.4}, {300.0, 2500.0}, {0.0, 100.0}},
    pts{{3.9, 1000.0, 0.0}, {3.9, 1000.0, 100.0}},
    pts{{3.9, 1000.0, 0.0}, {3.9, 1000.0, 100.0},
        {3.3999999999999999, 300.0, 0.0} /* |r3| */}};
const aad::verify::spec<3> s31{"eos_dP_fd phase 3 wrt T", {{3.4, 4.4}, {300.0, 2500.0}, {0.0, 100.0}},
    pts{{3.9, 1000.0, 0.0}, {3.9, 1000.0, 100.0}},
    pts{{3.9, 1000.0, 0.0}, {3.9, 1000.0, 100.0},
        {3.3999999999999999, 300.0, 30.0}, {3.3999999999999999, 300.0, 0.0} /* |r5| */,
        {3.3999999999999999, 1033.3333333333335, 0.0}, {3.8166666666666669, 2316.666666666667, 30.0} /* |r3| */}};
const aad::verify::spec<3> s40{"eos_dP_fd phase 4 wrt rho", {{3.5, 4.4}, {300.0, 2500.0}, {0.0, 100.0}},
    pts{{4.0, 1000.0, 0.0}, {4.0, 1000.0, 100.0}},
    pts{{4.0, 1000.0, 0.0}, {4.0, 1000.0, 100.0},
        {3.5, 300.0, 0.0} /* |r3| */, {4.1750000000000007, 1125.0, 30.0}}};
const aad::verify::spec<3> s41{"eos_dP_fd phase 4 wrt T", {{3.5, 4.4}, {300.0, 2500.0}, {0.0, 100.0}},
    pts{{4.0, 1000.0, 0.0}, {4.0, 1000.0, 100.0}},
    pts{{4.0, 1000.0, 0.0}, {4.0, 1000.0, 100.0},
        {3.5, 300.0, 30.0}, {3.5, 300.0, 0.0} /* |r5| */, {3.875, 2225.0, 30.0} /* |r3| */}};
const aad::verify::spec<3> s50{"eos_dP_fd phase 5 wrt rho", {{4.0, 6.5}, {300.0, 5000.0}, {0.0, 100.0}},
    pts{{4.8, 1000.0, 0.0}, {4.8, 1000.0, 100.0}},
    pts{{4.8, 1000.0, 0.0}, {4.8, 1000.0, 100.0},
        {4.0, 495.83333333333337, 100.0}, {4.0, 300.0, 0.0} /* |r3| */, {4.0, 495.83333333333337, 0.0},
        {4.0, 887.5, 0.0} /* |r5| */}};
const aad::verify::spec<3> s51{"eos_dP_fd phase 5 wrt T", {{4.0, 6.5}, {300.0, 5000.0}, {0.0, 100.0}},
    pts{{4.8, 1000.0, 0.0}, {4.8, 1000.0, 100.0}},
    pts{{4.8, 1000.0, 0.0}, {4.8, 1000.0, 100.0},
        {4.0, 300.0, 0.0}, {4.104166666666667, 300.0, 0.0} /* |r5| */, {4.104166666666667, 5000.0, 30.0},
        {4.3125, 3237.5, 30.0} /* |r3| */}};
const aad::verify::spec<3> s60{"eos_dP_fd phase 6 wrt rho", {{4.8, 7.0}, {300.0, 5000.0}, {0.0, 100.0}},
    pts{{4.9, 1000.0, 0.0}, {4.9, 1000.0, 100.0}},
    pts{{4.9, 1000.0, 0.0}, {4.9, 1000.0, 100.0},
        {5.5333333333333332, 300.0, 0.0}, {4.7999999999999998, 300.0, 0.0} /* |r5| */,
        {4.7999999999999998, 4216.6666666666661, 100.0}}};
const aad::verify::spec<3> s61{"eos_dP_fd phase 6 wrt T", {{4.8, 7.0}, {300.0, 5000.0}, {0.0, 100.0}},
    pts{{4.9, 1000.0, 0.0}, {4.9, 1000.0, 100.0}},
    pts{{4.9, 1000.0, 0.0}, {4.9, 1000.0, 100.0},
        {4.7999999999999998, 300.0, 0.0}, {4.8916666666666666, 4804.166666666667, 100.0} /* |r3| */,
        {4.9833333333333334, 4412.5, 100.0} /* |r5| */}};

}  // namespace

#define EOS_DP_FD_ALL(DRIVER)                                        \
    ::aad::verify::DRIVER(s00, forward<0, 0>(), adjoint<0, 0>());    \
    ::aad::verify::DRIVER(s01, forward<0, 1>(), adjoint<0, 1>());    \
    ::aad::verify::DRIVER(s10, forward<1, 0>(), adjoint<1, 0>());    \
    ::aad::verify::DRIVER(s11, forward<1, 1>(), adjoint<1, 1>());    \
    ::aad::verify::DRIVER(s20, forward<2, 0>(), adjoint<2, 0>());    \
    ::aad::verify::DRIVER(s21, forward<2, 1>(), adjoint<2, 1>());    \
    ::aad::verify::DRIVER(s30, forward<3, 0>(), adjoint<3, 0>());    \
    ::aad::verify::DRIVER(s31, forward<3, 1>(), adjoint<3, 1>());    \
    ::aad::verify::DRIVER(s40, forward<4, 0>(), adjoint<4, 0>());    \
    ::aad::verify::DRIVER(s41, forward<4, 1>(), adjoint<4, 1>());    \
    ::aad::verify::DRIVER(s50, forward<5, 0>(), adjoint<5, 0>());    \
    ::aad::verify::DRIVER(s51, forward<5, 1>(), adjoint<5, 1>());    \
    ::aad::verify::DRIVER(s60, forward<6, 0>(), adjoint<6, 0>());    \
    ::aad::verify::DRIVER(s61, forward<6, 1>(), adjoint<6, 1>())

TEST_CASE("V1 finite difference: eos_dP_fd") { EOS_DP_FD_ALL(v1); }
TEST_CASE("V2 dot-product: eos_dP_fd") { EOS_DP_FD_ALL(v2); }
TEST_CASE("V3 contract: eos_dP_fd") { EOS_DP_FD_ALL(v3); }
