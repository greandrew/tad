// tests/adjoint/test_eos_dP_fd.cpp — V1/V2/V3 for eos_dP_fd (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierC/eos_dP_fd.hpp"
#include "src/adjoint/eos_dP_fd_adj.hpp"

// eos_dP_fd(rho, T, P, phase, wrt): rho, T, P differentiated; phase and wrt are R7 and fixed per spec, one spec per
// (phase 0-6, wrt 0/1), so both arms of the recorded wrt branch (b1) run for every phase. rho and T domains are those
// of test_eos_press.cpp (T >= 1811 K for Fe liquid); P in [0, 100] GPa. Each spec keeps its P = 0 point (MAGRATHEA's
// plain partials) and adds hand-chosen points for each outcome of b2 (second pass) and b3 (accept r_opt) the phase
// takes, found by probing the forward: "b2 false", "b2 && !b3", "b2 && b3". b2 and b3 compare rounding / truncation
// estimates, so their flips have no closed form; a point goes into v1_points only if, sampled at 81 offsets over
// +-10h in each argument, it keeps its b2/b3 outcome and the signs of fm1, fp1, fmh, fph, r5 - r3 and the max(|r5|,
// |r3|) select (the abs/max kinks that reach h_opt). No "b2 && !b3" point met that in any spec (b3 flips on rounding
// noise within 10h), nor "b2 && b3" in phases 0 (both wrt), 1 and 6 wrt T, so those sit in v23_points only. Phases
// 2-4 wrt rho never took b2 false in 6000 samples; b2 && !b3 was not seen in phases 2-3 wrt rho.
namespace {

using pts = std::vector<std::array<double, 3>>;

// phase 0, Fe hcp
const aad::verify::spec<3> spec_fe_hcp_0{"eos_dP_fd phase 0 wrt rho", {{8.5, 14.0}, {300.0, 6000.0}, {0.0, 100.0}},
                                         pts{{13.95, 475.0, 11.0}},
                                         pts{{11.0, 2500.0, 0.0}, {13.95, 475.0, 11.0}, {10.47, 2592.0, 0.0},
                                             {12.29, 3485.0, 57.0}}};
const aad::verify::spec<3> spec_fe_hcp_1{"eos_dP_fd phase 0 wrt T", {{8.5, 14.0}, {300.0, 6000.0}, {0.0, 100.0}},
                                         pts{{11.0, 2500.0, 0.0}, {11.38, 1306.0, 0.0}},
                                         pts{{11.0, 2500.0, 0.0}, {11.38, 1306.0, 0.0}, {9.78, 4843.0, 62.0},
                                             {10.06, 1463.0, 53.0}}};
// phase 1, Fe liquid
const aad::verify::spec<3> spec_fe_liq_0{"eos_dP_fd phase 1 wrt rho", {{7.0, 12.5}, {1811.0, 8000.0}, {0.0, 100.0}},
                                         pts{{12.0, 5027.0, 0.0}, {7.22, 5433.0, 0.0}},
                                         pts{{10.0, 4000.0, 0.0}, {12.0, 5027.0, 0.0}, {7.22, 5433.0, 0.0},
                                             {11.43, 5340.0, 99.0}}};
const aad::verify::spec<3> spec_fe_liq_1{"eos_dP_fd phase 1 wrt T", {{7.0, 12.5}, {1811.0, 8000.0}, {0.0, 100.0}},
                                         pts{{10.0, 4000.0, 0.0}, {8.26, 3019.0, 0.0}},
                                         pts{{10.0, 4000.0, 0.0}, {8.26, 3019.0, 0.0}, {9.99, 1985.0, 86.0},
                                             {8.26, 7296.0, 72.0}}};
// phase 2, forsterite
const aad::verify::spec<3> spec_fo_0{"eos_dP_fd phase 2 wrt rho", {{3.2, 4.2}, {300.0, 2500.0}, {0.0, 100.0}},
                                     pts{{3.7, 1500.0, 0.0}, {3.35, 1011.0, 0.0}},
                                     pts{{3.7, 1500.0, 0.0}, {3.35, 1011.0, 0.0}}};
const aad::verify::spec<3> spec_fo_1{"eos_dP_fd phase 2 wrt T", {{3.2, 4.2}, {300.0, 2500.0}, {0.0, 100.0}},
                                     pts{{3.7, 1500.0, 0.0}, {3.22, 371.0, 0.0}},
                                     pts{{3.7, 1500.0, 0.0}, {3.22, 371.0, 0.0}, {4.07, 2392.0, 55.0}}};
// phase 3, wadsleyite
const aad::verify::spec<3> spec_wds_0{"eos_dP_fd phase 3 wrt rho", {{3.4, 4.4}, {300.0, 2500.0}, {0.0, 100.0}},
                                      pts{{3.9, 1500.0, 0.0}, {3.93, 1303.0, 0.0}},
                                      pts{{3.9, 1500.0, 0.0}, {3.93, 1303.0, 0.0}}};
const aad::verify::spec<3> spec_wds_1{"eos_dP_fd phase 3 wrt T", {{3.4, 4.4}, {300.0, 2500.0}, {0.0, 100.0}},
                                      pts{{3.9, 1500.0, 0.0}, {3.48, 352.0, 0.0}},
                                      pts{{3.9, 1500.0, 0.0}, {3.48, 352.0, 0.0}, {3.50, 1406.0, 6.0}}};
// phase 4, ringwoodite
const aad::verify::spec<3> spec_rwd_0{"eos_dP_fd phase 4 wrt rho", {{3.5, 4.4}, {300.0, 2500.0}, {0.0, 100.0}},
                                      pts{{4.0, 1500.0, 0.0}},
                                      pts{{4.0, 1500.0, 0.0}, {4.07, 617.0, 0.0}}};
const aad::verify::spec<3> spec_rwd_1{"eos_dP_fd phase 4 wrt T", {{3.5, 4.4}, {300.0, 2500.0}, {0.0, 100.0}},
                                      pts{{4.0, 1500.0, 0.0}, {3.58, 370.0, 0.0}},
                                      pts{{4.0, 1500.0, 0.0}, {3.58, 370.0, 0.0}, {4.08, 1890.0, 40.0}}};
// phase 5, bridgmanite
const aad::verify::spec<3> spec_brg_0{"eos_dP_fd phase 5 wrt rho", {{4.0, 6.5}, {300.0, 5000.0}, {0.0, 100.0}},
                                      pts{{4.0, 627.0, 80.0}, {4.43, 3663.0, 0.0}},
                                      pts{{5.5, 1000.0, 0.0}, {4.0, 627.0, 80.0}, {4.43, 3663.0, 0.0},
                                          {6.25, 437.0, 85.0}}};
const aad::verify::spec<3> spec_brg_1{"eos_dP_fd phase 5 wrt T", {{4.0, 6.5}, {300.0, 5000.0}, {0.0, 100.0}},
                                      pts{{5.5, 1000.0, 0.0}, {4.16, 368.0, 0.0}},
                                      pts{{5.5, 1000.0, 0.0}, {4.16, 368.0, 0.0}, {4.0, 2083.0, 0.0}}};
// phase 6, post-perovskite
const aad::verify::spec<3> spec_ppv_0{"eos_dP_fd phase 6 wrt rho", {{4.8, 7.0}, {300.0, 5000.0}, {0.0, 100.0}},
                                      pts{{6.81, 1444.0, 0.0}, {4.8, 3820.0, 0.0}},
                                      pts{{6.0, 2000.0, 0.0}, {6.81, 1444.0, 0.0}, {4.8, 3820.0, 0.0},
                                          {5.32, 2402.0, 51.0}}};
const aad::verify::spec<3> spec_ppv_1{"eos_dP_fd phase 6 wrt T", {{4.8, 7.0}, {300.0, 5000.0}, {0.0, 100.0}},
                                      pts{{6.0, 2000.0, 0.0}},
                                      pts{{6.0, 2000.0, 0.0}, {4.93, 1321.0, 70.0}, {5.02, 3470.0, 95.0}}};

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

}  // namespace

#define EOS_DP_FD_ALL(DRIVER)                                                   \
    ::aad::verify::DRIVER(spec_fe_hcp_0, forward<0, 0>(), adjoint<0, 0>());     \
    ::aad::verify::DRIVER(spec_fe_hcp_1, forward<0, 1>(), adjoint<0, 1>());     \
    ::aad::verify::DRIVER(spec_fe_liq_0, forward<1, 0>(), adjoint<1, 0>());     \
    ::aad::verify::DRIVER(spec_fe_liq_1, forward<1, 1>(), adjoint<1, 1>());     \
    ::aad::verify::DRIVER(spec_fo_0, forward<2, 0>(), adjoint<2, 0>());         \
    ::aad::verify::DRIVER(spec_fo_1, forward<2, 1>(), adjoint<2, 1>());         \
    ::aad::verify::DRIVER(spec_wds_0, forward<3, 0>(), adjoint<3, 0>());        \
    ::aad::verify::DRIVER(spec_wds_1, forward<3, 1>(), adjoint<3, 1>());        \
    ::aad::verify::DRIVER(spec_rwd_0, forward<4, 0>(), adjoint<4, 0>());        \
    ::aad::verify::DRIVER(spec_rwd_1, forward<4, 1>(), adjoint<4, 1>());        \
    ::aad::verify::DRIVER(spec_brg_0, forward<5, 0>(), adjoint<5, 0>());        \
    ::aad::verify::DRIVER(spec_brg_1, forward<5, 1>(), adjoint<5, 1>());        \
    ::aad::verify::DRIVER(spec_ppv_0, forward<6, 0>(), adjoint<6, 0>());        \
    ::aad::verify::DRIVER(spec_ppv_1, forward<6, 1>(), adjoint<6, 1>());

TEST_CASE("V1 finite difference: eos_dP_fd") { EOS_DP_FD_ALL(v1) }
TEST_CASE("V2 dot-product: eos_dP_fd") { EOS_DP_FD_ALL(v2) }
TEST_CASE("V3 contract: eos_dP_fd") { EOS_DP_FD_ALL(v3) }
