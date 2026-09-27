// tests/adjoint/test_eos_dP_fd.cpp — V1/V2/V3 for eos_dP_fd (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierC/eos_dP_fd.hpp"
#include "src/adjoint/eos_dP_fd_adj.hpp"

// eos_dP_fd(rho, T, P, phase, wrt): rho, T, P differentiated; phase and wrt are R7 and fixed per spec, one spec per
// (phase 0-6, wrt 0/1). rho, T domains as in test_eos_press.cpp (physical ranges of each phase); P in [0, 400] GPa
// (a nonzero span: the V1 step is scaled by the domain magnitude).
// Value-decided branches: b1 (second pass at h_opt: round < trunc, both > 0) and b2 (accept r_opt); arms are named
// A = !b1, B = b1 && !b2, C = b1 && b2. V1 points: one per arm that keeps its arm at every sample of x_i + k·h_i/20,
// |k| <= 200 (±10h_i), for each component i. Arm B (every spec) and arm C for wrt = T (every phase) and for
// wrt = rho in phases 0 and 6 have no such point: there trunc is rounding noise and b1/b2 flip within 0.05h, so
// those arms are pinned by V2/V3 points only (they may sit on a flip). Arm A does not occur for wrt = rho in phases
// 2-4 (b1 && b2 at every sampled point). V2/V3 points per spec, besides the arm points: P = 0 (MAGRATHEA's
// P_rho / P_T use), P = eos_press(rho, T) (every residual near 0), and P = eos_press(x + h) with the forward's step h
// (fp1 == 0 exactly: the abs kink of e3).
namespace {

using pts = std::vector<std::array<double, 3>>;

aad::verify::spec<3> make(const char* name, double rlo, double rhi, double tlo, double thi, int phase, int wrt,
                          double rho, double T, pts v1, pts v23) {
    const double P_fp1_zero = (wrt == 0) ? eos_press(rho + 1E-4, T, phase) : eos_press(rho, T + 1E-2, phase);
    v23.push_back({rho, T, 0.0});
    v23.push_back({rho, T, eos_press(rho, T, phase)});
    v23.push_back({rho, T, P_fp1_zero});
    return {name, {{rlo, rhi}, {tlo, thi}, {0.0, 400.0}}, v1, v23};
}

const aad::verify::spec<3> specs[7][2] = {
    {make("eos_dP_fd phase 0 wrt rho", 8.5, 14.0, 300.0, 6000.0, 0, 0, 11.0, 2500.0,
          {{8.996, 3834.0, 390.0}},                                   // A
          {{13.073, 1587.0, 304.0}, {9.790, 4936.0, 84.0}}),          // B, C
     make("eos_dP_fd phase 0 wrt T", 8.5, 14.0, 300.0, 6000.0, 0, 1, 11.0, 2500.0,
          {{12.220, 477.0, 126.0}},                                   // A
          {{9.179, 5752.0, 61.0}, {12.310, 2031.0, 207.0}})},         // B, C
    {make("eos_dP_fd phase 1 wrt rho", 7.0, 12.5, 1811.0, 8000.0, 1, 0, 10.0, 4000.0,
          {{7.298, 7211.0, 385.0}, {7.028, 3062.0, 56.0}},            // A, C
          {{11.558, 2472.0, 117.0}}),                                 // B
     make("eos_dP_fd phase 1 wrt T", 7.0, 12.5, 1811.0, 8000.0, 1, 1, 10.0, 4000.0,
          {{7.419, 5831.0, 72.0}},                                    // A
          {{12.395, 5267.0, 271.0}, {8.913, 6278.0, 74.0}})},         // B, C
    {make("eos_dP_fd phase 2 wrt rho", 3.2, 4.2, 300.0, 2500.0, 2, 0, 3.7, 1500.0,
          {{3.395, 515.0, 36.0}},                                     // C
          {}),
     make("eos_dP_fd phase 2 wrt T", 3.2, 4.2, 300.0, 2500.0, 2, 1, 3.7, 1500.0,
          {{3.222, 2061.0, 379.0}},                                   // A
          {{3.832, 587.0, 32.0}, {3.233, 444.0, 1.0}})},              // B, C
    {make("eos_dP_fd phase 3 wrt rho", 3.4, 4.4, 300.0, 2500.0, 3, 0, 3.9, 1500.0,
          {{4.302, 305.0, 49.0}},                                     // C
          {{4.360, 1401.0, 146.0}}),                                  // B
     make("eos_dP_fd phase 3 wrt T", 3.4, 4.4, 300.0, 2500.0, 3, 1, 3.9, 1500.0,
          {{3.766, 2051.0, 179.0}},                                   // A
          {{4.081, 571.0, 38.0}, {3.497, 1093.0, 6.0}})},             // B, C
    {make("eos_dP_fd phase 4 wrt rho", 3.5, 4.4, 300.0, 2500.0, 4, 0, 4.0, 1500.0,
          {{4.033, 349.0, 40.0}},                                     // C
          {{4.390, 373.0, 370.0}}),                                   // B
     make("eos_dP_fd phase 4 wrt T", 3.5, 4.4, 300.0, 2500.0, 4, 1, 4.0, 1500.0,
          {{3.607, 1287.0, 302.0}},                                   // A
          {{4.039, 2264.0, 39.0}, {3.602, 347.0, 4.0}})},             // B, C
    {make("eos_dP_fd phase 5 wrt rho", 4.0, 6.5, 300.0, 5000.0, 5, 0, 5.5, 1000.0,
          {{4.523, 520.0, 304.0}, {4.230, 2908.0, 47.0}},             // A, C
          {{4.899, 1383.0, 255.0}}),                                  // B
     make("eos_dP_fd phase 5 wrt T", 4.0, 6.5, 300.0, 5000.0, 5, 1, 5.5, 1000.0,
          {{4.472, 1656.0, 366.0}},                                   // A
          {{6.172, 3887.0, 276.0}, {6.466, 3460.0, 317.0}})},         // B, C
    {make("eos_dP_fd phase 6 wrt rho", 4.8, 7.0, 300.0, 5000.0, 6, 0, 6.0, 2000.0,
          {{6.503, 1547.0, 14.0}},                                    // A
          {{5.696, 3161.0, 226.0}, {4.927, 4732.0, 103.0}}),          // B, C
     make("eos_dP_fd phase 6 wrt T", 4.8, 7.0, 300.0, 5000.0, 6, 1, 6.0, 2000.0,
          {{4.963, 1176.0, 100.0}},                                   // A
          {{6.815, 396.0, 279.0}, {5.864, 2433.0, 188.0}})},          // B, C
};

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

template <int PH, int W>
void run_v1() { ::aad::verify::v1(specs[PH][W], forward<PH, W>(), adjoint<PH, W>()); }
template <int PH, int W>
void run_v2() { ::aad::verify::v2(specs[PH][W], forward<PH, W>(), adjoint<PH, W>()); }
template <int PH, int W>
void run_v3() { ::aad::verify::v3(specs[PH][W], forward<PH, W>(), adjoint<PH, W>()); }

}  // namespace

#define AAD_EOS_DP_FD_ALL(RUN)                                                                                    \
    RUN<0, 0>(); RUN<0, 1>(); RUN<1, 0>(); RUN<1, 1>(); RUN<2, 0>(); RUN<2, 1>(); RUN<3, 0>(); RUN<3, 1>();      \
    RUN<4, 0>(); RUN<4, 1>(); RUN<5, 0>(); RUN<5, 1>(); RUN<6, 0>(); RUN<6, 1>();

TEST_CASE("V1 finite difference: eos_dP_fd") { AAD_EOS_DP_FD_ALL(run_v1) }
TEST_CASE("V2 dot-product: eos_dP_fd") { AAD_EOS_DP_FD_ALL(run_v2) }
TEST_CASE("V3 contract: eos_dP_fd") { AAD_EOS_DP_FD_ALL(run_v3) }
