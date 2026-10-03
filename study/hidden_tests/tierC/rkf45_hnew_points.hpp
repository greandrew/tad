// study/hidden_tests/tierC/rkf45_hnew_points.hpp — hidden-test specs for rkf45_hnew.
// Slots: h (1e24 g), y (1e8 cm, 1e10 microbar, 1e3 K), err (1e-4 cm, 1e-2 microbar, 1e-9 K) | h_new (1e24 g);
// eps_rel is an R7 constant of the instantiation (double). Spec "exact" is unscaled: eps_rel = 0.5 and
// y = (64, 128, 256) make D_i = 0.5|y_i| + 1e-15 exactly 32, 64, 128, so err = r·D puts the ratio exactly
// on 1.1 or 0.5 (power-of-two scaling is exact).
#pragma once
#include "hidden_common.hpp"
#include "src/forward/tierC/rkf45_hnew.hpp"

namespace hidden {
template <double EPS, bool SCALED>
struct rkf45_hnew_call {
    static constexpr std::size_t NI = 7;
    static constexpr std::array<double, 8> sc = SCALED ? std::array<double, 8>{1e24, 1e8, 1e10, 1e3, 1e-4, 1e-2, 1e-9, 1e24}
                                                       : std::array<double, 8>{1, 1, 1, 1, 1, 1, 1, 1};
    template <class A>
    static void call(std::array<A, 7>& in, std::array<A, 1>& out) {
        A y[3] = {in[1], in[2], in[3]}, e[3] = {in[4], in[5], in[6]};
        if constexpr (is_ad<A>) rkf45_hnew_adj(in[0], y, e, EPS, out[0]);
        else out[0] = rkf45_hnew(in[0], y, e, A(EPS));
        for (int i = 0; i < 3; ++i) { in[1 + i] = y[i]; in[4 + i] = e[i]; }
    }
};
template <double EPS, bool SCALED>
using rkf45_hnew_pack = scalar_pack<rkf45_hnew_call<EPS, SCALED>>;

inline const auto rkf45_hnew_default = in_slots(aad::verify::spec<7>{
    "hidden:rkf45_hnew",
    {{1e22, 1e24}, {1e8, 6e8}, {1e10, 4e12}, {300, 3000}, {-1e-4, 1e-4}, {-2, 2}, {-2e-9, 2e-9}},
    {   // V1: every branch and limit, clear of the thresholds, the limits and the max ties
        {1e23, 3e8, 2e12, 1600, 1.2e-3, 0.2, 1e-10},      // r = 4 (radius): decrease, 0.9 r^-1/5
        {1e23, 3e8, 2e12, 1600, 1e-5, 3e3, 1e-10},        // r = 1500 (P): decrease, 19 % short of the 0.2 limit (r = 1845)
        {1e23, 3e8, 2e12, 1600, 1e-5, 2e4, 1e-10},        // r = 1e4: decrease limited to 0.2
        {1e23, 3e8, 2e12, 1600, 3e-5, 0.4, 1e-10},        // r = 0.2 (P): increase, 0.9 r^-1/6
        {1e23, 3e8, 2e12, 1600, 1e-9, 2e-5, 1e-15},       // r = 1e-5: increase limited to 5
        {1e23, 3e8, 2e12, 1600, 1e-5, 1.6, 1e-10},        // r = 0.8: no change
    },
    {   // V2/V3: the thresholds approached, the limits, a near tie of the maximum
        {1e23, 3e8, 2e12, 1600, 1e-5, 2.2000000044, 1e-10},   // r just above 1.1
        {1e23, 3e8, 2e12, 1600, 1e-5, 0.99999999, 1e-10},     // r just below 0.5
        {1e23, 3e8, 2e12, 1600, 3e-4 * 0.6, 2 * 0.6, 1.6e-9 * 0.6},   // the three ratios nearly tied at 0.6
        {1e23, 3e8, 2e12, 1600, 0, 0, 0},                     // zero error: r = DBL_MIN, limited to 5
    },
}, rkf45_hnew_call<1e-12, true>::sc);
inline const aad::verify::spec<7> rkf45_hnew_exact{
    "hidden:rkf45_hnew/exact",
    {{1, 2}, {64, 64.5}, {128, 129}, {256, 258}, {-40, 40}, {-80, 80}, {-160, 160}},
    {{1.5, 64, 128, 256, 8, 20, 100}, {1.5, 64, 128, 256, 10, 16, 20}},   // ratios (0.25, 0.31, 0.78), (0.31, 0.25, 0.16): no ties
    {{1.5, 64, 128, 256, 1.1 * 32, 16, 32},              // r = 1.1 exactly (no change: the test is r > 1.1)
     {1.5, 64, 128, 256, 8, -0.5 * 64, 32},              // r = 0.5 exactly (no change: the test is r < 0.5)
     {1.5, 64, 128, 256, -0.5 * 32, 8, 0.25 * 128},      // r = 0.5 in slot 0, 0.25 elsewhere
     {1.5, 64, 128, 256, 1.1 * 32, 1.1 * 64, 1.1 * 128}}, // r = 1.1 tied in all three
};
}  // namespace hidden
