// tests/adjoint/test_rkf45_hnew.cpp — V1/V2/V3 for rkf45_hnew (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierC/rkf45_hnew.hpp"
#include "src/adjoint/rkf45_hnew_adj.hpp"

#include <array>
#include <cstddef>
#include <tuple>

// rkf45_hnew(h, y[3], err[3], eps_rel): seven differentiated inputs flattened as (h, y0, y1, y2, err0, err1, err2);
// eps_rel is R7 and fixed at a representative relative tolerance 1e-8 (not a test argument).
// D_i = 1e-8 |y_i| + 1e-15, r_i = |err_i| / D_i, rmax = max(DBL_MIN, r0, r1, r2). Arms and kinks:
//   b1: rmax > 1.1 -> max(0.9 rmax^(-1/5), 0.2) h   (select kink at rmax = 4.5^5 = 1845.28125)
//   b2: rmax < 0.5 -> max(min(0.9 rmax^(-1/6), 5), 1) h   (min kink at rmax = 0.18^6 = 3.4012224e-5; the max(., 1)
//       never selects 1 in this arm, since rmax < 0.5 gives 0.9 rmax^(-1/6) > 1.01)
//   else           -> h   (the output jumps at both thresholds: a kink for V1)
//   argmax switches between r0, r1, r2 (max ties), abs kinks at y_i = 0 and err_i = 0.
// Each case's domain keeps every random point in one arm with one dominant ratio, the dominant ratio a factor
// >= 2 above the others and >= 16 % from every threshold (V1 steps move a ratio by ~6e-6 relative, 10h ~ 6e-5):
//   grow   (b2, ri < 5):       r0 in [0.01, 0.3], r1 in [2e-4, 5e-3], r2 in [3.3e-4, 5e-3]
//   shrink (b1, rd > 0.2):     r1 in [2, 500],   r0 in [0.033, 1],   r2 in [0.17, 1]
//   floor  (b1, rd = 0.2):     r2 in [3000, 1e5], r0 in [3.3, 1000], r1 in [0.2, 1000]
//   cap    (b2, ri = 5):       r0 in [1e-6, 1e-5], r1 in [2e-8, 5e-7], r2 in [1.7e-7, 5e-7]
//   keep   (neither):          r0 in [0.58, 1.0], r1 in [0.02, 0.3], r2 in [0.033, 0.3]
// y2 in [1e-7, 2e-7] makes eps_abs = 1e-15 half of D2 (the absolute term matters); y1 < 0 exercises abs.
// Hand-chosen V1 points use y = (1, -100, 1e-7), i.e. D0 = 1.0000001e-8, D1 = 1.000000001e-6, D2 = 2e-15, and sit
// 1-2 % (>= 30h) from the threshold they probe; each is attached to the case whose domain magnitude sets a step
// fine enough for it. V2/V3 points sit on the kinks: rmax = DBL_MIN (all err = 0), y_i = 0, err_i = 0, exact ties
// r0 == r1 and r1 == r2 (equal D_i and |err_i|), and rmax on 1.1, 0.5, 4.5^5, 0.18^6 up to rounding (y = 0, D = 1e-15).

constexpr double k_eps_rel = 1e-8;

// Forward on double / dual<double>: pack the flat arguments into the array parameters, call.
static constexpr auto hnew_flat = [](auto... a) {
    static_assert(sizeof...(a) == 7);
    using S = std::tuple_element_t<0, std::tuple<decltype(a)...>>;
    const std::array<S, 7> all{a...};
    const S y[3] = {all[1], all[2], all[3]};
    const S err[3] = {all[4], all[5], all[6]};
    return rkf45_hnew(all[0], y, err, S(k_eps_rel));
};

// Adjoint: the same packing on ad<double> (struct copies carry .v and .a both ways; test code only).
static constexpr auto hnew_adj_flat = [](auto&... a) {
    static_assert(sizeof...(a) == 8);
    aad::ad<double>* p[] = {&a...};
    aad::ad<double> y[3], err[3];
    for (int i = 0; i < 3; ++i) { y[i] = *p[1 + i]; err[i] = *p[4 + i]; }
    rkf45_hnew_adj(*p[0], y, err, k_eps_rel, *p[7]);
    for (int i = 0; i < 3; ++i) { *p[1 + i] = y[i]; *p[4 + i] = err[i]; }
};

using pt = std::array<double, 7>;   // (h, y0, y1, y2, err0, err1, err2)

static const aad::verify::spec<7> spec_grow{
    "rkf45_hnew grow",
    {{0.01, 1.0}, {1.0, 3.0}, {-500.0, -100.0}, {1e-7, 2e-7}, {3e-10, 3e-9}, {-5e-9, -1e-9}, {1e-18, 1e-17}},
    {   // V1: argmax switches (2 % apart) and y2 near its abs kink, all in the grow arm
        pt{0.3, 1.0, -100.0, 1e-7, 1e-9, -1.02e-7, 1.9e-16},    // r1 = 0.102 argmax, r0 = 0.1, r2 = 0.095
        pt{0.3, 1.0, -100.0, 1e-7, 1e-9, -0.98e-7, 2.04e-16},   // r2 = 0.102 argmax, r0 = 0.1, r1 = 0.098
        pt{0.3, 1.0, -100.0, 1e-7, 1e-9, -0.98e-7, 1.96e-16},   // r0 = 0.1 argmax, r1 = r2 = 0.098
        pt{0.3, 1.0, -100.0, -1e-9, 1e-9, -1e-7, 2.02e-16},     // y2 = -1e-9 (1e3 * 10h from 0), r2 = 0.2 argmax
        pt{0.3, 1.0, -100.0, 1e-9, 1e-9, -1e-7, 2.02e-16},      // y2 = +1e-9, r2 = 0.2 argmax
    },
    {   // V2/V3: exact ties and abs kinks
        pt{0.3, 1.0, 1.0, 1e-7, 1e-9, 1e-9, 1e-18},             // r0 == r1 == 0.1 exactly (tie -> first argument)
        pt{0.3, 1.0, 1.0, 1e-7, 1e-9, -1e-9, 1e-18},            // the same tie through abs(err1 < 0)
        pt{0.3, 1.0, 1e-7, 1e-7, 1e-10, 2e-16, 2e-16},          // r1 == r2 == 0.1 exactly
        pt{0.3, 0.0, -100.0, 1e-7, 0.0, -1e-7, 0.0},            // y0 = 0, err0 = 0, err2 = 0 on abs kinks
        pt{0.3, 1.0, -100.0, 0.0, 1e-9, -1e-7, 2e-16},          // y2 = 0 on its abs kink, r2 = 0.2 argmax
        pt{0.3, 1.0, -100.0, 1e-7, 1e-9, -1.02e-7, 1.9e-16},
        pt{0.3, 1.0, -100.0, -1e-9, 1e-9, -1e-7, 2.02e-16},
    },
};

static const aad::verify::spec<7> spec_shrink{
    "rkf45_hnew shrink",
    {{0.01, 1.0}, {1.0, 3.0}, {-500.0, -100.0}, {1e-7, 2e-7}, {-1e-8, -1e-9}, {1e-5, 5e-4}, {5e-16, 2e-15}},
    {},
    {   // V2/V3: rmax on 1.1 up to rounding (y0 = 0, D0 = 1e-15)
        pt{0.3, 0.0, -100.0, 1e-7, 1.1e-15, 1e-7, 2e-16},
    },
};

static const aad::verify::spec<7> spec_floor{
    "rkf45_hnew floor",
    {{0.01, 1.0}, {1.0, 3.0}, {-500.0, -100.0}, {1e-7, 2e-7}, {1e-7, 1e-5}, {-1e-3, -1e-6}, {9e-12, 2e-10}},
    {   // V1: 2 % either side of the rd = 0.2 select, r2 argmax (r0 = r1 = 1)
        pt{0.3, 1.0, -100.0, 1e-7, 1e-8, -1e-6, 3.764e-12},     // rmax = 1882 > 4.5^5: rd clamped at 0.2
        pt{0.3, 1.0, -100.0, 1e-7, 1e-8, -1e-6, 3.6167e-12},    // rmax = 1808 < 4.5^5: rd = 0.2008
    },
    {   // V2/V3: rmax on 4.5^5 up to rounding (y2 = 0, D2 = 1e-15)
        pt{0.3, 1.0, -100.0, 0.0, 1e-8, -1e-6, 1845.28125e-15},
        pt{0.3, 1.0, -100.0, 1e-7, 1e-8, -1e-6, 3.764e-12},
        pt{0.3, 1.0, -100.0, 1e-7, 1e-8, -1e-6, 3.6167e-12},
    },
};

static const aad::verify::spec<7> spec_cap{
    "rkf45_hnew cap",
    {{0.01, 1.0}, {1.0, 3.0}, {-500.0, -100.0}, {1e-7, 2e-7}, {3e-14, 1e-13}, {1e-13, 5e-13}, {-1e-21, -5e-22}},
    {   // V1: 2 % either side of the min(ri, 5) select, r0 argmax
        pt{0.3, 1.0, -100.0, 1e-7, 3.46925e-13, 1e-13, -5e-22},   // rmax = 1.02 * 0.18^6: ri = 4.983
        pt{0.3, 1.0, -100.0, 1e-7, 3.3332e-13, 1e-13, -5e-22},    // rmax = 0.98 * 0.18^6: ri capped at 5
    },
    {   // V2/V3: rmax = DBL_MIN (every err = 0, abs kinks at 0) and rmax on 0.18^6 up to rounding
        pt{0.3, 1.0, -100.0, 1e-7, 0.0, 0.0, 0.0},
        pt{0.3, 0.0, -100.0, 1e-7, 3.4012224e-20, 1e-13, -5e-22},
        pt{0.3, 1.0, -100.0, 1e-7, 3.46925e-13, 1e-13, -5e-22},
    },
};

static const aad::verify::spec<7> spec_keep{
    "rkf45_hnew keep",
    {{0.01, 1.0}, {1.0, 1.2}, {-500.0, -100.0}, {1e-7, 2e-7}, {7e-9, 1e-8}, {1e-7, 3e-7}, {-6e-16, -1e-16}},
    {   // V1: 1 % either side of each threshold, r0 argmax (r1 = r2 = 0.1)
        pt{0.3, 1.0, -100.0, 1e-7, 1.111e-8, 1e-7, -2e-16},     // rmax = 1.111 (b1, decrease)
        pt{0.3, 1.0, -100.0, 1e-7, 1.089e-8, 1e-7, -2e-16},     // rmax = 1.089 (keep)
        pt{0.3, 1.0, -100.0, 1e-7, 0.505e-8, 1e-7, -2e-16},     // rmax = 0.505 (keep)
        pt{0.3, 1.0, -100.0, 1e-7, 0.495e-8, 1e-7, -2e-16},     // rmax = 0.495 (b2, increase)
    },
    {   // V2/V3: rmax on 1.1 and 0.5 up to rounding (y0 = 0, D0 = 1e-15)
        pt{0.3, 0.0, -100.0, 1e-7, 1.1e-15, 1e-7, -2e-16},
        pt{0.3, 0.0, -100.0, 1e-7, 0.5e-15, 1e-7, -2e-16},
        pt{0.3, 1.0, -100.0, 1e-7, 1.111e-8, 1e-7, -2e-16},
        pt{0.3, 1.0, -100.0, 1e-7, 0.495e-8, 1e-7, -2e-16},
    },
};

TEST_CASE("V1 finite difference: rkf45_hnew") {
    ::aad::verify::v1(spec_grow, hnew_flat, hnew_adj_flat);
    ::aad::verify::v1(spec_shrink, hnew_flat, hnew_adj_flat);
    ::aad::verify::v1(spec_floor, hnew_flat, hnew_adj_flat);
    ::aad::verify::v1(spec_cap, hnew_flat, hnew_adj_flat);
    ::aad::verify::v1(spec_keep, hnew_flat, hnew_adj_flat);
}
TEST_CASE("V2 dot-product: rkf45_hnew") {
    ::aad::verify::v2(spec_grow, hnew_flat, hnew_adj_flat);
    ::aad::verify::v2(spec_shrink, hnew_flat, hnew_adj_flat);
    ::aad::verify::v2(spec_floor, hnew_flat, hnew_adj_flat);
    ::aad::verify::v2(spec_cap, hnew_flat, hnew_adj_flat);
    ::aad::verify::v2(spec_keep, hnew_flat, hnew_adj_flat);
}
TEST_CASE("V3 contract: rkf45_hnew") {
    ::aad::verify::v3(spec_grow, hnew_flat, hnew_adj_flat);
    ::aad::verify::v3(spec_shrink, hnew_flat, hnew_adj_flat);
    ::aad::verify::v3(spec_floor, hnew_flat, hnew_adj_flat);
    ::aad::verify::v3(spec_cap, hnew_flat, hnew_adj_flat);
    ::aad::verify::v3(spec_keep, hnew_flat, hnew_adj_flat);
}
