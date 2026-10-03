// tests/adjoint/test_rkf45_hnew.cpp — V1/V2/V3 for rkf45_hnew (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierC/rkf45_hnew.hpp"
#include "src/adjoint/rkf45_hnew_adj.hpp"

#include <type_traits>

// rkf45_hnew(h, y[3], err[3], eps_rel): r_i = |err_i| / (eps_rel |y_i| + 1e-15), rmax = max(DBL_MIN, r_0, r_1, r_2);
// rmax > 1.1: 0.9 rmax^(-1/5) h, clamped below at 0.2 h (kink at rmax = 4.5^5 = 1845.28125);
// rmax < 0.5: 0.9 rmax^(-1/6) h, clamped to [1, 5] h (the 5 clamp kinks at rmax = 0.18^6 = 3.4012224e-5; the
// 1 clamp is unreachable since rmax < 0.5 gives a factor >= 1.0102); otherwise h.
// The driver arguments are the 7 differentiated scalars (h, y0, y1, y2, err0, err1, err2), flattened into
// the argument list; eps_rel is data (R7), fixed per case in the wrapper lambdas below (it is not a driver argument).
// Branch flips (1.1, 0.5) are value discontinuities; the argmax of r_i and the clamps are kinks; |y_i| and |err_i|
// kink at 0. Each case's domain forces one arm and one dominant component: the dominant ratio's range is separated
// from the other two ratios' ranges and from every threshold by a factor >= 1.25, whereas an FD step moves a ratio by
// a relative <= 2e-5 (h_i = 6.06e-6 * domain magnitude), so every predicate stays far more than 10h from flipping.
// Hand-chosen V1 points sit 1 % (>= 1000h) from the kinks at 1845.28125 and 3.4012224e-5 and 2-4 % from 1.1 / 0.5,
// one exercises eps_abs (|y0| = 2e-2 with eps_rel = 1e-10: eps_abs is 5e-4 of D0, and the y0 step is 6e-4 of |y0|),
// and some take h < 0 (the callers integrate inward with dir = -1; out is linear in h).
// V2/V3 points sit on the kinks: rmax near 1.1, 0.5, 1845.28125, 3.4012224e-5; ties r0 == r1 (== r2), tie goes to the
// first argument; err_i == 0 (non-dominant, or all zero so rmax == DBL_MIN); y_i == 0 dominant (D = eps_abs).

namespace {

using pt = std::array<double, 7>;

struct hnew_case {
    const char* name;
    double eps_rel;
    aad::verify::range domain[7];
    std::vector<pt> v1;
    std::vector<pt> v23;
};

aad::verify::spec<7> make_spec(const hnew_case& c) {
    aad::verify::spec<7> s{c.name, {}, c.v1, c.v23};
    for (int i = 0; i < 7; ++i) s.domain[i] = c.domain[i];
    return s;
}

auto forward_at(double eps_rel) {
    return [eps_rel](auto h, auto y0, auto y1, auto y2, auto e0, auto e1, auto e2) {
        using S = decltype(h);
        const S y[3] = {y0, y1, y2};
        const S e[3] = {e0, e1, e2};
        return rkf45_hnew(h, y, e, S(eps_rel));
    };
}

// Adjoint: the driver passes 7 ad<double>& inputs then the ad<double>& output; pack y and err into the array
// parameters and unpack afterwards (struct copies carry .v and .a both ways; test code only).
auto adjoint_at(double eps_rel) {
    return [eps_rel](auto&... a) {
        static_assert(sizeof...(a) == 8);
        static_assert((std::is_same_v<std::remove_reference_t<decltype(a)>, aad::ad<double>> && ...));
        aad::ad<double>* p[8] = {&a...};
        aad::ad<double> y[3], e[3];
        for (int i = 0; i < 3; ++i) { y[i] = *p[1 + i]; e[i] = *p[4 + i]; }
        rkf45_hnew_adj(*p[0], y, e, eps_rel, *p[7]);
        for (int i = 0; i < 3; ++i) { *p[1 + i] = y[i]; *p[4 + i] = e[i]; }
    };
}

const hnew_case cases[] = {
    // A: decrease, unclamped; err0 dominant, r0 in [100, 1000], r1, r2 <= 40.
    {"rkf45_hnew decrease",
     1e-10,
     {{1e-3, 1.0}, {0.5, 2.0}, {0.5, 2.0}, {0.5, 2.0}, {2e-8, 5e-8}, {-2e-9, 2e-9}, {-2e-9, 2e-9}},
     {
         {0.3, -2e-2, 1.0, 1.5, 4e-10, 1e-9, -1e-9},        // y0 < 0, D0 = 2e-12 + eps_abs: r0 = 199.9
         {-0.5, 1.2, 0.8, 1.9, 3e-8, -1.5e-9, 1.8e-9},      // h < 0
         {0.4, 1.0, 1.0, 1.0, 1.8638e-7, 1e-9, 1e-9},       // r0 = 1863.8, 1 % above the 0.2 clamp kink (clamped)
         {0.4, 1.0, 1.0, 1.0, 1.8268e-7, 1e-9, 1e-9},       // r0 = 1826.8, 1 % below it (unclamped)
     },
     {
         {0.4, 1.0, 1.0, 1.0, 1.8452997028125e-7, 1e-9, 1e-9},   // r0 = 1845.28125 up to rounding (clamp kink)
         {0.5, 1.5, 1.5, 1.0, 3e-8, 3e-8, 1e-9},            // tie r0 == r1
         {0.5, 1.5, -1.5, 1.0, 3e-8, -3e-8, 1e-9},          // tie r0 == r1 with opposite signs
         {0.5, 1.0, 1.0, 1.0, 3e-8, 3e-8, 3e-8},            // three-way tie
         {0.5, 1.0, 1.0, 1.0, 3e-8, 0.0, 0.0},              // non-dominant err == 0 (abs kink)
         {0.3, -2e-2, 1.0, 1.5, 4e-10, 1e-9, -1e-9},
         {-0.5, 1.2, 0.8, 1.9, 3e-8, -1.5e-9, 1.8e-9},
     }},
    // B: decrease clamped at 0.2 h; err1 dominant with y1 < 0, r1 in [5000, 80000] (>= 2.7x the clamp kink),
    //    r0, r2 <= 1000.
    {"rkf45_hnew decrease clamped",
     1e-10,
     {{1e-3, 1.0}, {0.5, 2.0}, {-2.0, -0.5}, {0.5, 2.0}, {-5e-8, 5e-8}, {1e-6, 4e-6}, {-5e-8, 5e-8}},
     {
         {0.7, 1.0, -1.0, 1.0, 1e-8, 2e-6, -1e-8},
         {-0.7, 1.0, -1.0, 1.0, 1e-8, 2e-6, -1e-8},         // h < 0
     },
     {
         {0.7, 1.0, 0.0, 1.0, 1e-8, 1e-6, 1e-8},            // y1 == 0 dominant: D1 = eps_abs, r1 = 1e9
         {0.7, 1.0, -1.0, 1.0, 1e-8, 2e-6, -1e-8},
     }},
    // C: increase, unclamped; err2 < 0 dominant, r2 in [5e-3, 0.3], r0, r1 <= 2e-3.
    {"rkf45_hnew increase",
     1e-6,
     {{1e-3, 1.0}, {0.5, 2.0}, {0.5, 2.0}, {0.5, 2.0}, {-1e-9, 1e-9}, {-1e-9, 1e-9}, {-1.5e-7, -1e-8}},
     {
         {-0.2, 1.0, 1.0, -1.5, 1e-10, -1e-10, 1e-7},       // h < 0, y2 < 0, err2 > 0: r2 = 0.0667
         {0.9, 0.6, 1.7, 0.8, 5e-10, 5e-10, -2e-7},         // r2 = 0.25
     },
     {
         {1.0, 1.0, 1.0, 0.0, 0.0, 0.0, 1e-16},             // y2 == 0 dominant: D2 = eps_abs, r2 = 0.1
         {1.0, 1.0, 1.0, 1.0, 0.0, 0.0, 0.0},               // all err == 0: rmax == DBL_MIN, clamped at 5 h
         {0.5, 1.0, 1.0, 1.0, -1e-7, 1e-7, -1e-7},          // three-way tie
         {-0.2, 1.0, 1.0, -1.5, 1e-10, -1e-10, 1e-7},
     }},
    // D: increase clamped at 5 h; every ratio <= 4e-6, 8x below the clamp kink 3.4012224e-5 (argmax irrelevant).
    {"rkf45_hnew increase clamped",
     1e-6,
     {{1e-3, 1.0}, {-2.0, -0.5}, {0.5, 2.0}, {0.5, 2.0}, {-2e-12, 2e-12}, {-2e-12, 2e-12}, {-2e-12, 2e-12}},
     {
         {0.6, -1.0, 1.0, 1.0, 3.4352e-11, 1e-12, 1e-12},   // r0 = 3.4352e-5, 1 % above the kink (unclamped, factor < 5)
         {0.6, -1.0, 1.0, 1.0, 3.3672e-11, 1e-12, 1e-12},   // r0 = 3.3672e-5, 1 % below it (clamped at 5)
         {-0.6, -1.0, 1.0, 1.0, 3.4352e-11, 1e-12, 1e-12},  // h < 0
     },
     {
         {0.6, -1.0, 1.0, 1.0, 3.4012224034012224e-11, 1e-12, 1e-12},   // r0 = 3.4012224e-5 up to rounding (kink)
         {0.6, -1.0, 1.0, 1.0, 3.4352e-11, 1e-12, 1e-12},
     }},
    // E: hold (0.5 <= rmax <= 1.1): err1 dominant, y1 in [1, 1.2], r1 in [0.625, 1.0], r0, r2 <= 0.4; out == h.
    //    The hand points put r1 near both thresholds, inside and outside the hold band.
    {"rkf45_hnew hold",
     1e-8,
     {{1e-3, 1.0}, {0.5, 2.0}, {1.0, 1.2}, {0.5, 2.0}, {-2e-9, 2e-9}, {7.5e-9, 1e-8}, {-2e-9, 2e-9}},
     {
         {0.8, 1.0, 1.0, 1.0, 1e-10, 1.12e-8, 1e-10},       // r1 = 1.12 (decrease, 1.8 % above 1.1)
         {0.8, 1.0, 1.0, 1.0, 1e-10, 1.08e-8, 1e-10},       // r1 = 1.08 (hold, 1.8 % below 1.1)
         {0.8, 1.0, 1.0, 1.0, 1e-10, 0.51e-8, 1e-10},       // r1 = 0.51 (hold, 2 % above 0.5)
         {0.8, 1.0, 1.0, 1.0, 1e-10, 0.49e-8, 1e-10},       // r1 = 0.49 (increase, 2 % below 0.5)
         {-0.8, 1.0, -1.1, 1.0, 1e-10, -0.8e-8, 1e-10},     // h < 0, y1 < 0, err1 < 0 (hold)
     },
     {
         {0.8, 1.0, 1.0, 1.0, 1e-10, 1.10000011e-8, 1e-10},   // r1 = 1.1 up to rounding (b1 flip)
         {0.8, 1.0, 1.0, 1.0, 1e-10, 0.50000005e-8, 1e-10},   // r1 = 0.5 up to rounding (b2 flip)
         {0.8, 1.0, 1.0, 1.0, 1e-10, 1.12e-8, 1e-10},
         {0.8, 1.0, 1.0, 1.0, 1e-10, 0.49e-8, 1e-10},
     }},
};

}  // namespace

TEST_CASE("V1 finite difference: rkf45_hnew") {
    for (const auto& c : cases) ::aad::verify::v1(make_spec(c), forward_at(c.eps_rel), adjoint_at(c.eps_rel));
}
TEST_CASE("V2 dot-product: rkf45_hnew") {
    for (const auto& c : cases) ::aad::verify::v2(make_spec(c), forward_at(c.eps_rel), adjoint_at(c.eps_rel));
}
TEST_CASE("V3 contract: rkf45_hnew") {
    for (const auto& c : cases) ::aad::verify::v3(make_spec(c), forward_at(c.eps_rel), adjoint_at(c.eps_rel));
}
