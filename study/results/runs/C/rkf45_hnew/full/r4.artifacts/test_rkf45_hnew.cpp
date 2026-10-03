// tests/adjoint/test_rkf45_hnew.cpp — V1/V2/V3 for rkf45_hnew (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierC/rkf45_hnew.hpp"
#include "src/adjoint/rkf45_hnew_adj.hpp"

#include <array>
#include <type_traits>

// rkf45_hnew(h, y[3], err[3], eps_rel): driver arguments (h, y0, y1, y2, e0, e1, e2), flattened; eps_rel is
// not differentiated (R7), so each case fixes it in the wrapper lambdas. rmax = max(DBL_MIN, |e_i|/D_i),
// D_i = eps_rel |y_i| + 1e-15. Kinks: the source branches rmax = 1.1 and rmax = 0.5; the decrease limit
// 0.9 rmax^(-1/5) = 0.2 at rmax = 4.5^5 = 1845.28; the increase limit 0.9 rmax^(-1/6) = 5 at rmax = 0.18^6 =
// 3.40e-5 (max(., 1) never binds: r >= 0.9 * 0.5^(-1/6) > 1); ties r_i = r_j; abs at y_i = 0, e_i = 0.
// One spec per regime so that every random point keeps rmax >= 10h (relative 6e-5) from each threshold;
// hand-chosen V1 points flip signs of y and e and sit close to (but >= 10h from) the thresholds. V2/V3 points
// sit on the kinks: y = 0, e = 0, all e = 0 (rmax = DBL_MIN), an exact tie r0 = r1, rmax ~ 1.1, 0.5, 1845, 3.4e-5.

namespace {

using pt = std::array<double, 7>;

struct hnew_case {
    double eps_rel;
    aad::verify::spec<7> s;
};

auto forward_at(double eps_rel) {
    return [eps_rel](auto... x) {
        static_assert(sizeof...(x) == 7);
        using S = std::common_type_t<decltype(x)...>;
        const S a[7] = {x...};
        const S y[3] = {a[1], a[2], a[3]};
        const S e[3] = {a[4], a[5], a[6]};
        return rkf45_hnew(a[0], y, e, S(eps_rel));
    };
}

// The driver passes 7 ad<double>& then the ad<double>& output; pack y and err into the array parameters and
// unpack afterwards (struct copies carry .v and .a both ways; test code only).
auto adjoint_at(double eps_rel) {
    return [eps_rel](auto&... a) {
        static_assert(sizeof...(a) == 8);
        static_assert((std::is_same_v<std::remove_reference_t<decltype(a)>, aad::ad<double>> && ...));
        aad::ad<double>* p[8] = {&a...};
        aad::ad<double> y[3] = {*p[1], *p[2], *p[3]};
        aad::ad<double> e[3] = {*p[4], *p[5], *p[6]};
        rkf45_hnew_adj(*p[0], y, e, eps_rel, *p[7]);
        for (int i = 0; i < 3; ++i) { *p[1 + i] = y[i]; *p[4 + i] = e[i]; }
    };
}

const hnew_case cases[] = {
    // decrease, unclamped: r_i in [1.5, 20]
    {1e-6, {"rkf45_hnew decrease",
            {{0.1, 10.0}, {0.5, 2.0}, {0.5, 2.0}, {0.5, 2.0}, {3e-6, 1e-5}, {3e-6, 1e-5}, {3e-6, 1e-5}},
            {pt{1.0, -1.0, 0.7, -1.5, -5e-6, 4e-6, -8e-6},
             pt{2.0, 1.0, 1.0, 1.0, 1.2e-6, 1e-7, -3e-7},          // rmax = 1.2, e0 decides
             pt{0.3, -2.0, 0.5, 1.0, 1e-7, -1e-5, 2e-7}},          // e1 decides, rmax = 20
            {pt{1.0, 1.0, 1.0, 1.0, 1.1e-6 + 1.1e-15, 1e-7, 1e-7}, // rmax ~ 1.1
             pt{1.0, 1.0, 1.0, 2.0, 5e-6, 5e-6, 1e-6},             // exact tie r0 = r1
             pt{1.0, 0.0, 1.0, 1.0, 1e-7, 3e-6, 0.0}}}},           // y0 = 0 (D0 = eps_abs), e2 = 0
    // decrease, clamped at 0.2: r_i in [2500, 2e4]
    {1e-6, {"rkf45_hnew decrease clamped",
            {{0.1, 10.0}, {0.5, 2.0}, {0.5, 2.0}, {0.5, 2.0}, {5e-3, 1e-2}, {5e-3, 1e-2}, {5e-3, 1e-2}},
            {pt{1.0, -1.0, 0.7, -1.5, -6e-3, 9e-3, -7e-3},
             pt{1.0, 1.0, 1.0, 1.0, 1.7e-3, 1e-4, 1e-4},           // rmax = 1700, just below the limit
             pt{1.0, 1.0, 1.0, 1.0, 2.0e-3, 1e-4, 1e-4}},          // rmax = 2000, just above
            {pt{1.0, 1.0, 1.0, 1.0, 1845.28125e-6, 1e-4, 1e-4},    // r = 0.2 exactly (tie -> r)
             pt{1.0, 0.0, 1.0, 1.0, 1e-3, 1e-4, 1e-4}}}},          // y0 = 0: r0 = 1e12
    // unchanged: r_i in [0.55, 1.0]
    {1e-6, {"rkf45_hnew unchanged",
            {{0.1, 10.0}, {1.0, 1.2}, {1.0, 1.2}, {1.0, 1.2}, {6.6e-7, 1e-6}, {6.6e-7, 1e-6}, {6.6e-7, 1e-6}},
            {pt{1.0, -1.1, 1.0, -1.2, -9e-7, 7e-7, -8e-7},
             pt{2.0, 1.0, 1.0, 1.0, 5.5e-7, 1e-7, 1e-7},           // rmax = 0.55
             pt{2.0, 1.0, 1.0, 1.0, 1.05e-6, 1e-7, 1e-7}},         // rmax = 1.05
            {pt{1.0, 1.0, 1.0, 1.0, 5e-7 + 5e-16, 1e-7, 1e-7},     // rmax ~ 0.5
             pt{1.0, 1.0, 1.0, 1.0, 8e-7, 8e-7, 0.0}}}},           // tie, e2 = 0
    // increase, unclamped: r_i in [0.01, 0.4]
    {1e-6, {"rkf45_hnew increase",
            {{0.1, 10.0}, {0.5, 2.0}, {0.5, 2.0}, {0.5, 2.0}, {2e-8, 2e-7}, {2e-8, 2e-7}, {2e-8, 2e-7}},
            {pt{1.0, -1.0, 0.7, -1.5, -1e-7, 5e-8, -1.2e-7},
             pt{2.0, 1.0, 1.0, 1.0, 4.5e-7, 1e-8, 1e-8},           // rmax = 0.45
             pt{0.5, 1.0, 1.0, 1.0, 1e-8, 4e-9, 5e-9}},            // rmax = 0.01
            {pt{1.0, 1.0, 1.0, 1.0, 1e-7, 1e-7, 1e-7},             // three-way tie
             pt{1.0, 0.0, 0.0, 1.0, 1e-20, 0.0, 1e-7},             // y0 = y1 = 0, e1 = 0
             pt{1.0, 1.0, 1.0, 1.0, 3.4012224e-11, 1e-12, 1e-12}}}},  // rmax ~ 3.4e-5: r ~ 5
    // increase, clamped at 5: rmax <= 2e-5
    {1e-6, {"rkf45_hnew increase clamped",
            {{0.1, 10.0}, {0.5, 2.0}, {0.5, 2.0}, {0.5, 2.0}, {0.0, 1e-11}, {0.0, 1e-11}, {0.0, 1e-11}},
            {pt{1.0, -1.0, 0.7, -1.5, -5e-12, 4e-12, -8e-12},
             pt{1.0, 1.0, 1.0, 1.0, 2.5e-11, 1e-12, 1e-12},        // rmax = 2.5e-5, clamped (limit 3.4e-5)
             pt{1.0, 1.0, 1.0, 1.0, 5e-11, 1e-12, 1e-12}},         // rmax = 5e-5, unclamped
            {pt{1.0, 1.0, 1.0, 1.0, 0.0, 0.0, 0.0},                // rmax = DBL_MIN
             pt{1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0}}}},             // y = 0 and e = 0
    // eps_abs comparable to eps_rel |y| (MAGRATHEA-like eps_rel), increase: r_i in [5e-3, 0.36]
    {1e-10, {"rkf45_hnew eps_abs",
             {{0.1, 10.0}, {1e-6, 1e-5}, {1e-6, 1e-5}, {1e-6, 1e-5}, {1e-17, 4e-16}, {1e-17, 4e-16}, {1e-17, 4e-16}},
             {pt{1.0, -5e-6, 2e-6, -8e-6, -2e-16, 3e-16, -1e-16}},
             {pt{1.0, 0.0, 5e-6, 5e-6, 3e-16, 1e-16, 0.0}}}},      // y0 = 0: D0 = eps_abs
};

}  // namespace

TEST_CASE("V1 finite difference: rkf45_hnew") {
    for (const auto& c : cases) ::aad::verify::v1(c.s, forward_at(c.eps_rel), adjoint_at(c.eps_rel));
}
TEST_CASE("V2 dot-product: rkf45_hnew") {
    for (const auto& c : cases) ::aad::verify::v2(c.s, forward_at(c.eps_rel), adjoint_at(c.eps_rel));
}
TEST_CASE("V3 contract: rkf45_hnew") {
    for (const auto& c : cases) ::aad::verify::v3(c.s, forward_at(c.eps_rel), adjoint_at(c.eps_rel));
}
