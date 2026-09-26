// tests/adjoint/test_rkf45_hnew.cpp — V1/V2/V3 for rkf45_hnew (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierC/rkf45_hnew.hpp"
#include "src/adjoint/rkf45_hnew_adj.hpp"

#include <type_traits>

// rkf45_hnew(h, y[3], err[3], eps_rel): the scalar-return drivers take the 7 differentiated arguments flat,
// in the order h, y[0..2], err[0..2]; eps_rel is R7 (not differentiated), so it is not a driver argument:
// each case fixes it in the wrapper lambdas (as llsq_term fixes t).
// D_i = eps_rel |y_i| + 1e-15, r_i = |err_i| / D_i, rmax = max(DBL_MIN, r_0, r_1, r_2).
// Branches (source-level, discontinuous in the value): rmax > 1.1 (shrink), rmax < 0.5 (grow), else h.
// Library kinks: max(r, 0.2) at rmax = 4.5^5 = 1845.28; min(r, 5) at rmax = 0.18^6 = 3.401e-5; max(., 1) in
// the grow arm is unreachable (r >= 0.9 / 0.5^(1/6) = 1.0102); |y_i| at 0; |err_i| at 0; ties among r_i and
// DBL_MIN. Each case's domain keeps every random point inside one regime, with every predicate >= 10 %
// (>> 10h ~ 6e-5 relative) from its threshold; |y| is kept away from 0 (near y = 0 the FD step would be a
// large fraction of |y|, D jumps and the regime changes), and signs are covered by the hand-chosen points.
// V1 hand points sit >= 8 % from every threshold/kink and away from ties; V2/V3 points sit on them
// (rmax = 0.5 exactly, rmax = 1.1 and 1845.28 up to rounding, r ties, y = 0, err = 0, rmax = DBL_MIN).

namespace {

auto forward_at(double eps_rel) {
    return [eps_rel](auto... x) {
        static_assert(sizeof...(x) == 7);
        using S = std::common_type_t<decltype(x)...>;
        const S a[7] = {x...};
        const S y[3] = {a[1], a[2], a[3]};
        const S err[3] = {a[4], a[5], a[6]};
        return rkf45_hnew(a[0], y, err, S(eps_rel));
    };
}

// Adjoint: the driver passes 7 ad<double>& inputs then the ad<double>& output; pack y and err into the
// array parameters and unpack afterwards (struct copies carry .v and .a both ways; test code only).
auto adjoint_at(double eps_rel) {
    return [eps_rel](auto&... a) {
        static_assert(sizeof...(a) == 8);
        static_assert((std::is_same_v<std::remove_reference_t<decltype(a)>, aad::ad<double>> && ...));
        aad::ad<double>* p[8] = {&a...};
        aad::ad<double> y[3], err[3];
        for (int i = 0; i < 3; ++i) { y[i] = *p[1 + i]; err[i] = *p[4 + i]; }
        rkf45_hnew_adj(*p[0], y, err, eps_rel, *p[7]);
        for (int i = 0; i < 3; ++i) { *p[1 + i] = y[i]; *p[4 + i] = err[i]; }
    };
}

struct hnew_case {
    double eps_rel;
    aad::verify::spec<7> spec;
};

constexpr double D1e6 = 1e-6 + 1e-15;   // D_i for |y_i| = 1, eps_rel = 1e-6 (same rounding as the forward)

const hnew_case cases[] = {
    {1e-6, {"rkf45_hnew shrink", {{0.01, 1.0}, {0.5, 2.0}, {0.5, 2.0}, {0.5, 2.0}, {5e-6, 1e-5}, {5e-6, 1e-5}, {5e-6, 1e-5}},
            {   // V1: r in [2.5, 20] at random points
                {0.5, 1.0, -0.8, 1.5, -3e-6, 2e-6, 1e-6},        // mixed signs, rmax = 3
                {0.3, 1.0, 1.0, -1.0, 1.2e-6, 0.5e-6, -0.3e-6},  // rmax = 1.2, 9 % above the 1.1 threshold
                {0.2, 1.0, 1.0, 1.0, -1.7e-3, 1e-4, 1e-5},       // rmax = 1700, 8 % below the max(r, 0.2) kink
            },
            {   // V2/V3
                {0.3, 1.0, 1.0, 1.0, 1.1 * D1e6, 0.5e-6, 0.3e-6},       // rmax = 1.1 up to rounding (flip of b1)
                {0.3, 1.0, 1.0, 1.0, 3e-6, 3e-6, -3e-6},                // r0 = r1 = r2 (max ties)
                {0.3, 0.0, 1.0, 1.0, 1e-16, 5e-6, 6e-6},                // y0 = 0 (abs kink), r0 = 0.1
                {0.2, 1.0, 1.0, 1.0, 1845.28125 * D1e6, 1e-4, 1e-5},    // on the max(r, 0.2) kink up to rounding
                {0.5, 1.0, -0.8, 1.5, -3e-6, 2e-6, 1e-6},
            }}},
    {1e-6, {"rkf45_hnew shrink capped", {{0.01, 1.0}, {0.5, 2.0}, {0.5, 2.0}, {0.5, 2.0}, {1e-2, 1e-1}, {1e-2, 1e-1}, {1e-2, 1e-1}},
            {   // V1: r in [5e3, 2e5] at random points
                {0.2, -1.0, 1.0, 1.0, 2e-3, -1e-4, 1e-5},        // rmax = 2000, 8 % above the max(r, 0.2) kink
            },
            {
                {0.2, -1.0, 1.0, 1.0, 2e-3, -1e-4, 0.0},         // err2 = 0 (abs kink)
            }}},
    {1e-6, {"rkf45_hnew keep", {{0.01, 1.0}, {1.0, 1.2}, {1.0, 1.2}, {1.0, 1.2}, {7e-7, 1e-6}, {7e-7, 1e-6}, {7e-7, 1e-6}},
            {   // V1: r in [0.58, 1.0] at random points
                {0.7, -1.1, 1.0, 1.05, -8e-7, 3e-7, -1e-7},      // mixed signs, rmax = 0.73
                {0.7, 1.0, 1.0, 1.0, 1.0e-6, 0.2e-6, 0.1e-6},    // rmax = 1.0, 9 % below 1.1
                {0.7, 1.0, 1.0, 1.0, 0.55e-6, 0.2e-6, 0.1e-6},   // rmax = 0.55, 10 % above 0.5
            },
            {
                {0.7, 1.0, 1.0, 1.0, 0.5 * D1e6, 0.2e-6, 0.1e-6},   // rmax = 0.5 exactly: b2 false, keep arm
                {0.7, 1.0, 1.0, 1.0, 8e-7, 8e-7, 8e-7},             // ties
            }}},
    {1e-6, {"rkf45_hnew grow", {{0.01, 1.0}, {0.5, 2.0}, {0.5, 2.0}, {0.5, 2.0}, {1e-9, 2e-7}, {1e-9, 2e-7}, {1e-9, 2e-7}},
            {   // V1: r in [5e-4, 0.4] at random points
                {0.4, -1.5, 0.7, -0.9, -1e-7, 5e-8, -2e-8},      // mixed signs, rmax = 0.071
                {0.4, 1.0, 1.0, 1.0, 4.5e-7, 1e-7, -1e-7},       // rmax = 0.45, 10 % below 0.5
            },
            {
                {0.4, 1.0, 1.0, 1.0, 0.0, 0.0, 0.0},             // err = 0: rmax = DBL_MIN (first argument of max)
                {0.4, 0.0, 1.0, 1.0, 1e-16, 1e-8, 1e-8},         // y0 = 0 (abs kink), r0 = 0.1
                {0.4, 1.0, 1.0, 1.0, 0.0, 1e-7, -1e-7},          // err0 = 0 (abs kink), r1 = r2 tie
                {0.4, 1.0, 1.0, 1.0, 3.4012224e-5 * D1e6, 1e-11, 1e-12},   // on the min(r, 5) kink up to rounding
            }}},
    {1e-6, {"rkf45_hnew grow capped", {{0.01, 1.0}, {0.5, 2.0}, {0.5, 2.0}, {0.5, 2.0}, {1e-13, 1e-11}, {1e-13, 1e-11}, {1e-13, 1e-11}},
            {   // V1: r in [5e-8, 2e-5] at random points; hand points on both sides of the min(r, 5) kink,
                // here because the err step h = eps^(1/3) * 1e-11 matches their scale (in "grow" it is 3 % of err)
                {0.4, -1.0, 1.0, 0.8, 3e-11, -1e-11, 1e-12},     // rmax = 3e-5, 12 % below the min(r, 5) kink
                {0.4, 1.0, -1.0, 1.0, 1e-11, -4e-11, 1e-12},     // rmax = 4e-5, 18 % above it (uncapped grow)
            },
            {
                {0.4, 1.0, 1.0, 1.0, 0.0, 0.0, 0.0},             // rmax = DBL_MIN
            }}},
    {1e-10, {"rkf45_hnew grow eps_abs", {{0.01, 1.0}, {1e-6, 1e-4}, {1e-6, 1e-4}, {1e-6, 1e-4}, {1e-16, 4e-16}, {1e-16, 4e-16}, {1e-16, 4e-16}},
             {   // V1: D in [1.1e-15, 1.1e-14] (eps_abs matters), r in [0.009, 0.36] at random points
                 {0.4, -5e-5, 2e-5, -1e-6, 3e-16, -2e-16, 1e-16},   // mixed signs, rmax = r2 = 0.091
             },
             {
                 {0.4, 0.0, 2e-5, 1e-6, 1e-16, 2e-16, 1e-16},       // y0 = 0: D0 = eps_abs
             }}},
};

}  // namespace

TEST_CASE("V1 finite difference: rkf45_hnew") {
    for (const auto& c : cases) ::aad::verify::v1(c.spec, forward_at(c.eps_rel), adjoint_at(c.eps_rel));
}
TEST_CASE("V2 dot-product: rkf45_hnew") {
    for (const auto& c : cases) ::aad::verify::v2(c.spec, forward_at(c.eps_rel), adjoint_at(c.eps_rel));
}
TEST_CASE("V3 contract: rkf45_hnew") {
    for (const auto& c : cases) ::aad::verify::v3(c.spec, forward_at(c.eps_rel), adjoint_at(c.eps_rel));
}
