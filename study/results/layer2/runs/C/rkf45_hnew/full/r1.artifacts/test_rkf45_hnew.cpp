// tests/adjoint/test_rkf45_hnew.cpp — V1/V2/V3 for rkf45_hnew (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierC/rkf45_hnew.hpp"
#include "src/adjoint/rkf45_hnew_adj.hpp"

#include <type_traits>

// rkf45_hnew(h, y[3], err[3], eps_rel): seven differentiated inputs, flattened into the driver's argument
// list as (h, y0, y1, y2, e0, e1, e2); eps_rel is data (R7), fixed per case in the wrapper lambdas below.
// D_i = eps_rel |y_i| + 1e-15, r_i = |e_i| / D_i, rmax = max(DBL_MIN, r0, r1, r2).
// Branches: b1 at rmax = 1.1 (value jumps), b2 at rmax = 0.5 (value jumps). Library kinks: y_i = 0, e_i = 0
// (abs), ties r_i = r_j (max), r = 0.2 in the decrease arm (rmax = 4.5^5 = 1845.28), r = 5 in the increase arm
// (rmax = 0.18^6 = 3.4012e-5); max(., 1) never binds (r >= 0.9 / 0.5^(1/6) = 1.0102 when rmax < 0.5).
// Each case's random domain keeps rmax inside one arm and the clamps inactive or active throughout, far (in
// relative terms >> 10h / x ~ 6e-5) from every threshold; y and e keep their sign over each domain, with mixed
// signs across components. V1 hand points sit 1 % from a threshold (>= 100h in the case's own step) on each side;
// V2/V3 points sit on the thresholds up to rounding, on exact ties, on y = 0 and e = 0, and on rmax = DBL_MIN.

namespace {

template <class S>
S call_forward(double eps_rel, S h, S y0, S y1, S y2, S e0, S e1, S e2) {
    const S y[3] = {y0, y1, y2};
    const S e[3] = {e0, e1, e2};
    return rkf45_hnew(h, y, e, S(eps_rel));
}

auto forward_at(double eps_rel) {
    return [eps_rel](auto... x) {
        static_assert(sizeof...(x) == 7);
        using S = std::common_type_t<decltype(x)...>;
        return call_forward<S>(eps_rel, x...);
    };
}

// Adjoint: pack the 6 array slots into y[3], err[3], call, unpack (struct copies carry .v and .a both ways;
// test code only).
auto adjoint_at(double eps_rel) {
    return [eps_rel](auto&... a) {
        static_assert(sizeof...(a) == 8);
        static_assert((std::is_same_v<std::remove_reference_t<decltype(a)>, aad::ad<double>> && ...));
        aad::ad<double>* p[8] = {&a...};
        aad::ad<double> y[3], e[3];
        for (int i = 0; i < 3; ++i) y[i] = *p[1 + i];
        for (int i = 0; i < 3; ++i) e[i] = *p[4 + i];
        rkf45_hnew_adj(*p[0], y, e, eps_rel, *p[7]);
        for (int i = 0; i < 3; ++i) *p[1 + i] = y[i];
        for (int i = 0; i < 3; ++i) *p[4 + i] = e[i];
    };
}

struct hnew_case {
    double eps_rel;
    aad::verify::spec<7> s;
};

// A: decrease arm, clamp inactive. eps_rel = 1e-3, |y| in [0.5, 2] -> D in [5e-4, 2e-3], |e| in [5e-3, 1e-2]
// -> r_i in [2.5, 20]: rmax > 1.1 and < 1845. Hand points (h_e = 6e-8, h_y = 1.2e-5 in this domain): rmax = 1.1
// +- 1 % (b1 flip; the - side is the accept arm), a r0/r1 tie +- 1 %, y0 = +-0.1 (~8000h from the |y0| kink) with
// r0 = 5 the maximum (h / |x| ~ 1e-4 there: a point much closer to y0 = 0 in this domain makes the step a
// percent of the coordinate and the central difference's truncation error of r^(-1/5) exceeds V1).
const hnew_case case_decrease{
    1e-3,
    {"rkf45_hnew decrease",
     {{1e-3, 1.0}, {0.5, 2.0}, {-2.0, -0.5}, {0.5, 2.0}, {5e-3, 1e-2}, {-1e-2, -5e-3}, {5e-3, 1e-2}},
     {
         {0.3, 1.0, 1.0, 1.0, 1.111e-3, 5e-4, -5e-4},      // rmax = 1.111: decrease
         {0.3, 1.0, 1.0, 1.0, 1.089e-3, 5e-4, -5e-4},      // rmax = 1.089: accept
         {0.3, 1.0, -1.0, 1.0, 7e-3, -7.07e-3, 5e-3},      // r1 > r0 by 1 %
         {0.3, 1.0, -1.0, 1.0, 7.07e-3, -7e-3, 5e-3},      // r0 > r1 by 1 %
         {0.3, 0.1, 1.0, 1.0, 5e-4, 1e-3, 1e-3},           // y0 = +0.1, r0 = 5
         {0.3, -0.1, 1.0, 1.0, 5e-4, 1e-3, 1e-3},          // y0 = -0.1, r0 = 5
     },
     {
         {0.3, 1.0, 1.0, 1.0, 1.1e-3, 5e-4, -5e-4},        // rmax = 1.1 up to rounding
         {0.3, 1.0, -1.0, 1.0, 7e-3, -7e-3, 5e-3},         // exact tie r0 = r1
         {0.3, 1.0, 1.0, 1.0, 7e-3, 7e-3, 7e-3},           // triple tie
         {0.3, 0.0, 1.0, 1.0, 1e-3, 5e-3, 5e-3},           // y0 = 0: D0 = 1e-15, r0 = 1e12 (clamped)
         {0.3, 1.0, 1.0, 1.0, 5e-3, 0.0, -0.0},            // e1 = +0, e2 = -0
         {0.3, 1.111e-3, 1.0, 1.0, 1.111e-3, 5e-4, -5e-4},
     }},
};

// B: increase arm, r = 5 clamp inactive. |e| in [1e-6, 1.5e-4] -> r_i in [5e-4, 0.3] (rmax > 3.4e-5, < 0.5).
// Hand points (h_e = 9e-10): rmax = 0.5 +- 1 % (b2 flip; the + side is the accept arm), e0 = +-1e-5 as the
// maximum (~10^4 h from the |e0| kink) with |e1|, |e2| = 1e-6 (~10^3 h).
const hnew_case case_increase{
    1e-3,
    {"rkf45_hnew increase",
     {{1e-3, 1.0}, {-2.0, -0.5}, {0.5, 2.0}, {0.5, 2.0}, {-1.5e-4, -1e-6}, {1e-6, 1.5e-4}, {-1.5e-4, -1e-6}},
     {
         {0.7, 1.0, 1.0, 1.0, 4.95e-4, 1e-4, -1e-4},       // rmax = 0.495: increase
         {0.7, 1.0, 1.0, 1.0, 5.05e-4, 1e-4, -1e-4},       // rmax = 0.505: accept
         {0.7, 1.0, 1.0, 1.0, 1e-5, 1e-6, -1e-6},          // e0 = +1e-5 the maximum
         {0.7, 1.0, 1.0, 1.0, -1e-5, 1e-6, -1e-6},         // e0 = -1e-5 the maximum
     },
     {
         {0.7, 1.0, 1.0, 1.0, 5e-4, 1e-4, -1e-4},          // rmax = 0.5 up to rounding
         {0.7, 1.0, 1.0, 1.0, 0.0, 0.0, 0.0},              // e = 0: rmax = DBL_MIN, r clamped at 5
         {0.7, 1.0, 1.0, 1.0, 1e-4, -1e-4, 1e-5},          // exact tie r0 = r1
         {0.7, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0},              // y = e = 0: r_i = 0, rmax = DBL_MIN
         {0.7, 1.0, 1.0, 1.0, 1e-5, 1e-6, -1e-6},
     }},
};

// C: accept arm. |y| in [1, 1.2] -> D in [1e-3, 1.2e-3], |e| in [7e-4, 1e-3] -> r_i in [0.58, 1.0].
const hnew_case case_accept{
    1e-3,
    {"rkf45_hnew accept",
     {{1e-3, 1.0}, {1.0, 1.2}, {1.0, 1.2}, {-1.2, -1.0}, {7e-4, 1e-3}, {-1e-3, -7e-4}, {7e-4, 1e-3}},
     {},
     {{0.5, 1.0, 1.0, -1.0, 8e-4, -8e-4, 8e-4}},           // triple tie inside the accept band
    },
};

// D: decrease arm with the 0.2 clamp active. |e| in [5, 10] -> r_i >= 2500 > 1845.28. Hand points (h_e = 6e-5):
// rmax = 1845.28 +- 1 % (r = 0.2 kink; the - side has the clamp inactive).
const hnew_case case_clamp_low{
    1e-3,
    {"rkf45_hnew decrease clamped",
     {{1e-3, 1.0}, {0.5, 2.0}, {0.5, 2.0}, {-2.0, -0.5}, {5.0, 10.0}, {5.0, 10.0}, {-10.0, -5.0}},
     {
         {0.2, 1.0, 1.0, 1.0, 1.8637340625, 0.5, 0.5},     // rmax = 1.01 * 4.5^5: clamped
         {0.2, 1.0, 1.0, 1.0, 1.8268884375, 0.5, 0.5},     // rmax = 0.99 * 4.5^5: r > 0.2
     },
     {
         {0.2, 1.0, 1.0, 1.0, 1.84528125, 0.5, 0.5},       // rmax = 4.5^5 up to rounding
     }},
};

// E: increase arm with the 5 clamp active. |e| in [1e-9, 1e-8] -> r_i <= 2e-5 < 3.4012e-5. Hand points
// (h_e = 6e-14): rmax = 0.18^6 +- 1 % (r = 5 kink; the + side has the clamp inactive).
const hnew_case case_clamp_high{
    1e-3,
    {"rkf45_hnew increase clamped",
     {{1e-3, 1.0}, {0.5, 2.0}, {-2.0, -0.5}, {0.5, 2.0}, {1e-9, 1e-8}, {-1e-8, -1e-9}, {-1e-8, -1e-9}},
     {
         {0.9, 1.0, 1.0, 1.0, 3.435234624e-8, 1e-8, 1e-8},  // rmax = 1.01 * 0.18^6: r < 5
         {0.9, 1.0, 1.0, 1.0, 3.367210176e-8, 1e-8, 1e-8},  // rmax = 0.99 * 0.18^6: clamped
     },
     {
         {0.9, 1.0, 1.0, 1.0, 3.4012224e-8, 1e-8, 1e-8},    // rmax = 0.18^6 up to rounding
     }},
};

// F: tiny state, eps_abs comparable to eps_rel |y|. eps_rel = 1e-8, |y| in [1e-8, 1e-6] -> D in [1.1e-15,
// 1.1e-14], |e| in [2e-14, 5e-14] -> r_i in [1.8, 45]: decrease arm, clamp inactive. h_y = 6e-12 << |y|.
const hnew_case case_tiny{
    1e-8,
    {"rkf45_hnew tiny state",
     {{1e-3, 1.0}, {1e-8, 1e-6}, {-1e-6, -1e-8}, {1e-8, 1e-6}, {2e-14, 5e-14}, {-5e-14, -2e-14}, {2e-14, 5e-14}},
     {},
     {{0.1, 0.0, 0.0, 0.0, 2e-14, 3e-14, 5e-14}},          // y = 0: D_i = eps_abs exactly
    },
};

const hnew_case* const cases[] = {&case_decrease, &case_increase, &case_accept,
                                  &case_clamp_low, &case_clamp_high, &case_tiny};

}  // namespace

TEST_CASE("V1 finite difference: rkf45_hnew") {
    for (const hnew_case* c : cases) ::aad::verify::v1(c->s, forward_at(c->eps_rel), adjoint_at(c->eps_rel));
}
TEST_CASE("V2 dot-product: rkf45_hnew") {
    for (const hnew_case* c : cases) ::aad::verify::v2(c->s, forward_at(c->eps_rel), adjoint_at(c->eps_rel));
}
TEST_CASE("V3 contract: rkf45_hnew") {
    for (const hnew_case* c : cases) ::aad::verify::v3(c->s, forward_at(c->eps_rel), adjoint_at(c->eps_rel));
}
