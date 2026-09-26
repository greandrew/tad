// tests/adjoint/test_rkf45_hnew.cpp — V1/V2/V3 for rkf45_hnew (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierC/rkf45_hnew.hpp"
#include "src/adjoint/rkf45_hnew_adj.hpp"

#include <array>
#include <cmath>
#include <type_traits>

// rkf45_hnew(h, y[3], err[3], eps_rel): D_i = eps_rel|y_i| + 1e-15, r_i = |err_i|/D_i,
// rmax = max(DBL_MIN, r_0, r_1, r_2). Branches (recorded): rmax > 1.1 (decrease), rmax < 0.5 (increase),
// else h unchanged. Library kinks: y_i = 0, err_i = 0 (abs), ties r_i = r_j and r_i = DBL_MIN (max),
// decrease clip 0.9 rmax^(-1/5) = 0.2 at rmax = 4.5^5 = 1845.28, increase clip 0.9 rmax^(-1/6) = 5 at
// rmax = 0.18^6 = 3.4012e-5 (the max(., 1) floor is unreachable in the increase arm: r > 1.01 there).
// Driver arguments: (h, y0, y1, y2, err0, err1, err2), flattened; eps_rel is data (R7) fixed per case.
// Each case's domain keeps every random point inside one region, far (>> 10h) from its thresholds:
// h_err = eps^(1/3) * max|err domain| shifts r by at most ~1e-4 relative. Hand V1 points sit >= 1 %
// (>> 10h) from the thresholds/clips/ties they probe; V2/V3 points sit exactly on thresholds (r0 == 1.1,
// r0 == 0.5, found by ulp search so the forward's own division hits it), on ties, err_i = 0, y_i = 0,
// and all errors zero (rmax = DBL_MIN).

namespace {

constexpr int N = 7;
using pt = std::array<double, N>;

auto forward_at(double eps_rel) {
    return [eps_rel](auto... x) {
        static_assert(sizeof...(x) == N);
        using S = std::common_type_t<decltype(x)...>;
        const S a[N] = {x...};
        const S y[3] = {a[1], a[2], a[3]};
        const S e[3] = {a[4], a[5], a[6]};
        return rkf45_hnew(a[0], y, e, S(eps_rel));
    };
}

// Adjoint: pack the driver's ad<double>& arguments into the array parameters and unpack afterwards
// (struct copies carry .v and .a both ways; test code only).
auto adjoint_at(double eps_rel) {
    return [eps_rel](auto&... a) {
        static_assert(sizeof...(a) == N + 1);
        static_assert((std::is_same_v<std::remove_reference_t<decltype(a)>, aad::ad<double>> && ...));
        aad::ad<double>* p[N + 1] = {&a...};
        aad::ad<double> y[3] = {*p[1], *p[2], *p[3]};
        aad::ad<double> e[3] = {*p[4], *p[5], *p[6]};
        rkf45_hnew_adj(*p[0], y, e, eps_rel, *p[N]);
        for (int i = 0; i < 3; ++i) { *p[1 + i] = y[i]; *p[4 + i] = e[i]; }
    };
}

// err0 > 0 such that the forward's |err0| / (eps_rel |y0| + 1e-15) equals target exactly (ulp search).
double err_on_ratio(double eps_rel, double y0, double target) {
    const double D = eps_rel * std::fabs(y0) + 1e-15;
    double e = target * D;
    for (int k = 0; k < 64; ++k) {
        const double q = std::fabs(e) / std::fabs(D);
        if (q == target) return e;
        e = (q < target) ? std::nextafter(e, 1.0) : std::nextafter(e, 0.0);
    }
    return std::nan("");
}

struct hnew_case {
    const char* name;
    double eps_rel;
    std::array<aad::verify::range, N> domain;
    std::vector<pt> v1;
    std::vector<pt> v23;
};

aad::verify::spec<N> make_spec(const hnew_case& c) {
    aad::verify::spec<N> s{c.name, {}, c.v1, c.v23};
    for (int i = 0; i < N; ++i) s.domain[i] = c.domain[i];
    return s;
}

std::vector<hnew_case> cases() {
    const double e6 = 1e-6;
    // Exact-threshold points at y = (1, 1, 1), eps_rel = 1e-6: r0 == 1.1 and r0 == 0.5 (both "unchanged").
    const double on11 = err_on_ratio(e6, 1.0, 1.1);
    const double on05 = err_on_ratio(e6, 1.0, 0.5);
    REQUIRE(std::isfinite(on11));
    REQUIRE(std::isfinite(on05));
    return {
        // Decrease, unclipped: rmax in [1.25, 20]; y2 negative (abs sign), err1 negative, err2 either sign.
        {"rkf45_hnew decrease", e6,
         {{{1e-3, 1.0}, {0.5, 2.0}, {0.5, 2.0}, {-2.0, -0.5}, {2.5e-6, 1e-5}, {-1e-5, -2.5e-6}, {-1e-5, 1e-5}}},
         {
             {0.1, 1.0, 1.0, 1.0, 1.11e-6, 1e-7, -2e-7},        // rmax = 1.11, just above 1.1
             {0.1, 1.0, 1.0, 1.0, -1.5e-6, 1e-7, 3e-7},         // err0 < 0 decides
             {0.1, 1.0, 1.0, 1.0, 3e-6, -3.006e-6, 1e-6},       // r1 wins a near tie with r0 (gap 6e-3)
             {0.1, 1.0, -1.0, 1.0, 1e-6, 1e-7, -2.4e-6},        // r2 wins, y1 < 0
             {0.1, 1.0, 1.0, 1.0, 1.8e-3, 1e-7, 1e-7},          // rmax = 1800, just below the 0.2 clip
         },
         {
             {0.1, 1.0, 1.0, 1.0, 3e-6, -3e-6, 1e-6},           // exact tie r0 == r1 (first argument)
             {0.1, 1.0, 1.0, 1.0, 3e-6, 3e-6, 3e-6},            // triple tie
             {0.1, 1.0, 1.0, 1.0, 3e-6, 0.0, -1e-6},            // err1 == 0 (abs at 0)
             {0.1, 1.0, 0.0, 1.0, 1e-6, 1e-12, 1e-6},           // y1 == 0: D1 = 1e-15, r1 = 1000 wins
             {0.1, 1.0, 1.0, 1.0, 1.11e-6, 1e-7, -2e-7},
             {0.1, 1.0, 1.0, 1.0, 1.9e-3, 1e-7, 1e-7},          // clipped at 0.2
         }},
        // Decrease, clipped at 0.2: rmax >= 2500 (derivatives in y, err vanish).
        {"rkf45_hnew decrease clipped", e6,
         {{{1e-3, 1.0}, {0.5, 2.0}, {-2.0, -0.5}, {0.5, 2.0}, {5e-3, 1e-2}, {-1e-2, -5e-3}, {-1e-2, 1e-2}}},
         {
             {0.1, 1.0, 1.0, 1.0, 1.9e-3, 1e-7, 1e-7},          // rmax = 1900, just above the clip
         },
         {}},
        // Unchanged: y in [1, 1.01], r0 in [0.594, 1], r1, r2 <= 0.5.
        {"rkf45_hnew unchanged", e6,
         {{{1e-3, 1.0}, {1.0, 1.01}, {1.0, 1.01}, {1.0, 1.01}, {6e-7, 1e-6}, {-5e-7, 5e-7}, {-5e-7, 5e-7}}},
         {
             {0.1, 1.0, 1.0, 1.0, 1.09e-6, 1e-7, -2e-7},        // rmax = 1.09, just below 1.1
             {0.1, 1.0, 1.0, 1.0, 5.1e-7, 1e-7, -2e-7},         // rmax = 0.51, just above 0.5
         },
         {
             {0.1, 1.0, 1.0, 1.0, on11, 1e-7, -2e-7},           // rmax == 1.1 exactly: not a decrease
             {0.1, 1.0, 1.0, 1.0, on05, 1e-7, -2e-7},           // rmax == 0.5 exactly: not an increase
         }},
        // Increase, unclipped: rmax in (3.4e-5, 0.48]; y1 negative.
        {"rkf45_hnew increase", e6,
         {{{1e-3, 1.0}, {0.5, 2.0}, {-2.0, -0.5}, {0.5, 2.0}, {-2.4e-7, 2.4e-7}, {-2.4e-7, 2.4e-7}, {-2.4e-7, 2.4e-7}}},
         {
             {0.1, 1.0, 1.0, 1.0, 4.9e-7, 1e-7, -2e-7},         // rmax = 0.49, just below 0.5
             {0.1, 1.0, 1.0, 1.0, 2e-7, -2.02e-7, 1e-7},        // r1 wins a near tie with r0 (gap 2e-3)
             {0.1, 1.0, 1.0, 1.0, 1e-7, 2e-8, -1.5e-7},         // r2 wins
         },
         {
             {0.1, 1.0, 1.0, 1.0, 2e-7, 2e-7, -1e-7},           // exact tie r0 == r1
             {0.1, 1.0, 1.0, 1.0, 0.0, 2e-7, -1e-7},            // err0 == 0
             {0.1, 1.0, 1.0, 1.0, 4.9e-7, 1e-7, -2e-7},
         }},
        // Increase, clipped at 5: rmax <= 2e-5 < 3.4012e-5.
        {"rkf45_hnew increase clipped", e6,
         {{{1e-3, 1.0}, {0.5, 2.0}, {0.5, 2.0}, {-2.0, -0.5}, {-1e-11, 1e-11}, {-1e-11, 1e-11}, {-1e-11, 1e-11}}},
         {
             {0.1, 1.0, 1.0, 1.0, 3.5e-11, 1e-12, -1e-12},      // rmax = 3.5e-5, just above the clip (r = 4.98)
             {0.1, 1.0, 1.0, 1.0, 3.3e-11, 1e-12, -1e-12},      // rmax = 3.3e-5, just below (clipped)
         },
         {
             {0.1, 1.0, 1.0, 1.0, 0.0, 0.0, 0.0},               // rmax = DBL_MIN (max tie chain, abs at 0)
             {0.1, 1.0, 1.0, 1.0, 3.5e-11, 1e-12, -1e-12},
         }},
        // Tight relative tolerance (MAGRATHEA-like): eps_abs = 1e-15 is 0.5-2 % of D; rmax in [5, 200].
        {"rkf45_hnew tight eps_rel", 1e-10,
         {{{1e-3, 1.0}, {0.5, 2.0}, {0.5, 2.0}, {-2.0, -0.5}, {1e-9, 1e-8}, {-1e-8, -1e-9}, {-1e-8, 1e-8}}},
         {},   // a small-y hand point would need err far below the domain step: V2/V3 only
         {
             {0.1, 0.0, 1.0, 1.0, 1e-13, 1e-11, 1e-11},         // y0 == 0: D0 = 1e-15, r0 = 100
         }},
    };
}

}  // namespace

TEST_CASE("V1 finite difference: rkf45_hnew") {
    for (const auto& c : cases()) ::aad::verify::v1(make_spec(c), forward_at(c.eps_rel), adjoint_at(c.eps_rel));
}
TEST_CASE("V2 dot-product: rkf45_hnew") {
    for (const auto& c : cases()) ::aad::verify::v2(make_spec(c), forward_at(c.eps_rel), adjoint_at(c.eps_rel));
}
TEST_CASE("V3 contract: rkf45_hnew") {
    for (const auto& c : cases()) ::aad::verify::v3(make_spec(c), forward_at(c.eps_rel), adjoint_at(c.eps_rel));
}
