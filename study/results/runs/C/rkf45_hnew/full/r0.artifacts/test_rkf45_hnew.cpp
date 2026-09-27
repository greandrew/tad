// tests/adjoint/test_rkf45_hnew.cpp — V1/V2/V3 for rkf45_hnew (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierC/rkf45_hnew.hpp"
#include "src/adjoint/rkf45_hnew_adj.hpp"

#include <array>
#include <type_traits>
#include <vector>

// rkf45_hnew(h, y[3], err[3], eps_rel): D_i = eps_rel |y_i| + 1e-15, r_i = |err_i| / D_i,
// rmax = max(DBL_MIN, r_0, r_1, r_2); rmax > 1.1 -> max(0.9 rmax^-1/5, 0.2) h; rmax < 0.5 ->
// max(min(0.9 rmax^-1/6, 5), 1) h; otherwise h. Driver arguments (flattened): h, y0, y1, y2, err0, err1,
// err2. eps_rel is data (R7): each case fixes it in the wrapper lambdas below.
// Branches (source-level, recorded b1/b2) are value discontinuities at rmax = 1.1 and rmax = 0.5; library
// kinks: ties among r_i (max, first argument), the clamps max(., 0.2) at rmax = 4.5^5 = 1845.28 and
// min(., 5) at rmax = 0.18^6 = 3.40e-5 (max(., 1) is never active on the rmax < 0.5 arm), abs at y_i = 0 or
// err_i = 0 (an err_i = 0 matters only when every err is 0: the DBL_MIN floor).
// Each case's random domain keeps every r_i inside one arm, >= 1 % from each threshold and clamp; the
// harness step is h_i ~ 6e-6 * domain magnitude, a relative change of r_i of at most ~1.2e-5, so 10h is
// ~1e-4 relative. Hand-chosen V1 points sit 0.2 %-3 % from a threshold, clamp or tie (>= 10h); V2/V3 add
// points on them (exact ties, rmax == 1.1 and 0.5 to the ulp, all-zero err, y_0 = 0).
// "unit" cases: eps_rel = 1e-6, |y_i| in [1, 2] with mixed signs; "cgs" cases: eps_rel = 1e-10, MAGRATHEA
// magnitudes (r ~ 6e8 cm, P ~ 1.2e11, T ~ 2400 K).

namespace {

using P = std::array<double, 7>;

auto forward_at(double e) {
    return [e](auto... x) {
        static_assert(sizeof...(x) == 7);
        using S = std::common_type_t<decltype(x)...>;
        const S a[7] = {x...};
        const S y[3] = {a[1], a[2], a[3]};
        const S err[3] = {a[4], a[5], a[6]};
        return rkf45_hnew(a[0], y, err, S(e));
    };
}

// Adjoint: the driver passes 7 ad<double>& then the ad<double>& output; pack y and err into the array
// parameters and unpack afterwards (struct copies carry .v and .a both ways; test code only).
auto adjoint_at(double e) {
    return [e](auto&... a) {
        static_assert(sizeof...(a) == 8);
        static_assert((std::is_same_v<std::remove_reference_t<decltype(a)>, aad::ad<double>> && ...));
        aad::ad<double>* p[8] = {&a...};
        aad::ad<double> y[3] = {*p[1], *p[2], *p[3]};
        aad::ad<double> err[3] = {*p[4], *p[5], *p[6]};
        rkf45_hnew_adj(*p[0], y, err, e, *p[7]);
        for (int i = 0; i < 3; ++i) { *p[1 + i] = y[i]; *p[4 + i] = err[i]; }
    };
}

struct rk_case {
    double eps_rel;
    aad::verify::spec<7> spec;
};

constexpr double D1u = 1e-6 * 1.0 + 1e-15;   // D_i at |y_i| = 1, eps_rel = 1e-6

std::vector<rk_case> cases() {
    std::vector<rk_case> c;
    // unit, keep arm: r_i in [0.51, 1.08]; V1 points either side of both thresholds (0.2 % away).
    c.push_back({1e-6, {"rkf45_hnew unit keep",
        {{0.01, 10.0}, {1.0, 2.0}, {-2.0, -1.0}, {1.0, 2.0}, {1.02e-6, 1.08e-6}, {-1.08e-6, -1.02e-6}, {1.02e-6, 1.08e-6}},
        {P{0.3, 1.0, -1.0, 1.0, 1.102e-6, -5e-7, 2e-7}, P{0.3, 1.0, -1.0, 1.0, 1.098e-6, -5e-7, 2e-7},
         P{2.0, 1.0, -1.0, 1.0, 0.502e-6, -3e-7, 1e-7}, P{2.0, 1.0, -1.0, 1.0, 0.498e-6, -3e-7, 1e-7},
         P{1.0, 1.0, -1.0, 1.0, -2e-7, 1.098e-6, 3e-7}, P{1.0, 1.0, -1.0, 1.0, 2e-7, -3e-7, -0.502e-6}},
        {P{0.3, 1.0, -1.0, 1.0, 1.1 * D1u, -5e-7, 2e-7}, P{2.0, 1.0, -1.0, 1.0, 0.5 * D1u, -3e-7, 1e-7},
         P{0.3, 1.0, -1.0, 1.0, 1.102e-6, -5e-7, 2e-7}, P{2.0, 1.0, -1.0, 1.0, 0.498e-6, -3e-7, 1e-7},
         P{1.0, 1.0, -1.0, 1.0, 8e-7, -8e-7, 6e-7}}}});
    // unit, decrease arm unclamped: r_i in [1.5, 8]; V1 points 0.5 % off the r0/r1 tie, r2 largest, small |y0|.
    c.push_back({1e-6, {"rkf45_hnew unit decrease",
        {{0.01, 10.0}, {1.0, 2.0}, {-2.0, -1.0}, {1.0, 2.0}, {3e-6, 8e-6}, {-8e-6, -3e-6}, {3e-6, 8e-6}},
        {P{0.5, 1.0, -1.0, 1.0, 4e-6, -4.02e-6, 1e-6}, P{0.5, 1.0, -1.0, 1.0, 4.02e-6, -4e-6, 1e-6},
         P{0.5, 1.0, -1.5, 1.2, 2e-6, -2e-6, -5e-6}, P{3.0, 0.05, -1.0, 1.0, 5e-6, -2e-6, 2e-6},
         P{3.0, -0.05, -1.0, 1.0, -5e-6, -2e-6, 2e-6}},
        {P{0.5, 1.0, -1.0, 1.0, 4e-6, -4e-6, 1e-6}, P{0.5, 1.0, -1.0, 1.0, 4e-6, -4e-6, 4e-6},
         P{0.5, 1.0, -1.0, 1.0, 4e-6, -4.02e-6, 1e-6}, P{3.0, -0.05, -1.0, 1.0, -5e-6, -2e-6, 2e-6}}}});
    // unit, decrease arm clamped at 0.2: rmax in [2500, 1e4]; V1 points at rmax 1800 (unclamped), 1900 (clamped).
    c.push_back({1e-6, {"rkf45_hnew unit decrease clamped",
        {{0.01, 10.0}, {1.0, 2.0}, {-2.0, -1.0}, {1.0, 2.0}, {5e-3, 1e-2}, {-1e-2, -5e-3}, {5e-3, 1e-2}},
        {P{1.0, 1.0, -1.0, 1.0, 1.8e-3, -1e-3, 5e-4}, P{1.0, 1.0, -1.0, 1.0, 1.9e-3, -1e-3, 5e-4}},
        {P{1.0, 1.0, -1.0, 1.0, 1.8e-3, -1e-3, 5e-4}, P{1.0, 1.0, -1.0, 1.0, 1.9e-3, -1e-3, 5e-4},
         P{1.0, 1.0, -1.0, 1.0, 1845.28125 * D1u, -1e-3, 5e-4}, P{1.0, 0.0, -1.0, 1.0, 1e-6, -2e-6, 2e-6}}}});
    // unit, increase arm unclamped: r_i in [5e-3, 0.4].
    c.push_back({1e-6, {"rkf45_hnew unit increase",
        {{0.01, 10.0}, {1.0, 2.0}, {-2.0, -1.0}, {1.0, 2.0}, {1e-8, 4e-7}, {-4e-7, -1e-8}, {1e-8, 4e-7}},
        {},
        {P{1.0, 1.0, -1.0, 1.0, 1e-7, -1e-7, 5e-8}}}});
    // unit, increase arm clamped at 5: rmax in [5e-7, 3e-5]; V1 points at rmax 3.3e-5 (clamped), 3.5e-5
    // (unclamped); V2/V3 add the DBL_MIN floor (all err zero) and one zero component.
    c.push_back({1e-6, {"rkf45_hnew unit increase clamped",
        {{0.01, 10.0}, {1.0, 2.0}, {-2.0, -1.0}, {1.0, 2.0}, {1e-12, 3e-11}, {-3e-11, -1e-12}, {1e-12, 3e-11}},
        {P{1.0, 1.0, -1.0, 1.0, 3.3e-11, -1e-11, 5e-12}, P{1.0, 1.0, -1.0, 1.0, 3.5e-11, -1e-11, 5e-12}},
        {P{1.0, 1.0, -1.0, 1.0, 3.3e-11, -1e-11, 5e-12}, P{1.0, 1.0, -1.0, 1.0, 3.5e-11, -1e-11, 5e-12},
         P{1.0, 1.0, -1.0, 1.0, 0.0, 0.0, 0.0}, P{1.0, 1.0, -1.0, 1.0, 0.0, -1e-11, 5e-12}}}});
    // cgs, three arms: D0 in [0.05, 0.07], D1 in [10, 14], D2 in [2e-7, 2.8e-7].
    c.push_back({1e-10, {"rkf45_hnew cgs decrease",
        {{1e-3, 1.0}, {5e8, 7e8}, {1e11, 1.4e11}, {2000.0, 2800.0}, {0.105, 0.4}, {-80.0, -21.0}, {4.2e-7, 1.6e-6}},
        {}, {}}});
    c.push_back({1e-10, {"rkf45_hnew cgs keep",
        {{1e-3, 1.0}, {5e8, 7e8}, {1e11, 1.4e11}, {2000.0, 2800.0}, {0.036, 0.054}, {-10.8, -7.2}, {1.44e-7, 2.16e-7}},
        {}, {}}});
    c.push_back({1e-10, {"rkf45_hnew cgs increase",
        {{1e-3, 1.0}, {5e8, 7e8}, {1e11, 1.4e11}, {2000.0, 2800.0}, {7e-4, 0.0175}, {-3.5, -0.14}, {2.8e-9, 7e-8}},
        {}, {}}});
    return c;
}

}  // namespace

TEST_CASE("V1 finite difference: rkf45_hnew") {
    for (const auto& c : cases()) ::aad::verify::v1(c.spec, forward_at(c.eps_rel), adjoint_at(c.eps_rel));
}
TEST_CASE("V2 dot-product: rkf45_hnew") {
    for (const auto& c : cases()) ::aad::verify::v2(c.spec, forward_at(c.eps_rel), adjoint_at(c.eps_rel));
}
TEST_CASE("V3 contract: rkf45_hnew") {
    for (const auto& c : cases()) ::aad::verify::v3(c.spec, forward_at(c.eps_rel), adjoint_at(c.eps_rel));
}
