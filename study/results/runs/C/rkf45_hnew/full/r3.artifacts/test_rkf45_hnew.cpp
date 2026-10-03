// tests/adjoint/test_rkf45_hnew.cpp — V1/V2/V3 for rkf45_hnew (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierC/rkf45_hnew.hpp"
#include "src/adjoint/rkf45_hnew_adj.hpp"

#include <type_traits>

// rkf45_hnew(h, y[3], err[3], eps_rel): driver arguments (h, y0, y1, y2, e0, e1, e2); eps_rel is not
// differentiated (R7) and is fixed at 1e-10 (a MAGRATHEA-sized tolerance) in the wrapper lambdas.
// D_i = eps_rel |y_i| + 1e-15, r_i = |e_i| / D_i, rmax = max(DBL_MIN, r_0, r_1, r_2).
// Kinks: the source branches rmax > 1.1 (decrease) / rmax < 0.5 (increase) / else h (value jumps);
// the selects max(r_dec, 0.2) at rmax = 4.5^5 ~ 1845.28, min(r_inc, 5) at rmax = 0.18^6 ~ 3.40e-5
// (max(., 1) is never active: r_inc > 0.9 * 0.5^(-1/6) > 1), the max over the r_i (ties), and abs at
// y_i = 0, e_i = 0. One spec per arm; each spec's domain keeps rmax inside the arm and one r_i dominant
// by a factor >= 2 (the V1 steps are ~6e-6 relative to the domain magnitude, far below every margin).
// Signs of y and e vary between components so both abs arms are exercised. Hand-chosen V1 points move
// the dominant component (still >= 10h from every kink); V2/V3 points sit on the thresholds, on ties,
// on y_i = 0 and on e_i = 0 (rmax = DBL_MIN when all errors vanish).
namespace {

constexpr double eps_rel = 1e-10;

using pt = std::array<double, 7>;

// decrease, unclamped: r0 in [5.5, 100] dominant, r1, r2 <= 0.5
const aad::verify::spec<7> spec_dec{
    "rkf45_hnew decrease",
    {{0.01, 10.0}, {1.0, 2.0}, {-2.0, -1.0}, {1.0, 2.0}, {1.1e-9, 1e-8}, {1e-11, 5e-11}, {-5e-11, -1e-11}},
    {pt{1.0, 1.5, -1.5, 1.5, 1e-11, -3e-9, -2e-11},      // r1 = 20 dominant
     pt{2.0, -1.2, 1.7, 0.8, 2e-11, 1e-11, -5e-9},       // r2 = 62.5 dominant
     pt{0.3, 1.0, -1.0, 1.0, 1.2e-10, 1e-11, -1e-11}},   // r0 = 1.2, just above the 1.1 threshold
    {pt{1.0, 1.5, 1.5, 1.5, 3e-9, 3e-9, 1e-11},          // tie r0 == r1
     pt{1.0, 1.5, -1.5, 1.5, 3e-9, -3e-9, 1e-11},        // tie r0 == r1 through both abs arms
     pt{1.0, 0.0, 1.0, 1.0, 1e-14, 1e-11, 1e-11},        // y0 = 0: D0 = 1e-15, r0 = 10
     pt{1.0, 1.0, 1.0, 1.0, 5e-9, 0.0, 0.0},             // e1 = e2 = 0
     pt{1.0, 1.0, 1.0, 1.0, 1.100011e-10, 1e-11, 1e-11}},// rmax ~ 1.1
};

// decrease, clamped at 0.2: r2 >= 5000 dominant
const aad::verify::spec<7> spec_dec_clamp{
    "rkf45_hnew decrease clamped",
    {{0.01, 10.0}, {1.0, 2.0}, {-2.0, -1.0}, {1.0, 2.0}, {1e-11, 5e-11}, {-5e-11, -1e-11}, {1e-6, 1e-5}},
    {pt{3.0, 1.5, -1.5, 1.5, 1e-5, 1e-11, 1e-11},        // r0 dominant, clamped
     pt{0.5, 1.0, 1.0, 1.0, 1e-7, 1e-11, 1e-11}},        // r0 = 1000, unclamped (r_dec ~ 0.227)
    {pt{1.0, 1.0, 1.0, 1.0, 1.8452997028e-7, 1e-11, 1e-11},   // rmax ~ 4.5^5: r_dec ~ 0.2
     pt{1.0, 1.0, 1.0, 1.0, 1e-11, 1e-11, 1e-5}},
};

// increase, unclamped: r1 in [2e-3, 0.2] dominant, r0, |r2| <= 1e-3
const aad::verify::spec<7> spec_inc{
    "rkf45_hnew increase",
    {{0.01, 10.0}, {1.0, 2.0}, {-2.0, -1.0}, {1.0, 2.0}, {1e-15, 1e-13}, {-2e-11, -4e-13}, {-1e-13, 1e-13}},
    {pt{0.5, 1.2, -1.3, 1.1, 3e-11, -1e-14, 1e-14},      // r0 = 0.25 dominant
     pt{1.0, 1.0, 1.0, 1.0, 1e-14, 1e-14, -4.5e-11}},    // r2 = 0.45, below the 0.5 threshold
    {pt{1.0, 1.0, 1.0, 1.0, 1e-14, 5.00005e-11, 1e-14},  // rmax ~ 0.5
     pt{1.0, 1.5, -1.5, 1.5, 1e-11, 1e-11, -1e-11},      // three-way tie
     pt{1.0, 0.0, 0.0, 0.0, 1e-16, -2e-16, 0.0}},        // y = 0: D_i = 1e-15, r1 = 0.2; e2 = 0
};

// increase, clamped at 5: r0 in [1e-7, 1e-5] dominant (below 0.18^6), r1, r2 <= 5e-8
const aad::verify::spec<7> spec_inc_clamp{
    "rkf45_hnew increase clamped",
    {{0.01, 10.0}, {1.0, 2.0}, {-2.0, -1.0}, {1.0, 2.0}, {2e-17, 1e-15}, {-5e-18, 5e-18}, {1e-18, 5e-18}},
    {pt{2.0, 1.0, 1.0, 1.0, 1e-18, 3e-16, 1e-18}},       // r1 dominant
    {pt{1.0, 1.0, 1.0, 1.0, 0.0, 0.0, 0.0},              // all errors 0: rmax = DBL_MIN
     pt{1.0, 1.0, 1.0, 1.0, 3.40125641e-15, 0.0, 0.0}},  // rmax ~ 0.18^6: r_inc ~ 5
};

// accept (h unchanged): r0 in [0.636, 0.95] dominant
const aad::verify::spec<7> spec_accept{
    "rkf45_hnew accept",
    {{0.01, 10.0}, {1.0, 1.1}, {-2.0, -1.0}, {1.0, 2.0}, {7e-11, 9.5e-11}, {1e-11, 5e-11}, {-5e-11, -1e-11}},
    {pt{1.0, 1.0, 1.0, 1.0, 1e-11, 1e-11, -1.05e-10}},   // r2 = 1.05 dominant
    {pt{1.0, 1.0, 1.0, 1.0, 1.100011e-10, 1e-11, 1e-11}, // rmax ~ 1.1
     pt{1.0, 1.0, 1.0, 1.0, 5.00005e-11, 1e-11, 1e-11}}, // rmax ~ 0.5
};

auto forward() {
    return [](auto h, auto y0, auto y1, auto y2, auto e0, auto e1, auto e2) {
        using S = std::common_type_t<decltype(h), decltype(y0), decltype(e0)>;
        const S y[3] = {y0, y1, y2};
        const S e[3] = {e0, e1, e2};
        return rkf45_hnew(h, y, e, S(eps_rel));
    };
}

// Adjoint: the driver passes 7 ad<double>& inputs then the ad<double>& output; pack y and err into
// the array parameters and unpack afterwards (struct copies carry .v and .a both ways; test code only).
auto adjoint() {
    return [](auto&... a) {
        static_assert(sizeof...(a) == 8);
        static_assert((std::is_same_v<std::remove_reference_t<decltype(a)>, aad::ad<double>> && ...));
        aad::ad<double>* p[8] = {&a...};
        aad::ad<double> y[3];
        aad::ad<double> e[3];
        for (int i = 0; i < 3; ++i) { y[i] = *p[1 + i]; e[i] = *p[4 + i]; }
        rkf45_hnew_adj(*p[0], y, e, eps_rel, *p[7]);
        for (int i = 0; i < 3; ++i) { *p[1 + i] = y[i]; *p[4 + i] = e[i]; }
    };
}

}  // namespace

TEST_CASE("V1 finite difference: rkf45_hnew") {
    ::aad::verify::v1(spec_dec, forward(), adjoint());
    ::aad::verify::v1(spec_dec_clamp, forward(), adjoint());
    ::aad::verify::v1(spec_inc, forward(), adjoint());
    ::aad::verify::v1(spec_inc_clamp, forward(), adjoint());
    ::aad::verify::v1(spec_accept, forward(), adjoint());
}
TEST_CASE("V2 dot-product: rkf45_hnew") {
    ::aad::verify::v2(spec_dec, forward(), adjoint());
    ::aad::verify::v2(spec_dec_clamp, forward(), adjoint());
    ::aad::verify::v2(spec_inc, forward(), adjoint());
    ::aad::verify::v2(spec_inc_clamp, forward(), adjoint());
    ::aad::verify::v2(spec_accept, forward(), adjoint());
}
TEST_CASE("V3 contract: rkf45_hnew") {
    ::aad::verify::v3(spec_dec, forward(), adjoint());
    ::aad::verify::v3(spec_dec_clamp, forward(), adjoint());
    ::aad::verify::v3(spec_inc, forward(), adjoint());
    ::aad::verify::v3(spec_inc_clamp, forward(), adjoint());
    ::aad::verify::v3(spec_accept, forward(), adjoint());
}
