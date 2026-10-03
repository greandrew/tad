// tests/adjoint/test_rkf45_hnew.cpp — V1/V2/V3 for rkf45_hnew (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierC/rkf45_hnew.hpp"
#include "src/adjoint/rkf45_hnew_adj.hpp"

#include <array>
#include <type_traits>

// rkf45_hnew(h, y[3], err[3], eps_rel): driver arguments (h, y0, y1, y2, err0, err1, err2); eps_rel is R7 and
// fixed per case in the wrapper lambdas. D_i = eps_rel |y_i| + 1e-15, r_i = |err_i| / D_i, rmax = max(DBL_MIN, r_i).
// Source branches (jumps in value): rmax > 1.1 (decrease), rmax < 0.5 (increase), else h unchanged.
// Library kinks: abs at y_i = 0 and err_i = 0; the max over r_i at ties; max(r, 0.2) at rmax = 4.5^5 ~ 1845.3
// (decrease arm); min(r, 5) at rmax = 0.18^6 ~ 3.4e-5 (increase arm); max(., 1) is never at a tie in the increase
// arm (r >= 0.9 / 0.5^(1/6) ~ 1.01).
// Each case's domain keeps every random point inside one arm, with a relative margin >= 0.3 in rmax from every
// threshold (V1 relative steps are <= 6e-6 · domain magnitude / |x|). Components alternate sign so both abs arms
// run. V1 extra points sit on either side of every threshold/kink at >= 10h; V2/V3 extras add ties, abs(0) and
// rmax == 0.5 exactly (the hold arm, predicate false on both tests).

namespace {

constexpr int N = 7;
using pt = std::array<double, N>;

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
        static_assert(sizeof...(a) == N + 1);
        static_assert((std::is_same_v<std::remove_reference_t<decltype(a)>, aad::ad<double>> && ...));
        aad::ad<double>* p[N + 1] = {&a...};
        aad::ad<double> y[3] = {*p[1], *p[2], *p[3]};
        aad::ad<double> e[3] = {*p[4], *p[5], *p[6]};
        rkf45_hnew_adj(*p[0], y, e, eps_rel, *p[N]);
        for (int i = 0; i < 3; ++i) { *p[1 + i] = y[i]; *p[4 + i] = e[i]; }
    };
}

struct hnew_case {
    double eps_rel;
    aad::verify::spec<N> s;
};

// decrease: y in [0.5, 3] (alternating sign), eps_rel 1e-10 -> D in [5e-11, 3e-10]; |err| in [6e-10, 1e-8]
// -> r in [2, 200], below the max(r, 0.2) kink at ~1845. Extras straddle that kink (rmax 1500 / 2500).
hnew_case make_decrease() {
    hnew_case c{1e-10, {"rkf45_hnew decrease", {{0.01, 5.0}, {0.5, 3.0}, {-3.0, -0.5}, {0.5, 3.0},
                                                 {-1e-8, -6e-10}, {6e-10, 1e-8}, {-1e-8, -6e-10}}, {}, {}}};
    const pt k_lo{0.7, 1.0, -1.0, 1.0, -1.5e-7, 1e-9, -2e-9};      // rmax ~ 1500: r ~ 0.208, unclipped
    const pt k_hi{0.7, 1.0, -1.0, 1.0, -2.5e-7, 1e-9, -2e-9};      // rmax ~ 2500: r ~ 0.188, clipped at 0.2
    const pt tie{1.3, 1.0, -1.0, 2.0, -2e-9, 2e-9, -1e-9};         // r0 == r1 (tie -> first argument)
    const pt y0{1.3, 1.0, -1.0, 0.0, -2e-9, 1e-9, -1e-13};         // y2 == 0: abs kink, D2 = 1e-15, r2 = 100
    c.s.v1_points = {k_lo, k_hi};
    c.s.v23_points = {k_lo, k_hi, tie, y0};
    return c;
}

// decrease, clipped: eps_rel 1e-6 -> D in [5e-7, 3e-6]; |err| in [1e-2, 1e-1] -> r >= 3333 > 1845.
hnew_case make_decrease_clipped() {
    hnew_case c{1e-6, {"rkf45_hnew decrease clipped", {{0.01, 5.0}, {-3.0, -0.5}, {0.5, 3.0}, {-3.0, -0.5},
                                                        {1e-2, 1e-1}, {-1e-1, -1e-2}, {1e-2, 1e-1}}, {}, {}}};
    const pt tie{2.0, -1.5, 1.5, -2.0, 3e-2, -3e-2, 1e-2};         // r0 == r1
    c.s.v23_points = {tie};
    return c;
}

// hold: y in [1, 1.2], eps_rel 1e-10 -> D in [1e-10, 1.2e-10]; |err| in [0.7e-10, 1e-10] -> r in [0.58, 1.0].
// Extras (y = +-1.1, D ~ 1.1e-10): rmax = 1.2 (decrease), 1.0 and 0.6 (hold), 0.45 (increase), all >= 0.05 from
// a threshold; V2/V3 also rmax == 0.5 exactly (0.5 * D0 / D0 is exact: hold arm) and near 1.1 (1.1 * D0 / D0).
hnew_case make_hold() {
    hnew_case c{1e-10, {"rkf45_hnew hold", {{0.01, 5.0}, {1.0, 1.2}, {-1.2, -1.0}, {1.0, 1.2},
                                             {0.7e-10, 1e-10}, {-1e-10, -0.7e-10}, {0.7e-10, 1e-10}}, {}, {}}};
    const double D0 = 1e-10 * 1.1 + 1e-15;
    const pt dec{0.3, 1.1, -1.1, 1.1, 1.2 * D0, -0.5e-10, 0.3e-10};
    const pt hold_hi{0.3, 1.1, -1.1, 1.1, 1.0 * D0, -0.5e-10, 0.3e-10};
    const pt hold_lo{0.3, 1.1, -1.1, 1.1, 0.6 * D0, -0.5e-10, 0.3e-10};
    const pt inc{0.3, 1.1, -1.1, 1.1, 0.45 * D0, -0.2e-10, 0.1e-10};
    const pt at_half{0.3, 1.1, -1.1, 1.1, 0.5 * D0, -0.2e-10, 0.1e-10};
    const pt at_1p1{0.3, 1.1, -1.1, 1.1, 1.1 * D0, -0.5e-10, 0.3e-10};
    const pt tie{0.3, 1.1, -1.1, 1.1, 0.8 * D0, -0.8 * D0, 0.3e-10};   // r0 == r1
    c.s.v1_points = {dec, hold_hi, hold_lo, inc};
    c.s.v23_points = {dec, hold_hi, hold_lo, inc, at_half, at_1p1, tie};
    return c;
}

// increase: y as in decrease, eps_rel 1e-10; |err| in [1e-13, 2e-11] -> r in [3.3e-4, 0.4], above the min(r, 5)
// kink at ~3.4e-5. V2/V3 also err == 0 (rmax = DBL_MIN, clipped at 5) and a tie.
hnew_case make_increase() {
    hnew_case c{1e-10, {"rkf45_hnew increase", {{0.01, 5.0}, {0.5, 3.0}, {-3.0, -0.5}, {0.5, 3.0},
                                                 {-2e-11, -1e-13}, {1e-13, 2e-11}, {-2e-11, -1e-13}}, {}, {}}};
    const pt zero{0.7, 1.0, -1.0, 1.0, 0.0, 0.0, 0.0};                // rmax = DBL_MIN; abs(0) on every err
    const pt tie{0.7, 1.0, -1.0, 2.0, -5e-12, 5e-12, -1e-12};         // r0 == r1
    c.s.v23_points = {zero, tie};
    return c;
}

// increase, clipped: y in [1, 1.2], eps_rel 1e-10 -> D in [1e-10, 1.2e-10]; |err| in [1e-15, 3e-15] -> r in
// [8.3e-6, 3e-5], below the min(r, 5) kink at ~3.4e-5 (r clipped at 5). The err domain magnitude matches the kink
// (h ~ 1.8e-20), so the extras straddling it (rmax 6e-5 unclipped / 1.5e-5 clipped) sit at >> 10h.
hnew_case make_increase_clipped() {
    hnew_case c{1e-10, {"rkf45_hnew increase clipped", {{0.01, 5.0}, {1.0, 1.2}, {-1.2, -1.0}, {1.0, 1.2},
                                                         {-3e-15, -1e-15}, {1e-15, 3e-15}, {-3e-15, -1e-15}}, {}, {}}};
    const pt k_hi{0.7, 1.0, -1.0, 1.0, -6e-15, 4e-15, -2e-15};       // rmax ~ 6e-5: r ~ 4.54, unclipped
    const pt k_lo{0.7, 1.0, -1.0, 1.0, -1.5e-15, 1.2e-15, -1e-15};   // rmax ~ 1.5e-5: r ~ 5.7, clipped at 5
    c.s.v1_points = {k_hi, k_lo};
    c.s.v23_points = {k_hi, k_lo};
    return c;
}

// absolute-tolerance dominated: y in [1e-6, 1e-5], eps_rel 1e-10 -> eps_rel |y| in [1e-16, 1e-15] ~ eps_abs,
// D in [1.1e-15, 2e-15]; |err| in [1e-17, 5e-16] -> r in [5e-3, 0.455] (increase arm). V2/V3: y == 0 (abs kink).
hnew_case make_abs_tol() {
    hnew_case c{1e-10, {"rkf45_hnew abs tol", {{0.01, 5.0}, {1e-6, 1e-5}, {-1e-5, -1e-6}, {1e-6, 1e-5},
                                                {-5e-16, -1e-17}, {1e-17, 5e-16}, {-5e-16, -1e-17}}, {}, {}}};
    const pt y_zero{0.7, 0.0, -3e-6, 0.0, -3e-16, 2e-16, -1e-16};
    c.s.v23_points = {y_zero};
    return c;
}

const hnew_case cases[] = {make_decrease(), make_decrease_clipped(), make_hold(), make_increase(), make_increase_clipped(),
                            make_abs_tol()};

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
