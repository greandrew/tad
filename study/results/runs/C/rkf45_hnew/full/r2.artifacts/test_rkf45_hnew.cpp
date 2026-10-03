// tests/adjoint/test_rkf45_hnew.cpp — V1/V2/V3 for rkf45_hnew (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierC/rkf45_hnew.hpp"
#include "src/adjoint/rkf45_hnew_adj.hpp"

#include <array>
#include <type_traits>

// rkf45_hnew(h, y[3], err[3], eps_rel): D_i = eps_rel |y_i| + 1e-15, r_i = |err_i| / D_i,
// rmax = max(DBL_MIN, r_0, r_1, r_2); rmax > 1.1: h max(0.9 rmax^(-1/5), 0.2); rmax < 0.5:
// h max(min(0.9 rmax^(-1/6), 5), 1); otherwise h. The differentiated arguments are h, y[3], err[3]
// (flattened: h, y0, y1, y2, e0, e1, e2); eps_rel is a tolerance (R7), fixed per case in the wrappers.
// Kinks: the branch thresholds rmax = 1.1 and 0.5, the selects of the running maximum (r_i ties), the
// shrink limit 0.9 r^(-1/5) = 0.2 (r = 4.5^5 ~ 1845.3), the growth limit 0.9 r^(-1/6) = 5 (r = 0.18^6
// ~ 3.401e-5; the growth floor 1 is never active since r < 0.5 gives 0.9 r^(-1/6) > 1.01), and abs at 0.
// Each case pins one arm: its domain keeps one r_i dominant, every threshold far away, and every y_i and
// err_i of one sign (signs vary between components so both abs arms are covered). Hand-chosen V1 points
// sit >= 10h from a threshold on either side (another dominant component, or the neighbouring arm); ties
// and exact thresholds (r_i equal, rmax at 1.1 / 0.5, all errors zero -> rmax = DBL_MIN) are V2/V3 only.
// Two cases use MAGRATHEA's cgs magnitudes and eps_rel = 1e-12 (neighbourhoods of golden rows of
// tests/primal/test_rkf45_hnew.cpp).

namespace {

using pt = std::array<double, 7>;

struct hnew_case {
    const char* name;
    double eps_rel;
    aad::verify::range domain[7];
    std::vector<pt> v1;
    std::vector<pt> v23;
};

auto forward_at(double eps_rel) {
    return [eps_rel](auto h, auto y0, auto y1, auto y2, auto e0, auto e1, auto e2) {
        using S = std::common_type_t<decltype(h), decltype(y0), decltype(e0)>;
        const S y[3] = {S(y0), S(y1), S(y2)};
        const S e[3] = {S(e0), S(e1), S(e2)};
        return rkf45_hnew(S(h), y, e, S(eps_rel));
    };
}

// The driver passes 7 ad<double>& inputs then the ad<double>& output; pack y and err into the array
// parameters and unpack afterwards (struct copies carry .v and .a both ways; test code only).
auto adjoint_at(double eps_rel) {
    return [eps_rel](aad::ad<double>& h, aad::ad<double>& y0, aad::ad<double>& y1, aad::ad<double>& y2,
                     aad::ad<double>& e0, aad::ad<double>& e1, aad::ad<double>& e2, aad::ad<double>& out) {
        aad::ad<double> y[3] = {y0, y1, y2};
        aad::ad<double> e[3] = {e0, e1, e2};
        rkf45_hnew_adj(h, y, e, eps_rel, out);
        y0 = y[0]; y1 = y[1]; y2 = y[2];
        e0 = e[0]; e1 = e[1]; e2 = e[2];
    };
}

aad::verify::spec<7> make_spec(const hnew_case& c) {
    aad::verify::spec<7> s{c.name, {}, c.v1, c.v23};
    for (int i = 0; i < 7; ++i) s.domain[i] = c.domain[i];
    return s;
}

const hnew_case cases[] = {
    // rmax = r0 in [1.67, 4]: shrink, 0.9 r^(-1/5) in [0.68, 0.81] (limit 0.2 inactive).
    {"rkf45_hnew decrease", 1e-6,
     {{0.5, 2.0}, {1.0, 1.2}, {-2.0, -1.0}, {0.5, 1.0}, {2e-6, 4e-6}, {1e-7, 2e-7}, {-1e-7, -5e-8}},
     {{1.0, 1.0, -1.5, 0.8, 1.102e-6, 1e-7, -5e-8},      // r0 = 1.102, just above the threshold
      {1.3, 1.1, -1.5, 0.8, 1e-7, 3e-6, -5e-8},          // r1 = 2 dominant
      {0.7, 1.1, -1.5, 0.8, 1e-7, 1e-7, -2e-6}},         // r2 = 2.5 dominant, err2 < 0
     {{1.0, 1.0, -1.0, 1.0, 2e-6, 2e-6, -2e-6},          // r0 = r1 = r2 = 2: ties in the maximum
      {1.0, 1.0, -1.5, 0.8, 1.1e-6, 1e-7, -5e-8}}},      // rmax ~ 1.1: on the threshold
    // rmax = r0 in [2500, 5000]: shrink limited to 0.2.
    {"rkf45_hnew decrease limited", 1e-6,
     {{0.5, 2.0}, {1.0, 1.2}, {-2.0, -1.0}, {0.5, 1.0}, {3e-3, 5e-3}, {1e-7, 2e-7}, {-1e-7, -5e-8}},
     {{1.0, 1.0, -1.5, 0.8, 1.864e-3, 1e-7, -5e-8},      // r0 = 1864, 0.9 r^(-1/5) = 0.198: limited
      {1.0, 1.0, -1.5, 0.8, 1.826e-3, 1e-7, -5e-8}},     // r0 = 1826, 0.9 r^(-1/5) = 0.202: not limited
     {{1.0, 1.0, -1.5, 0.8, 1.8452817e-3, 1e-7, -5e-8}}},  // on the limit
    // rmax = r0 in [0.6, 1.0]: h unchanged.
    {"rkf45_hnew unchanged", 1e-6,
     {{0.5, 2.0}, {1.0, 1.2}, {-2.0, -1.0}, {0.5, 1.0}, {0.72e-6, 1.0e-6}, {1e-8, 5e-8}, {-5e-8, -1e-8}},
     {{1.0, 1.0, -1.5, 0.8, 0.502e-6, 1e-8, -1e-8},      // r0 = 0.502, just above 0.5
      {1.0, 1.0, -1.5, 0.8, 1.098e-6, 1e-8, -1e-8},      // r0 = 1.098, just below 1.1
      {1.0, 1.0, -1.5, 0.8, 1e-8, 1.2e-6, -1e-8}},       // r1 = 0.8 dominant
     {{1.0, 1.0, -1.5, 0.8, 0.5e-6, 1e-8, -1e-8},        // on the lower threshold
      {1.0, 1.0, -1.5, 0.8, 1.1e-6, 1e-8, -1e-8}}},      // on the upper threshold
    // rmax = r0 in [0.0167, 0.25]: grow, 0.9 r^(-1/6) in [1.13, 1.78].
    {"rkf45_hnew increase", 1e-6,
     {{0.5, 2.0}, {1.0, 1.2}, {-2.0, -1.0}, {0.5, 1.0}, {2e-8, 2.5e-7}, {1e-10, 1e-9}, {-1e-9, -1e-10}},
     {{1.0, 1.0, -1.5, 0.8, 0.498e-6, 1e-9, -1e-9},      // r0 = 0.498, just below 0.5
      {1.0, 1.0, -1.5, 0.8, 1e-9, 3e-7, -1e-9},          // r1 = 0.2 dominant
      {1.0, 1.0, -1.5, 0.8, 1e-9, 1e-9, -2.4e-7}},       // r2 = 0.3 dominant, err2 < 0
     {{1.0, 1.0, -1.0, 1.0, 1e-7, 1e-7, 1e-7}}},         // r0 = r1 = r2: ties in the maximum
    // rmax = r0 in [8.3e-6, 2e-5] > r1, r2 <= 2e-6: growth limited to 5.
    {"rkf45_hnew increase limited", 1e-6,
     {{0.5, 2.0}, {1.0, 1.2}, {-2.0, -1.0}, {0.5, 1.0}, {1e-11, 2e-11}, {1e-13, 1e-12}, {-1e-12, -1e-13}},
     {{1.0, 1.0, -1.5, 0.8, 3.45e-11, 1e-13, -1e-13},    // r0 = 3.45e-5, 0.9 r^(-1/6) = 4.99: not limited
      {1.0, 1.0, -1.5, 0.8, 3.35e-11, 1e-13, -1e-13}},   // r0 = 3.35e-5, 0.9 r^(-1/6) = 5.01: limited
     {{1.0, 1.0, -1.5, 0.8, 0.0, 0.0, 0.0},              // all errors zero: rmax = DBL_MIN
      {1.0, 1.0, -1.5, 0.8, 3.4012224e-11, 1e-13, -1e-13}}},  // on the limit
    // MAGRATHEA-like shrink (golden rows 107-109): r0 in [71, 140] > r2 in [22, 33] > r1 in [14, 25].
    {"rkf45_hnew cgs decrease", 1e-12,
     {{1e21, 5e21}, {5e8, 7e8}, {1.2e12, 1.4e12}, {1500.0, 1800.0}, {0.05, 0.07}, {20.0, 30.0}, {-5e-8, -4e-8}},
     {{2.5e21, 6.1e8, 1.3e12, 1650.0, 0.0061, 130.0, -4.95e-8}},   // golden row 108: r1 = 100 dominant
     {}},
    // MAGRATHEA-like growth (golden row 3): r0 in [0.167, 0.4] > r1, r2 ~ 1e-2.
    {"rkf45_hnew cgs increase", 1e-12,
     {{5e21, 5e22}, {2e7, 3e7}, {3.9e12, 4.1e12}, {590.0, 600.0}, {5e-6, 8e-6}, {0.03, 0.04}, {1.5e-12, 1.6e-12}},
     {{2.2978666840137774e+22, 24876689.53814676, 3974905523113.4971, 595.17362098950571,
       1.1383548070648843e-05, 0.037123347410127239, 1.5751253063814225e-12}},   // golden row 3
     {}},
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
