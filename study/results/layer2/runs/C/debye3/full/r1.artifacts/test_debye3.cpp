// tests/adjoint/test_debye3.cpp — V1/V2/V3 for debye3 (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierC/debye3.hpp"
#include "src/adjoint/debye3_adj.hpp"

// debye3(x): GSL's D3 in four regions, switched at x_series = 2·sqrt2·sqrt(eps) ≈ 4.21e-8, x = 4,
// x_expsum = -(ln 2 + ln eps) ≈ 35.3505 and xcut = -ln(DBL_MIN) ≈ 708.396 (recorded bools, R4); x < 0 is
// NaN (domain error, not tested: V3 cannot compare NaN values). The V1 step is domain-scaled,
// h = eps^(1/3)·max(|x|, D), so one domain [0, 1000] would give h ≈ 6e-3, wider than the whole series
// region: every region gets its own spec, with D chosen so that h is small enough for its boundaries.
// - small  [0, 2.5e-4]: h ≈ 1.5e-9, 10h ≈ 1.5e-8. Series point x = 2.1e-8 sits ≥ 2.1e-8 from 0 and from
//   x_series; x = 1e-7 is a Chebyshev point 5.8e-8 above x_series. (Series FD round-off ≈ eps/h ≈ 7e-8.)
// - cheb   [1e-3, 3.99]: h ≈ 2.4e-5; hi is 0.01 (≈ 400h) below the switch at 4.
// - expsum [4.01, 35.3]: h ≈ 2.1e-4, 10h ≈ 2.1e-3. The term count n = min(177, ⌊xcut/x⌋) is a recorded
//   loop count (R5); a change of n adds or drops a term of size ≈ e^{-xcut} ≈ 1e-308, far below V1's
//   resolution, so it is not a kink (§9) and x = xcut/50 (on a change of n) is a V1 point too.
//   x = 4.0022 (10.4h above 4) has n = 177 = nexp_max (cap and floor coincide).
// - asym   [36, 700]: h ≈ 4.2e-3, 10h ≈ 0.042; x = 35.5 is 0.15 above x_expsum, 700 is 8.4 below xcut.
// - far    [709, 1000]: h ≈ 6.1e-3; x = 708.5 is 0.10 (≈ 17h) above xcut.
// V2/V3 points sit exactly on every switch (0, x_series, 4, x_expsum, xcut), on the n cap (4.001) and on
// changes of n (xcut/k); the adjoint takes the arm the forward takes there (same predicates, from .v).
namespace {

constexpr double x_series = 2.0 * 1.41421356237309504880168872421 * 1.4901161193847656e-08;
constexpr double x_expsum = -(0.69314718055994530942 + (-3.6043653389117154e+01));
constexpr double xcut = -(-7.0839641853226408e+02);

auto fwd() { return [](auto... x) { return debye3(x...); }; }
auto adj_fn() { return [](auto&... a) { debye3_adj(a...); }; }

const aad::verify::spec<1> small_spec{
    "debye3 small",
    {{0.0, 2.5e-4}},
    {{2.1e-8}, {1e-7}, {1e-5}},                               // V1 extra points
    {{0.0}, {2.1e-8}, {x_series}, {1e-7}, {1e-5}},            // V2/V3 extra points, incl. on the switches
};

const aad::verify::spec<1> cheb_spec{
    "debye3 cheb",
    {{1e-3, 3.99}},
    {{0.5}, {1.0}, {2.0}, {2.8284271247461903}, {3.9}},     // V1 extra points (2.83: t = 0)
    {{0.5}, {2.0}, {2.8284271247461903}, {3.9}, {4.0}},     // V2/V3 extra points, incl. on x = 4
};

const aad::verify::spec<1> expsum_spec{
    "debye3 expsum",
    {{4.01, 35.3}},
    {{4.0022}, {4.1}, {10.0}, {xcut / 50.0}, {20.0}, {35.0}},                        // V1 extra points
    {{4.0 + 1e-12}, {4.001}, {4.0022}, {xcut / 177.0}, {xcut / 100.0}, {xcut / 50.0}, {20.0},
     {35.0}, {x_expsum - 1e-12}},                                                    // V2/V3 extra points
};

const aad::verify::spec<1> asym_spec{
    "debye3 asym",
    {{36.0, 700.0}},
    {{35.5}, {100.0}, {700.0}},                              // V1 extra points
    {{x_expsum}, {35.5}, {100.0}, {700.0}},                  // V2/V3 extra points, incl. on x_expsum
};

const aad::verify::spec<1> far_spec{
    "debye3 far",
    {{709.0, 1000.0}},
    {{708.5}, {800.0}, {1000.0}},                            // V1 extra points
    {{xcut}, {708.5}, {1000.0}},                             // V2/V3 extra points, incl. on xcut
};

}  // namespace

TEST_CASE("V1 finite difference: debye3") {
    for (const auto* s : {&small_spec, &cheb_spec, &expsum_spec, &asym_spec, &far_spec}) {
        ::aad::verify::v1(*s, fwd(), adj_fn());
    }
}
TEST_CASE("V2 dot-product: debye3") {
    for (const auto* s : {&small_spec, &cheb_spec, &expsum_spec, &asym_spec, &far_spec}) {
        ::aad::verify::v2(*s, fwd(), adj_fn());
    }
}
TEST_CASE("V3 contract: debye3") {
    for (const auto* s : {&small_spec, &cheb_spec, &expsum_spec, &asym_spec, &far_spec}) {
        ::aad::verify::v3(*s, fwd(), adj_fn());
    }
}
