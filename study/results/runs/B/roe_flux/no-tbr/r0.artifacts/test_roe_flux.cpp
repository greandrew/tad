// tests/adjoint/test_roe_flux.cpp — V1/V2/V3 for roe_flux (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierB/roe_flux.hpp"
#include "src/adjoint/roe_flux_adj.hpp"

#include <type_traits>

// roe_flux(qL[3], qR[3], F[3]): six differentiated pure inputs (rho, u, p left and right) and three pure output
// slots. The `_io` drivers take a flat argument list: arguments 0-2 are qL, 3-5 qR, 6-8 the F slots (io mask
// true); the lambdas pack them into C arrays for the call and unpack afterwards. The F slots are written once and
// never read, so their pre-state is ignored (domain [0, 1] is arbitrary) and their adjoint on exit is 0.
// Kinks: abs(ut) (s2) at ut = 0, and the Harten switches |l1| >= delta (b1), |l3| >= delta (b3) (C1 there, but
// the second derivative jumps, so V1 keeps >= 10h away).
// Random domain: rho in [0.5, 2], u in [0.1, 0.5], p in [1, 2]. Then H >= 1.4 p / (0.4 rho) >= 1.75 and, ut being a
// convex combination of uL, uR, ct^2 = 0.4 (Ht - ut^2/2) >= 0.7 (Jensen), so ct >= 0.837 and ut in [0.1, 0.5]:
// |l1| - delta = 0.8 ct - ut >= 0.169, l3 > 0 far above delta, ut >= 0.1 from the abs kink; 10h <= 1.2e-4.
// Hand-chosen V1 points (all predicates >= 10h from flipping) exercise the other arms; V2/V3 add points on the flips.
static const aad::verify::io_spec<9> roe_flux_spec{
    "roe_flux",
    {false, false, false, false, false, false, true, true, true},
    {{0.5, 2.0}, {0.1, 0.5}, {1.0, 2.0}, {0.5, 2.0}, {0.1, 0.5}, {1.0, 2.0},
     {0.0, 1.0}, {0.0, 1.0}, {0.0, 1.0}},
    {   // V1 extra points (rhoL, uL, pL, rhoR, uR, pR, F slots ignored)
        {1.0, 1.0, 1.0, 0.8, 1.2, 0.7, 0, 0, 0},        // left transonic: l1 = -0.054, delta = 0.230, b1 false (fix arm)
        {1.0, 1.2, 1.0, 0.8, 1.3, 0.7, 0, 0, 0},        // l1 = +0.099, delta = 0.230, b1 false with l1 > 0
        {0.8, -1.2, 0.7, 1.0, -1.0, 1.0, 0, 0, 0},      // mirror: l3 = +0.054, b3 false (fix arm), ut < 0
        {1.0, 2.5, 1.0, 0.9, 2.6, 0.8, 0, 0, 0},        // supersonic right-going: l1 = 1.40 > 0, b1 true
        {0.9, -2.6, 0.8, 1.0, -2.5, 1.0, 0, 0, 0},      // supersonic left-going: l3 < 0, b3 true
        {1.5, -0.3, 1.8, 0.6, -0.2, 1.1, 0, 0, 0},      // subsonic, ut = -0.26 (abs(l2) negative arm)
        {1.0, 0.05, 1.0, 0.125, 0.0, 0.1, 0, 0, 0},     // Sod-like jump, ut = 0.037 >> 10h
    },
    {   // V2/V3 extra points
        {1.0, 1.0, 1.0, 0.8, 1.2, 0.7, 0, 0, 0},
        {1.0, 1.2, 1.0, 0.8, 1.3, 0.7, 0, 0, 0},
        {0.8, -1.2, 0.7, 1.0, -1.0, 1.0, 0, 0, 0},
        {1.0, 2.5, 1.0, 0.9, 2.6, 0.8, 0, 0, 0},
        {0.9, -2.6, 0.8, 1.0, -2.5, 1.0, 0, 0, 0},
        {1.5, -0.3, 1.8, 0.6, -0.2, 1.1, 0, 0, 0},
        {1.0, 0.05, 1.0, 0.125, 0.0, 0.1, 0, 0, 0},
        {1.0, 0.3, 1.0, 1.0, -0.3, 1.5, 0, 0, 0},       // ut = 0 exactly: on the abs(l2) kink
        {1.0, 0.0, 1.0, 0.125, 0.0, 0.1, 0, 0, 0},      // Sod: ut = 0 exactly
        {1.4, 0.8, 1.0, 1.4, 0.8, 1.0, 0, 0, 0},        // ct = 1, |l1| = delta up to rounding: on the b1 flip
        {1.4, -0.8, 1.0, 1.4, -0.8, 1.0, 0, 0, 0},      // |l3| = delta up to rounding: on the b3 flip
    },
};

// Forward on double / dual<double> / long double: pack the flat slots into the array parameters, call, unpack F.
static constexpr auto roe_flux_flat = [](auto& a0, auto&... rest) {
    static_assert(sizeof...(rest) == 8);
    using S = std::remove_reference_t<decltype(a0)>;
    S* p[9] = {&a0, &rest...};
    S qL[3], qR[3], F[3];
    for (int i = 0; i < 3; ++i) qL[i] = *p[i];
    for (int i = 0; i < 3; ++i) qR[i] = *p[3 + i];
    for (int i = 0; i < 3; ++i) F[i] = *p[6 + i];
    roe_flux(qL, qR, F);
    for (int i = 0; i < 3; ++i) *p[6 + i] = F[i];
};

// Adjoint: the same packing on ad<double> (struct copies carry .v and .a both ways; test code only).
static constexpr auto roe_flux_adj_flat = [](aad::ad<double>& a0, auto&... rest) {
    static_assert(sizeof...(rest) == 8);
    static_assert((std::is_same_v<std::remove_reference_t<decltype(rest)>, aad::ad<double>> && ...));
    aad::ad<double>* p[9] = {&a0, &rest...};
    aad::ad<double> qL[3], qR[3], F[3];
    for (int i = 0; i < 3; ++i) qL[i] = *p[i];
    for (int i = 0; i < 3; ++i) qR[i] = *p[3 + i];
    for (int i = 0; i < 3; ++i) F[i] = *p[6 + i];
    roe_flux_adj(qL, qR, F);
    for (int i = 0; i < 3; ++i) *p[i] = qL[i];
    for (int i = 0; i < 3; ++i) *p[3 + i] = qR[i];
    for (int i = 0; i < 3; ++i) *p[6 + i] = F[i];
};

TEST_CASE("V1 finite difference: roe_flux") {
    ::aad::verify::v1_io(roe_flux_spec, roe_flux_flat, roe_flux_adj_flat);
}
TEST_CASE("V2 dot-product: roe_flux") {
    ::aad::verify::v2_io(roe_flux_spec, roe_flux_flat, roe_flux_adj_flat);
}
TEST_CASE("V3 contract: roe_flux") {
    ::aad::verify::v3_io(roe_flux_spec, roe_flux_flat, roe_flux_adj_flat);
}
