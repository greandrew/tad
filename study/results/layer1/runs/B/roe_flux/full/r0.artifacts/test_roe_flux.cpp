// tests/adjoint/test_roe_flux.cpp — V1/V2/V3 for roe_flux (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierB/roe_flux.hpp"
#include "src/adjoint/roe_flux_adj.hpp"

#include <type_traits>

// roe_flux(qL[3], qR[3], F[3]): six differentiated inputs (rho, u, p left and right) and three pure output
// slots. The `_io` drivers take a flat argument list: arguments 0-2 are qL, 3-5 qR, 6-8 the F slots (io mask
// true); the lambdas pack them into C arrays for the call and unpack afterwards. The F slots are written once
// and never read, so their pre-state is ignored (domain [0, 1] is arbitrary) and their adjoint on exit is 0.
// Domain: rho, p in [0.2, 2] (sqrt(rho) and the Roe sound speed ct stay real and >= 0.37), u in [-1.5, 1.5].
// Branches and kinks: b1 flips at |ut - ct| = delta, b2 at |ut + ct| = delta (delta = 0.2 ct; the Harten
// fix is C1 there but not C2), and s2 = |ut| has a kink at ut = 0. For equal states rho = p = 1, ct = sqrt(1.4)
// and delta = 0.2366 whatever u, so the hand points below place each predicate analytically:
// u = +-1.2 puts one acoustic wave inside the Harten arm (|l| ~ 0.02, margin ~ 0.2 >> 10h ~ 1e-4);
// rho ~ 2, p ~ 0.2 (ct ~ 0.37) with |u| ~ 1 makes the flow supersonic (then arm with l1 > 0, or l3 < 0);
// u = +-1e-3 keeps ut ~ 100h from the |l2| kink on each side (h = 6.06e-6 * 1.5 = 9.1e-6 for u).
// On-flip points go in V2/V3 only: ut = 0 exactly (Sod shock tube, equal u = 0), and u = +-0.8 sqrt(1.4),
// +-1.2 sqrt(1.4) with rho = p = 1, which put |l1| or |l3| on delta up to rounding.
static const aad::verify::io_spec<9> roe_flux_spec{
    "roe_flux",
    {false, false, false, false, false, false, true, true, true},
    {{0.2, 2.0}, {-1.5, 1.5}, {0.2, 2.0}, {0.2, 2.0}, {-1.5, 1.5}, {0.2, 2.0}, {0.0, 1.0}, {0.0, 1.0}, {0.0, 1.0}},
    {   // V1 extra points (qL[0..2], qR[0..2], F[0..2] ignored)
        {1.0, 1.2, 1.0, 1.1, 1.2, 0.9, 0, 0, 0},       // l1 in the Harten arm (b1 false), l3 then arm
        {1.0, -1.2, 1.0, 1.1, -1.2, 0.9, 0, 0, 0},     // l3 in the Harten arm (b2 false), l1 then arm
        {2.0, 1.0, 0.2, 1.8, 0.9, 0.25, 0, 0, 0},      // supersonic right-moving: l1 > delta (then arm, l1 > 0)
        {2.0, -1.0, 0.2, 1.8, -0.9, 0.25, 0, 0, 0},    // supersonic left-moving: l3 < -delta (then arm, l3 < 0)
        {1.0, 1e-3, 1.0, 1.2, 1e-3, 0.9, 0, 0, 0},     // ut = +1e-3, right of the |l2| kink
        {1.0, -1e-3, 1.0, 1.2, -1e-3, 0.9, 0, 0, 0},   // ut = -1e-3, left of the |l2| kink
        {0.3, 0.5, 1.8, 1.9, -0.4, 0.3, 0, 0, 0},      // strong jumps in all three variables
    },
    {   // V2/V3 extra points
        {1.0, 0.0, 1.0, 0.125, 0.0, 0.1, 0, 0, 0},     // Sod shock tube: ut = 0 exactly, on the |l2| kink
        {1.0, 0.9465727652959386, 1.0, 1.0, 0.9465727652959386, 1.0, 0, 0, 0},     // l1 = -delta (flip of b1)
        {1.0, 1.4198591479439078, 1.0, 1.0, 1.4198591479439078, 1.0, 0, 0, 0},     // l1 = +delta (flip of b1)
        {1.0, -0.9465727652959386, 1.0, 1.0, -0.9465727652959386, 1.0, 0, 0, 0},   // l3 = +delta (flip of b2)
        {1.0, -1.4198591479439078, 1.0, 1.0, -1.4198591479439078, 1.0, 0, 0, 0},   // l3 = -delta (flip of b2)
        {1.0, 1.2, 1.0, 1.1, 1.2, 0.9, 0, 0, 0},
        {1.0, -1.2, 1.0, 1.1, -1.2, 0.9, 0, 0, 0},
        {2.0, 1.0, 0.2, 1.8, 0.9, 0.25, 0, 0, 0},
        {2.0, -1.0, 0.2, 1.8, -0.9, 0.25, 0, 0, 0},
        {0.3, 0.5, 1.8, 1.9, -0.4, 0.3, 0, 0, 0},
    },
};

// Forward on double / dual<double>: pack the 9 flat slots into the array parameters, call, unpack F.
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
