// tests/adjoint/test_roe_flux.cpp — V1/V2/V3 for roe_flux (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierB/roe_flux.hpp"
#include "src/adjoint/roe_flux_adj.hpp"

#include <type_traits>

// roe_flux(qL[3], qR[3], F[3]): Roe flux with Harten entropy fix. Two pure-input arrays (rho, u, p) and one
// pure-output array. The `_io` drivers take a flat argument list: arguments 0-2 are qL, 3-5 qR (io mask false),
// 6-8 the F slots (io mask true); the lambdas below pack them into C arrays for the call and unpack afterwards.
// F is written once and never read, so its pre-state is ignored (domain [-1, 1] is arbitrary) and its adjoint on
// exit is 0 whatever the seed.
// Domain rho, p in [0.8, 1.5], u in [-0.5, 0.5]: subsonic, Roe sound speed ct >= ~0.86 > |ut| + 0.2 ct, so at the
// random points both entropy-fix predicates |l1| >= delta, |l3| >= delta hold with margin >> 10h (abs arm taken).
// Kinks: the two Harten flips |l1| = delta, |l3| = delta (C1 but not C2) and abs(l2) at ut = 0.
// Hand-chosen V1 points (>= 10h from every flip and from ut = 0, checked by perturbing each input by +-10h):
// subsonic ut > 0 and ut < 0, transonic with the fix active on wave 1 (l1 ~ 0) and on wave 3 (l3 ~ 0), supersonic
// right- and left-moving (abs arm, l1 > 0 / l3 < 0).
// V2/V3 extra points: the same plus Sod's shock tube (uL = uR = 0, so ut = 0 exactly: abs(l2) tie) and two points
// exactly on the Harten flips (uR, resp. uL, bisected to the last bit so that |l1| - delta == 0, resp.
// |l3| - delta == 0, in double: the predicate holds with equality and the abs arm is taken).
static const aad::verify::io_spec<9> roe_flux_spec{
    "roe_flux",
    {false, false, false, false, false, false, true, true, true},
    {{0.8, 1.5}, {-0.5, 0.5}, {0.8, 1.5}, {0.8, 1.5}, {-0.5, 0.5}, {0.8, 1.5}, {-1.0, 1.0}, {-1.0, 1.0}, {-1.0, 1.0}},
    {   // V1 extra points
        {1.0, 0.2, 1.0, 0.8, 0.1, 0.9, 0, 0, 0},        // subsonic, ut > 0
        {1.0, -0.3, 1.2, 0.9, -0.1, 1.0, 0, 0, 0},      // subsonic, ut < 0
        {1.0, 1.1, 1.0, 0.9, 1.25, 0.85, 0, 0, 0},      // transonic, fix active on wave 1
        {0.9, -1.25, 0.85, 1.0, -1.1, 1.0, 0, 0, 0},    // transonic, fix active on wave 3
        {1.0, 2.0, 1.0, 0.8, 2.2, 0.7, 0, 0, 0},        // supersonic right-moving
        {0.8, -2.2, 0.7, 1.0, -2.0, 1.0, 0, 0, 0},      // supersonic left-moving
    },
    {   // V2/V3 extra points
        {1.0, 0.2, 1.0, 0.8, 0.1, 0.9, 0, 0, 0},
        {1.0, -0.3, 1.2, 0.9, -0.1, 1.0, 0, 0, 0},
        {1.0, 1.1, 1.0, 0.9, 1.25, 0.85, 0, 0, 0},
        {0.9, -1.25, 0.85, 1.0, -1.1, 1.0, 0, 0, 0},
        {1.0, 2.0, 1.0, 0.8, 2.2, 0.7, 0, 0, 0},
        {0.8, -2.2, 0.7, 1.0, -2.0, 1.0, 0, 0, 0},
        {1.0, 0.0, 1.0, 0.125, 0.0, 0.1, 0, 0, 0},                        // Sod: ut = 0 exactly (abs(l2) tie)
        {1.0, 0.9, 1.0, 0.9, 0.96936006504818328, 0.85, 0, 0, 0},         // on the wave-1 flip |l1| == delta
        {0.9, -0.96936006504818328, 0.85, 1.0, -0.9, 1.0, 0, 0, 0},       // on the wave-3 flip |l3| == delta
    },
};

// Pack the flat slots into qL[], qR[], F[], call, unpack (struct copies carry .v and .a both ways; test code only).
template <class S, class... A>
static void roe_flux_pack(S& a0, A&... a) {
    static_assert(sizeof...(a) + 1 == 9);
    static_assert((std::is_same_v<S, A> && ...));
    S* p[9] = {&a0, &a...};
    S qL[3];
    S qR[3];
    S F[3];
    for (int i = 0; i < 3; ++i) { qL[i] = *p[i]; qR[i] = *p[3 + i]; F[i] = *p[6 + i]; }
    if constexpr (std::is_same_v<S, aad::ad<double>>) {
        roe_flux_adj(qL, qR, F);
    } else {
        roe_flux(qL, qR, F);
    }
    for (int i = 0; i < 3; ++i) { *p[i] = qL[i]; *p[3 + i] = qR[i]; *p[6 + i] = F[i]; }
}

static constexpr auto roe_flux_flat     = [](auto&... a) { roe_flux_pack(a...); };   // double / dual<double>
static constexpr auto roe_flux_adj_flat = [](auto&... a) { roe_flux_pack(a...); };   // ad<double>

TEST_CASE("V1 finite difference: roe_flux") {
    ::aad::verify::v1_io(roe_flux_spec, roe_flux_flat, roe_flux_adj_flat);
}
TEST_CASE("V2 dot-product: roe_flux") {
    ::aad::verify::v2_io(roe_flux_spec, roe_flux_flat, roe_flux_adj_flat);
}
TEST_CASE("V3 contract: roe_flux") {
    ::aad::verify::v3_io(roe_flux_spec, roe_flux_flat, roe_flux_adj_flat);
}
