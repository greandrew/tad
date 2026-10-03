// tests/adjoint/test_roe_flux.cpp — V1/V2/V3 for roe_flux (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierB/roe_flux.hpp"
#include "src/adjoint/roe_flux_adj.hpp"

#include <type_traits>

// roe_flux(qL[3], qR[3], F[3]): six differentiated inputs (rho, u, p on each side) and three pure output
// slots. The `_io` drivers take a flat argument list: 0-2 qL, 3-5 qR, 6-8 the F slots (io mask true); the
// lambdas pack them into C arrays for the call and unpack afterwards. F is written once and never read, so
// its pre-state is ignored (domain [0, 1] arbitrary) and its adjoint on exit is 0 whatever the seed.
// Domain: rho, p in [0.5, 2], u in [0.05, 0.3]. Then ct^2 >= 0.4 * 3.5 * min(p/rho) = 0.35 (Jensen on the
// Roe-averaged H), ct >= 0.59, so 0 < 0.05 <= ut <= 0.3 < 0.8 ct: at every random point both acoustic waves
// are outside the Harten fix (|l1| - delta = 0.8 ct - ut >= 0.17, l3 > delta) and the contact |l2| is on its
// positive side, all >> 10h (h <= 6.06e-6 * 2 for rho, p; 1.8e-6 for u).
// Hand-chosen V1 points (margins computed from the Roe averages, all >= 0.09 >> 10h): negative subsonic
// (ut ~ -0.15), l1 in the fix with l1 < 0 (ut = 1.101, ct = 1.199, |l1| = 0.098 < delta = 0.240), its mirror
// l3 in the fix with l3 > 0, l1 in the fix with l1 > 0 (|l1| = 0.142 < delta = 0.237), supersonic both
// ways (|l1| or |l3| ~ 1.2 >> delta), a strong pressure jump with ut ~ 0.017 (|l2| side kept).
// V2/V3 extra: the V1 points plus ut == 0 exactly (the |l2| kink: uL = uR = 0, and a symmetric pair with
// rhoL = rhoR, uL = -uR) and a point next to the l1 fix threshold (uL = uR = 0.8 sqrt(1.4), rhoL = rhoR,
// pL = pR, so ut = u, ct ~ sqrt(1.4)).
static const aad::verify::io_spec<9> roe_flux_spec{
    "roe_flux",
    {false, false, false, false, false, false, true, true, true},
    {{0.5, 2.0}, {0.05, 0.3}, {0.5, 2.0}, {0.5, 2.0}, {0.05, 0.3}, {0.5, 2.0},
     {0.0, 1.0}, {0.0, 1.0}, {0.0, 1.0}},
    {   // V1 extra points (rL, uL, pL, rR, uR, pR, F[0..2] ignored)
        {1.0, -0.2, 1.0, 0.8, -0.1, 0.9, 0, 0, 0},      // negative subsonic, contact on the negative side
        {1.0, 1.15, 1.0, 0.9, 1.05, 0.95, 0, 0, 0},     // l1 in the Harten fix, l1 < 0
        {0.9, -1.05, 0.95, 1.0, -1.15, 1.0, 0, 0, 0},   // l3 in the Harten fix, l3 > 0
        {1.0, 1.3, 1.0, 1.0, 1.35, 1.0, 0, 0, 0},       // l1 in the Harten fix, l1 > 0
        {1.0, 2.5, 1.0, 0.8, 2.3, 0.9, 0, 0, 0},        // supersonic right-moving, l1 > delta
        {0.8, -2.3, 0.9, 1.0, -2.5, 1.0, 0, 0, 0},      // supersonic left-moving, l3 < -delta
        {2.0, 0.02, 3.0, 0.5, 0.01, 0.4, 0, 0, 0},      // strong pressure/density jump, ut ~ 0.017
    },
    {   // V2/V3 extra points
        {1.0, 0.0, 1.0, 0.8, 0.0, 0.9, 0, 0, 0},        // ut == 0 exactly: |l2| kink
        {1.0, 0.2, 1.0, 1.0, -0.2, 1.0, 0, 0, 0},       // ut == 0 exactly, symmetric velocities
        {1.0, 0.9465736, 1.0, 1.0, 0.9465736, 1.0, 0, 0, 0},   // next to the l1 fix threshold ut = 0.8 ct
        {1.0, -0.2, 1.0, 0.8, -0.1, 0.9, 0, 0, 0},
        {1.0, 1.15, 1.0, 0.9, 1.05, 0.95, 0, 0, 0},
        {0.9, -1.05, 0.95, 1.0, -1.15, 1.0, 0, 0, 0},
        {1.0, 1.3, 1.0, 1.0, 1.35, 1.0, 0, 0, 0},
        {1.0, 2.5, 1.0, 0.8, 2.3, 0.9, 0, 0, 0},
        {0.8, -2.3, 0.9, 1.0, -2.5, 1.0, 0, 0, 0},
        {2.0, 0.02, 3.0, 0.5, 0.01, 0.4, 0, 0, 0},
    },
};

// Forward on double / long double / dual: pack the 9 flat slots into the array parameters, call, unpack F.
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
