// tests/adjoint/test_roe_flux.cpp — V1/V2/V3 for roe_flux (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierB/roe_flux.hpp"
#include "src/adjoint/roe_flux_adj.hpp"

#include <type_traits>

// roe_flux(qL[3], qR[3], F[3]): two pure-input arrays (rho, u, p) and one fixed-size array of three pure output
// slots. The `_io` drivers take a flat argument list: arguments 0-2 are qL, 3-5 qR, 6-8 the F slots (io mask true);
// the lambdas pack them into C arrays for the call and unpack afterwards. The F slots are written once and never
// read, so their pre-state is ignored (domain [0, 1] is arbitrary) and their adjoint on exit is 0 whatever the seed.
// Domain: rho, p in [0.2, 2] (sqrt(rho) and the Roe sound speed ct stay real and > 0), u in [-1.5, 1.5], so the
// flow ranges from subsonic to transonic. Steps: h = 6.06e-6 * 2 = 1.2e-5 for rho, p and 9.1e-6 for u (10h <= 1.2e-4).
// Kinks: the two Harten-fix branches flip at |l1| = delta and |l3| = delta (delta = 0.2 ct); s2 = |ut| has a kink
// at ut = 0 (abs, sign(0) = +1). At the 8 seeded random points the smallest margins are |l1| - delta = -0.1125
// (point 4, fix arm taken) and |ut| = 0.0747, both far above 10h.
// Hand-chosen V1 points (rL, uL, pL, rR, uR, pR, then 3 ignored slots), all >= 10h from every flip:
//   - wave-1 fix edge (rho 1 / 0.8, p 1 / 0.7, uR - uL = 0.1, edge at uL = 0.87117617972711936): shifted by
//     +-2e-3 in both velocities, giving |l1| - delta = -2e-3 (fix arm) and +2e-3 (abs arm);
//   - wave-3 fix edge (same states, edge at uL = -0.96560337072703573): shifted by -+2e-3, |l3| - delta = -+2e-3;
//   - deep in the fix arm, transonic on wave 1 (u 1.1 / 1.3) and on wave 3 (u -1.3 / -1.1): |l| - delta = -0.22;
//   - the contact kink straddled: ut = +1e-3 and ut = -1e-3;
//   - a Sod-like shock tube (1, 0.05, 1 | 0.25, 0, 0.2) and two strong-jump domain corners.
// V2/V3 add the points exactly on the flips: both Harten edges (margin ~1e-16) and ut = 0 exactly (symmetric
// velocities with equal densities, and the Sod tube at rest).
static const aad::verify::io_spec<9> roe_flux_spec{
    "roe_flux",
    {false, false, false, false, false, false, true, true, true},
    {{0.2, 2.0}, {-1.5, 1.5}, {0.2, 2.0}, {0.2, 2.0}, {-1.5, 1.5}, {0.2, 2.0}, {0.0, 1.0}, {0.0, 1.0}, {0.0, 1.0}},
    {   // V1 extra points
        {1.0, 0.87317617972711936, 1.0, 0.8, 0.97317617972711945, 0.7, 0, 0, 0},     // wave 1: fix arm, 2e-3 inside
        {1.0, 0.86917617972711936, 1.0, 0.8, 0.96917617972711945, 0.7, 0, 0, 0},     // wave 1: abs arm, 2e-3 outside
        {1.0, -0.96760337072703573, 1.0, 0.8, -0.86760337072703564, 0.7, 0, 0, 0},   // wave 3: fix arm, 2e-3 inside
        {1.0, -0.96360337072703573, 1.0, 0.8, -0.86360337072703564, 0.7, 0, 0, 0},   // wave 3: abs arm, 2e-3 outside
        {1.0, 1.1, 1.0, 1.0, 1.3, 1.0, 0, 0, 0},                                      // transonic wave 1, deep fix
        {1.0, -1.3, 1.0, 1.0, -1.1, 1.0, 0, 0, 0},                                    // transonic wave 3, deep fix
        {1.0, -0.099, 1.0, 1.0, 0.101, 0.7, 0, 0, 0},                                 // contact: ut = +1e-3
        {1.0, -0.101, 1.0, 1.0, 0.099, 0.7, 0, 0, 0},                                 // contact: ut = -1e-3
        {1.0, 0.05, 1.0, 0.25, 0.0, 0.2, 0, 0, 0},                                    // Sod-like shock tube
        {0.2, 1.5, 2.0, 2.0, -1.5, 0.2, 0, 0, 0},                                     // strong-jump corner
        {2.0, -1.5, 0.2, 0.2, 1.5, 2.0, 0, 0, 0},                                     // strong-jump corner, mirrored
    },
    {   // V2/V3 extra points
        {1.0, 0.87117617972711936, 1.0, 0.8, 0.97117617972711945, 0.7, 0, 0, 0},     // wave 1: on the Harten edge
        {1.0, -0.96560337072703573, 1.0, 0.8, -0.86560337072703564, 0.7, 0, 0, 0},   // wave 3: on the Harten edge
        {1.0, -0.1, 1.0, 1.0, 0.1, 0.7, 0, 0, 0},                                     // contact: ut = 0 exactly
        {1.0, 0.0, 1.0, 0.25, 0.0, 0.2, 0, 0, 0},                                     // Sod tube at rest, ut = 0
        {1.0, 0.87317617972711936, 1.0, 0.8, 0.97317617972711945, 0.7, 0, 0, 0},
        {1.0, 0.86917617972711936, 1.0, 0.8, 0.96917617972711945, 0.7, 0, 0, 0},
        {1.0, -0.96760337072703573, 1.0, 0.8, -0.86760337072703564, 0.7, 0, 0, 0},
        {1.0, -0.96360337072703573, 1.0, 0.8, -0.86360337072703564, 0.7, 0, 0, 0},
        {1.0, 1.1, 1.0, 1.0, 1.3, 1.0, 0, 0, 0},
        {1.0, -1.3, 1.0, 1.0, -1.1, 1.0, 0, 0, 0},
        {0.2, 1.5, 2.0, 2.0, -1.5, 0.2, 0, 0, 0},
        {2.0, -1.5, 0.2, 0.2, 1.5, 2.0, 0, 0, 0},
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
