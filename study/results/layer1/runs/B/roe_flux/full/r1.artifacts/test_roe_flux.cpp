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
// Constraints: rho, p > 0 (sqrt of rho and of the Roe sound speed). Domain rho, p in [0.5, 2], u in [0.05, 0.4].
// Kinks: the Harten predicates |l1| >= delta, |l3| >= delta (delta = 0.2 ct) and |l2| = |ut| at ut = 0.
// On the domain ct^2 = 0.4 (Ht - ut^2/2) >= 1.4 min(p/rho) = 0.35, so ct >= 0.59, and ut in [0.05, 0.4]
// (a sqrt(rho)-weighted mean of uL, uR): |l1| - delta >= 0.8 ct - 0.4 >= 0.07, |l3| - delta >= 0.6 ct > 0.35,
// |ut| >= 0.05; every random point is >= 0.05 from each kink, >> 10h (h <= 6.06e-6 * 2 = 1.2e-5).
// Hand-chosen V1 points (margins computed from the forward formulas):
//   entropy-fix arm of wave 1, l1 = +0.046 and l1 = -0.054 inside delta = 0.230 (margin >= 0.18);
//   the mirrored states for wave 3, l3 = -0.046 and l3 = +0.054;
//   contact near its kink, ut = +1e-3 and ut = -1e-3 (> 400 h on each side; h for u is 2.4e-6);
//   a strong jump with opposite velocities.
// V2/V3 also sit exactly on the contact kink (ut = 0 exactly: equal densities, opposite velocities).
static const aad::verify::io_spec<9> roe_flux_spec{
    "roe_flux",
    {false, false, false, false, false, false, true, true, true},
    {{0.5, 2.0}, {0.05, 0.4}, {0.5, 2.0}, {0.5, 2.0}, {0.05, 0.4}, {0.5, 2.0}, {0.0, 1.0}, {0.0, 1.0}, {0.0, 1.0}},
    {   // V1 extra points (qL rho u p, qR rho u p, F[0..2] ignored)
        {1.0, 1.1, 1.0, 0.8, 1.3, 0.7, 0, 0, 0},        // wave 1 entropy fix, l1 = +0.046
        {1.0, 1.0, 1.0, 0.8, 1.2, 0.7, 0, 0, 0},        // wave 1 entropy fix, l1 = -0.054
        {0.8, -1.3, 0.7, 1.0, -1.1, 1.0, 0, 0, 0},      // wave 3 entropy fix, l3 = -0.046
        {0.8, -1.2, 0.7, 1.0, -1.0, 1.0, 0, 0, 0},      // wave 3 entropy fix, l3 = +0.054
        {1.0, 0.3, 1.0, 1.0, -0.298, 1.2, 0, 0, 0},     // contact, ut = +1e-3
        {1.0, 0.3, 1.0, 1.0, -0.302, 1.2, 0, 0, 0},     // contact, ut = -1e-3
        {2.0, 0.5, 2.0, 0.5, -0.5, 0.5, 0, 0, 0},       // strong jump
    },
    {   // V2/V3 extra points
        {1.0, 0.3, 1.0, 1.0, -0.3, 1.2, 0, 0, 0},       // contact exactly on its kink, ut = 0
        {1.0, 1.1, 1.0, 0.8, 1.3, 0.7, 0, 0, 0},
        {1.0, 1.0, 1.0, 0.8, 1.2, 0.7, 0, 0, 0},
        {0.8, -1.3, 0.7, 1.0, -1.1, 1.0, 0, 0, 0},
        {0.8, -1.2, 0.7, 1.0, -1.0, 1.0, 0, 0, 0},
        {1.0, 0.3, 1.0, 1.0, -0.298, 1.2, 0, 0, 0},
        {1.0, 0.3, 1.0, 1.0, -0.302, 1.2, 0, 0, 0},
        {2.0, 0.5, 2.0, 0.5, -0.5, 0.5, 0, 0, 0},
    },
};

// Forward on double / dual<double>: pack the 9 flat slots into the array parameters, call, unpack F.
static constexpr auto roe_flux_flat = [](auto& a0, auto&... rest) {
    static_assert(sizeof...(rest) == 8);
    using S = std::remove_reference_t<decltype(a0)>;
    S* p[9] = {&a0, &rest...};
    S qL[3], qR[3], F[3];
    for (int i = 0; i < 3; ++i) { qL[i] = *p[i]; qR[i] = *p[3 + i]; F[i] = *p[6 + i]; }
    roe_flux(qL, qR, F);
    for (int i = 0; i < 3; ++i) *p[6 + i] = F[i];
};

// Adjoint: the same packing on ad<double> (struct copies carry .v and .a both ways; test code only).
static constexpr auto roe_flux_adj_flat = [](aad::ad<double>& a0, auto&... rest) {
    static_assert(sizeof...(rest) == 8);
    static_assert((std::is_same_v<std::remove_reference_t<decltype(rest)>, aad::ad<double>> && ...));
    aad::ad<double>* p[9] = {&a0, &rest...};
    aad::ad<double> qL[3], qR[3], F[3];
    for (int i = 0; i < 3; ++i) { qL[i] = *p[i]; qR[i] = *p[3 + i]; F[i] = *p[6 + i]; }
    roe_flux_adj(qL, qR, F);
    for (int i = 0; i < 3; ++i) { *p[i] = qL[i]; *p[3 + i] = qR[i]; *p[6 + i] = F[i]; }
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
