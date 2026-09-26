// tests/adjoint/test_roe_flux.cpp — V1/V2/V3 for roe_flux (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierB/roe_flux.hpp"
#include "src/adjoint/roe_flux_adj.hpp"

#include <type_traits>

// roe_flux(qL[3], qR[3], F[3]): six differentiated inputs (rho, u, p per side) and three pure output slots.
// The `_io` drivers take a flat argument list: arguments 0-2 are qL, 3-5 qR, 6-8 the F slots (io mask true);
// the lambdas pack them into C arrays for the call and unpack afterwards. The F slots are written once and
// never read, so their pre-state is ignored (domain [0, 1] is arbitrary) and their adjoint on exit is 0.
// Random domain rho, p in [0.8, 1.25], u in [0.1, 0.4]: Ht - ut^2/2 >= 3.5 min(p/rho) = 2.24, so ct >= 0.947,
// ct <= 1.49; hence |l1| = ct - ut >= 0.547 > delta = 0.2 ct <= 0.298 (abs arm of b1), l3 > delta (abs arm of
// b3), and l2 = ut >= 0.1 (abs(l2) away from its kink). Every predicate stays >= 0.1 from its threshold, far
// beyond 10h (h = 6.06e-6 * max(|x|, D) <= 1.2e-5 for the hand points below).
// Hand-chosen V1 points (margins computed from the Roe averages):
//   fix1      ut ~ 1.173, ct ~ 1.168: l1 ~ 0.005, |l1| < delta ~ 0.234 (entropy-fix arm of b1, margin 0.23)
//   fix3      mirror of fix1: l3 ~ -0.005 (entropy-fix arm of b3), l1 < 0 on the abs arm, ut < 0
//   neg_ut    ut ~ -0.23: abs(l2) on its negative arm, b1 and b3 on the abs arms
//   mixed     ut ~ -0.06 with opposite-signed velocities and large jumps
//   supersonic ut ~ 1.85 > ct: l1 > 0, abs(l1) on its positive arm
// V2/V3 additionally sit on the flips: ut == 0 exactly (equal densities, opposite velocities: abs(l2) kink),
// and equal states with u = 0.8 sqrt(1.4), where |l1| == delta up to rounding (b1 flip; s1 is C1 there).
static const aad::verify::io_spec<9> roe_flux_spec{
    "roe_flux",
    {false, false, false, false, false, false, true, true, true},
    {{0.8, 1.25}, {0.1, 0.4}, {0.8, 1.25}, {0.8, 1.25}, {0.1, 0.4}, {0.8, 1.25},
     {0.0, 1.0}, {0.0, 1.0}, {0.0, 1.0}},
    {   // V1 extra points (qL[0..2], qR[0..2], F[0..2] ignored)
        {1.0, 1.1, 1.0, 0.9, 1.25, 0.85, 0, 0, 0},     // fix1: entropy-fix arm of b1
        {0.9, -1.25, 0.85, 1.0, -1.1, 1.0, 0, 0, 0},   // fix3: entropy-fix arm of b3
        {1.1, -0.3, 1.2, 0.85, -0.15, 0.9, 0, 0, 0},   // neg_ut: abs(l2) negative arm
        {1.2, 0.3, 1.1, 0.8, -0.5, 0.9, 0, 0, 0},      // mixed
        {1.0, 1.8, 1.0, 0.9, 1.9, 0.8, 0, 0, 0},       // supersonic: l1 > 0
    },
    {   // V2/V3 extra points
        {1.0, 1.1, 1.0, 0.9, 1.25, 0.85, 0, 0, 0},
        {0.9, -1.25, 0.85, 1.0, -1.1, 1.0, 0, 0, 0},
        {1.1, -0.3, 1.2, 0.85, -0.15, 0.9, 0, 0, 0},
        {1.2, 0.3, 1.1, 0.8, -0.5, 0.9, 0, 0, 0},
        {1.0, 1.8, 1.0, 0.9, 1.9, 0.8, 0, 0, 0},
        {1.0, 0.2, 1.0, 1.0, -0.2, 1.0, 0, 0, 0},                               // ut == 0: abs(l2) kink
        {1.0, 0.9465727652959385, 1.0, 1.0, 0.9465727652959385, 1.0, 0, 0, 0},  // |l1| == delta: b1 flip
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
