// tests/adjoint/test_roe_flux.cpp — V1/V2/V3 for roe_flux (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierB/roe_flux.hpp"
#include "src/adjoint/roe_flux_adj.hpp"

#include <type_traits>

// roe_flux(qL[3], qR[3], F[3]): six differentiated inputs and three pure output slots. The `_io` drivers take a
// flat argument list: arguments 0-2 are qL = (rho, u, p) left, 3-5 qR right, 6-8 the F slots (io mask true); the
// lambdas pack them into C arrays for the call and unpack afterwards. The F slots are written once and never read,
// so their pre-state is ignored (domain [0, 1] is arbitrary) and their adjoint on exit is 0 whatever the seed.
// Domain: rho, p in [0.1, 2] (sqrt and the divisions by rho need rho > 0; Roe ct^2 > 0 needs p > 0), u in
// [-1.5, 1.5], which reaches past the Roe sound speed (ct = sqrt(1.4 p / rho) for a uniform state) so both arms of
// both Harten branches occur. Kinks: b1 flips at |l1| == delta, b2 at |l3| == delta, abs(l1)/abs(l3) at l = 0
// (inside the fix arm, not a kink of s1/s3 there), s2 = |ut| at ut == 0. V1 step h_i = eps^(1/3) * max(|x_i|, D_i)
// with D = 2 (rho, p) or 1.5 (u): h <= 1.2e-5, 10h <= 1.2e-4. Every random point and every V1 hand point keeps
// b1, b2 and sign(ut) unchanged under a +-10h perturbation of each input (checked when the points were chosen).
// V1 hand points: uniform states in the abs arm (u = 0.9) and in the wave-1 fix arm (u = 1.0: |l1| = 0.183 <
// delta = 0.237); non-uniform wave-1 and wave-3 fix arms; ut = 2.9e-3 near the contact kink; a Sod-like jump with
// small velocity; supersonic flow (l1 > delta); strong density/pressure jump. V2/V3 points sit on the kinks:
// ut == 0 exactly (uniform at rest, Sod tube at rest), and uniform states with u = 0.8 ct, 1.2 ct, -0.8 ct
// (|l1| == delta or |l3| == delta up to rounding), plus the V1 hand points.
static const aad::verify::io_spec<9> roe_flux_spec{
    "roe_flux",
    {false, false, false, false, false, false, true, true, true},
    {{0.1, 2.0}, {-1.5, 1.5}, {0.1, 2.0}, {0.1, 2.0}, {-1.5, 1.5}, {0.1, 2.0}, {0.0, 1.0}, {0.0, 1.0}, {0.0, 1.0}},
    {   // V1 extra points (qL[0..2], qR[0..2], F[0..2] ignored)
        {1.0, 0.9, 1.0, 1.0, 0.9, 1.0, 0, 0, 0},          // uniform, b1 abs arm
        {1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 0, 0, 0},          // uniform, b1 fix arm
        {1.0, 1.1, 1.0, 0.8, 1.2, 0.9, 0, 0, 0},          // non-uniform, b1 fix arm
        {1.0, -1.0, 1.0, 1.2, -1.1, 1.1, 0, 0, 0},        // non-uniform, b2 fix arm
        {1.0, 0.01, 1.2, 0.8, -0.005, 0.9, 0, 0, 0},      // ut small positive, near the |ut| kink
        {1.0, 0.05, 1.0, 0.125, 0.05, 0.1, 0, 0, 0},      // Sod-like jump, small velocity
        {0.3, 1.4, 0.2, 0.5, 1.3, 0.4, 0, 0, 0},          // supersonic: l1 > delta
        {1.5, -0.3, 1.8, 0.2, 0.4, 0.15, 0, 0, 0},        // strong density/pressure jump
    },
    {   // V2/V3 extra points
        {1.0, 0.0, 1.0, 1.0, 0.0, 1.0, 0, 0, 0},                                    // at rest: ut == 0 exactly
        {1.0, 0.0, 1.0, 0.125, 0.0, 0.1, 0, 0, 0},                                  // Sod tube: ut == 0 exactly
        {1.0, 0.9465727652959385, 1.0, 1.0, 0.9465727652959385, 1.0, 0, 0, 0},      // u = 0.8 sqrt(1.4): |l1| == delta
        {1.0, 1.4198591479439077, 1.0, 1.0, 1.4198591479439077, 1.0, 0, 0, 0},      // u = 1.2 sqrt(1.4): l1 == delta
        {1.0, -0.9465727652959385, 1.0, 1.0, -0.9465727652959385, 1.0, 0, 0, 0},    // u = -0.8 sqrt(1.4): |l3| == delta
        {1.0, 0.9, 1.0, 1.0, 0.9, 1.0, 0, 0, 0},
        {1.0, 1.1, 1.0, 0.8, 1.2, 0.9, 0, 0, 0},
        {1.0, -1.0, 1.0, 1.2, -1.1, 1.1, 0, 0, 0},
        {1.0, 0.05, 1.0, 0.125, 0.05, 0.1, 0, 0, 0},
        {1.5, -0.3, 1.8, 0.2, 0.4, 0.15, 0, 0, 0},
    },
};

// Forward on double / dual<double> / long double: pack the 9 flat slots into the array parameters, call, unpack F.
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
