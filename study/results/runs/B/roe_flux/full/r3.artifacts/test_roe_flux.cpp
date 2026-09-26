// tests/adjoint/test_roe_flux.cpp — V1/V2/V3 for roe_flux (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierB/roe_flux.hpp"
#include "src/adjoint/roe_flux_adj.hpp"

#include <type_traits>

// roe_flux(qL[3], qR[3], F[3]): two pure-input arrays (rho, u, p) and one pure-output array. The `_io` drivers take a
// flat argument list: arguments 0-2 are qL, 3-5 qR (pure inputs), 6-8 the flux slots F (io mask true; written once and
// never read, so their pre-state is ignored and their adjoint on exit is 0 whatever the seed; domain [0, 1] arbitrary).
// Kinks: the Harten fix `|l1| >= delta`, `|l3| >= delta` (delta = 0.2 c~; the fix is C1 at the switch), and the abs in
// s2 = |u~| (and in s1, s3 on the |l| arm) at 0.
// Random domain: rho, p in [0.8, 1.2], u in [0.2, 0.5] (subsonic, right-moving). Then p/rho in [0.667, 1.5],
// H = 3.5 p/rho + u^2/2 in [2.35, 5.38], c~ in [0.944, 1.464], so |l1| >= 0.444 > delta <= 0.293, l3 >= 1.14 and
// u~ >= 0.2: every predicate is >= 0.15 from its threshold, far beyond 10h (h <= 6.1e-6 * 1.2).
// V1 hand points (other arms, each predicate >= 0.2 from its threshold, h ~ 1.5e-5 at most):
//   A transonic right  (1, 1.1, 1 | 0.9, 1.25, 0.9): u~ = 1.173, c~ = 1.184, l1 = -0.011, delta = 0.237 -> fix arm on l1
//   B transonic left   (mirror of A): l3 = +0.011 -> fix arm on l3; u~ < 0 -> negative arm of s2
//   C subsonic left    (1.1, -0.4, 1 | 0.9, -0.3, 1.1): u~ in [-0.4, -0.3], c~ ~ 1.2 -> abs arms l1 < 0, l2 < 0, l3 > 0
//   D supersonic right (1, 2.5, 1 | 0.9, 2.3, 0.8): u~ ~ 2.4, c~ ~ 1.15 -> l1 ~ +1.25 >= delta, positive abs arm of l1
//   E supersonic left  (mirror of D): l3 ~ -1.25, negative abs arm of l3
//   G moving Sod tube  (1, 0.3, 1 | 0.125, 0.3, 0.1): u~ = 0.3, c~ = 1.152, strong jumps in every wave
// V2/V3 points: the V1 points, plus on kinks: the Sod tube at rest (u~ = 0 exactly: s2 = |0|, sign(0) = +1),
// |l1| ~ delta (rho 1 | 0.5, p = 1, u = 0.8 c~ = 1.125671 on both sides: l1 = -delta to ~1e-6), and equal states
// (every jump 0, every alpha 0).
static const aad::verify::io_spec<9> roe_flux_spec{
    "roe_flux",
    {false, false, false, false, false, false, true, true, true},
    {{0.8, 1.2}, {0.2, 0.5}, {0.8, 1.2}, {0.8, 1.2}, {0.2, 0.5}, {0.8, 1.2}, {0.0, 1.0}, {0.0, 1.0}, {0.0, 1.0}},
    {   // V1 extra points
        {1.0, 1.1, 1.0, 0.9, 1.25, 0.9, 0, 0, 0},      // A: fix arm on l1
        {0.9, -1.25, 0.9, 1.0, -1.1, 1.0, 0, 0, 0},    // B: fix arm on l3, u~ < 0
        {1.1, -0.4, 1.0, 0.9, -0.3, 1.1, 0, 0, 0},     // C: subsonic, u~ < 0
        {1.0, 2.5, 1.0, 0.9, 2.3, 0.8, 0, 0, 0},       // D: supersonic right, l1 > 0
        {0.9, -2.3, 0.8, 1.0, -2.5, 1.0, 0, 0, 0},     // E: supersonic left, l3 < 0
        {1.0, 0.3, 1.0, 0.125, 0.3, 0.1, 0, 0, 0},     // G: moving Sod tube
    },
    {   // V2/V3 extra points
        {1.0, 1.1, 1.0, 0.9, 1.25, 0.9, 0, 0, 0},
        {0.9, -1.25, 0.9, 1.0, -1.1, 1.0, 0, 0, 0},
        {1.1, -0.4, 1.0, 0.9, -0.3, 1.1, 0, 0, 0},
        {1.0, 2.5, 1.0, 0.9, 2.3, 0.8, 0, 0, 0},
        {0.9, -2.3, 0.8, 1.0, -2.5, 1.0, 0, 0, 0},
        {1.0, 0.3, 1.0, 0.125, 0.3, 0.1, 0, 0, 0},
        {1.0, 0.0, 1.0, 0.125, 0.0, 0.1, 0, 0, 0},              // Sod at rest: u~ = 0, abs tie in s2
        {1.0, 1.125671, 1.0, 0.5, 1.125671, 1.0, 0, 0, 0},      // |l1| ~ delta
        {1.0, 0.4, 1.0, 1.0, 0.4, 1.0, 0, 0, 0},                // equal states
    },
};

// Forward on double / dual<double>: pack the flat slots into the array parameters, call, unpack F.
static constexpr auto roe_flux_flat = [](auto& rL, auto& uL, auto& pL, auto& rR, auto& uR, auto& pR,
                                         auto& F0, auto& F1, auto& F2) {
    using S = std::remove_reference_t<decltype(rL)>;
    const S qL[3] = {rL, uL, pL};
    const S qR[3] = {rR, uR, pR};
    S F[3] = {F0, F1, F2};
    roe_flux(qL, qR, F);
    F0 = F[0];
    F1 = F[1];
    F2 = F[2];
};

// Adjoint: the same packing on ad<double> (struct copies carry .v and .a both ways; test code only).
static constexpr auto roe_flux_adj_flat = [](aad::ad<double>& rL, aad::ad<double>& uL, aad::ad<double>& pL,
                                             aad::ad<double>& rR, aad::ad<double>& uR, aad::ad<double>& pR,
                                             aad::ad<double>& F0, aad::ad<double>& F1, aad::ad<double>& F2) {
    aad::ad<double> qL[3] = {rL, uL, pL};
    aad::ad<double> qR[3] = {rR, uR, pR};
    aad::ad<double> F[3] = {F0, F1, F2};
    roe_flux_adj(qL, qR, F);
    rL = qL[0]; uL = qL[1]; pL = qL[2];
    rR = qR[0]; uR = qR[1]; pR = qR[2];
    F0 = F[0]; F1 = F[1]; F2 = F[2];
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
