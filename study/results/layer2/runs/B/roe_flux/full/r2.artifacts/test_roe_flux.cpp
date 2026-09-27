// tests/adjoint/test_roe_flux.cpp — V1/V2/V3 for roe_flux (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierB/roe_flux.hpp"
#include "src/adjoint/roe_flux_adj.hpp"

#include <type_traits>

// roe_flux(qL[3], qR[3], F[3]): two array inputs (rho, u, p) and one array output of 3 slots. The `_io` drivers take a
// flat argument list: arguments 0-2 are qL, 3-5 qR (pure inputs), 6-8 the output slots F (io mask true), packed into
// C arrays by the lambdas below. The F slots are written once and never read, so their pre-state is ignored (domain
// [0, 1] arbitrary) and their adjoint on exit is 0 whatever the seed.
// Kinks: |l1| == delta (branch b1), |l3| == delta (branch b3), ut == 0 (abs(l2)); delta = 0.2 ct.
// Random domain rho in [0.5, 1.5], u in [0.3, 0.6], p in [0.8, 1.5]: c^2 = 1.4 p / rho >= 0.747, the Roe ct is at least
// min(cL, cR) >= 0.864, so 0.8 ct - ut >= 0.091 (b1 true, l1 < 0), l3 >= 1.16 >> delta (b3 true) and ut >= 0.3: every
// predicate is >= 0.09 from its threshold, far beyond 10h (h <= 6.1e-6 * 1.5 ≈ 9e-6).
// Hand-chosen family qL = (1, u, 1), qR = (1.1, u, 1.1): both states have c^2 = 1.4 and equal u, so ut = u and
// ct = sqrt(1.4) = 1.183216 exactly (HL = HR = 3.5 + u^2/2), while dr = dp = 0.1 keep a1, a2, a3 nonzero so the branch
// derivatives reach F. Thresholds: |l1| == delta at u = 0.8 ct = 0.946573 and u = 1.2 ct = 1.419859; |l3| == delta at
// u = -0.946573, -1.419859; contact kink at u = 0. V1 points sit >= 6e-3 from each threshold (>= 600h for the u
// arguments, h = 6.1e-6 * 0.6) on both sides and at u = +-1e-3 (>= 270h) around the contact; plus a sonic point
// inside the fix (l1 ~ 0, smooth), a supersonic pair and a general subsonic left-going pair with all jumps nonzero.
// V2/V3 points sit exactly on each threshold, on ut = 0, and on a uniform state.
static const aad::verify::io_spec<9> roe_flux_spec{
    "roe_flux",
    {false, false, false, false, false, false, true, true, true},
    {{0.5, 1.5}, {0.3, 0.6}, {0.8, 1.5}, {0.5, 1.5}, {0.3, 0.6}, {0.8, 1.5}, {0.0, 1.0}, {0.0, 1.0}, {0.0, 1.0}},
    {   // V1 extra points
        {1.0, 0.94, 1.0, 1.1, 0.94, 1.1, 0, 0, 0},          // b1 true, l1 < 0, 6.6e-3 above the fix threshold
        {1.0, 0.953, 1.0, 1.1, 0.953, 1.1, 0, 0, 0},        // b1 false (fix), 6.4e-3 below
        {1.0, 1.18, 1.0, 1.1, 1.18, 1.1, 0, 0, 0},          // fix near the sonic point l1 ~ -3e-3 (smooth)
        {1.0, 1.41, 1.0, 1.1, 1.41, 1.1, 0, 0, 0},          // b1 false (fix), l1 > 0, 9.9e-3 below
        {1.0, 1.43, 1.0, 1.1, 1.43, 1.1, 0, 0, 0},          // b1 true, l1 > 0, 1.0e-2 above
        {1.0, -0.94, 1.0, 1.1, -0.94, 1.1, 0, 0, 0},        // b3 true, l3 > 0
        {1.0, -0.953, 1.0, 1.1, -0.953, 1.1, 0, 0, 0},      // b3 false (fix)
        {1.0, -1.41, 1.0, 1.1, -1.41, 1.1, 0, 0, 0},        // b3 false (fix), l3 < 0
        {1.0, -1.43, 1.0, 1.1, -1.43, 1.1, 0, 0, 0},        // b3 true, l3 < 0
        {1.0, 1e-3, 1.0, 1.1, 1e-3, 1.1, 0, 0, 0},          // contact, ut > 0
        {1.0, -1e-3, 1.0, 1.1, -1e-3, 1.1, 0, 0, 0},        // contact, ut < 0
        {1.0, 2.0, 1.0, 0.8, 2.2, 0.9, 0, 0, 0},            // supersonic right-going, all jumps nonzero
        {1.2, -0.3, 1.1, 0.7, -0.5, 0.9, 0, 0, 0},          // subsonic left-going, all jumps nonzero
    },
    {   // V2/V3 extra points
        {1.0, 0.946573, 1.0, 1.1, 0.946573, 1.1, 0, 0, 0},  // on |l1| == delta (to rounding)
        {1.0, 1.419859, 1.0, 1.1, 1.419859, 1.1, 0, 0, 0},  // on |l1| == delta, l1 > 0
        {1.0, -0.946573, 1.0, 1.1, -0.946573, 1.1, 0, 0, 0},// on |l3| == delta
        {1.0, 0.0, 1.0, 1.1, 0.0, 1.1, 0, 0, 0},            // on ut == 0 (abs, sign(0) = +1)
        {1.0, 1.183216, 1.0, 1.1, 1.183216, 1.1, 0, 0, 0},  // sonic l1 ~ 0 inside the fix
        {1.0, 0.5, 1.0, 1.0, 0.5, 1.0, 0, 0, 0},            // uniform state: zero jumps
        {1.0, 0.953, 1.0, 1.1, 0.953, 1.1, 0, 0, 0},        // fix arm
        {1.0, 2.0, 1.0, 0.8, 2.2, 0.9, 0, 0, 0},            // supersonic
        {1.2, -0.3, 1.1, 0.7, -0.5, 0.9, 0, 0, 0},          // subsonic left-going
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
