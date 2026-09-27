// tests/adjoint/test_roe_flux.cpp — V1/V2/V3 for roe_flux (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierB/roe_flux.hpp"
#include "src/adjoint/roe_flux_adj.hpp"

#include <type_traits>

// roe_flux(qL[3], qR[3], F[3]): six differentiated inputs (rho, u, p on each side) and three pure output slots.
// The `_io` drivers take a flat argument list: arguments 0-2 are qL, 3-5 qR, 6-8 the F slots (io mask true); the
// lambdas pack them into C arrays for the call and unpack afterwards. The F slots are written once and never read,
// so their pre-state is ignored (domain [0, 1] is arbitrary) and their adjoint on exit is 0 whatever the seed.
// Kinks: s2 = |ut| at ut = 0 (contact wave); the Harten branches b1 (|l1| >= delta) and b3 (|l3| >= delta), where
// s1, s3 are C1 but not C2. Random domain rho, p in [0.8, 1.25], u in [0.1, 0.4]: H = 3.5 p/rho + u^2/2 and Ht is a
// convex combination, so ct in [0.93, 1.49], |l1| >= 0.53 > delta <= 0.30, l3 > 1, ut >= 0.1: every predicate and the
// ut = 0 kink stay >> 10h (h <= 7.6e-6) away. With rL = rR = 1: ut = (uL + uR)/2 and
// ct^2 = 0.7 (pL + pR) + 0.05 (uL - uR)^2; for pL = pR = 1, uR - uL = 0.1, ct = 1.18342723 and the b1 flip sits at
// ut = 0.8 ct = 0.946742, so the threshold points below sit 0.01 (> 1000h) on either side of it (and mirrored for b3).
// Hand-chosen V1 points: subsonic with ut < 0; strong jumps in all three variables; supersonic right / left (no fix);
// transonic l1 ~ 0 and its mirror l3 ~ 0 (else arms, far inside the fix region); both arms of b1 and b3 next to the
// flip. V2/V3 points: on the ut = 0 kink (Sod, opposing streams, uniform state: sign(0) = +1 arm), 2e-7 from the b1
// and b3 flips, and a selection of the V1 points.
static const aad::verify::io_spec<9> roe_flux_spec{
    "roe_flux",
    {false, false, false, false, false, false, true, true, true},
    {{0.8, 1.25}, {0.1, 0.4}, {0.8, 1.25}, {0.8, 1.25}, {0.1, 0.4}, {0.8, 1.25},
     {0.0, 1.0}, {0.0, 1.0}, {0.0, 1.0}},
    {   // V1 extra points (rL, uL, pL, rR, uR, pR, F[0..2] ignored)
        {1.0, -0.3, 1.0, 0.9, -0.2, 1.1, 0, 0, 0},              // subsonic, ut < 0
        {2.0, 0.5, 3.0, 1.0, -0.2, 1.0, 0, 0, 0},               // strong jumps, ut ~ 0.21
        {1.0, 3.0, 1.0, 0.8, 3.2, 0.9, 0, 0, 0},                // supersonic right-moving
        {1.1, -3.2, 1.2, 1.0, -3.0, 1.0, 0, 0, 0},              // supersonic left-moving
        {1.0, 1.2, 1.1, 0.8, 1.3, 0.9, 0, 0, 0},                // transonic l1 ~ 0: b1 else arm
        {0.8, -1.3, 0.9, 1.0, -1.2, 1.1, 0, 0, 0},              // mirror, l3 ~ 0: b3 else arm
        {1.0, 0.886742, 1.0, 1.0, 0.986742, 1.0, 0, 0, 0},      // |l1| - delta = +0.01: b1 then arm
        {1.0, 0.906742, 1.0, 1.0, 1.006742, 1.0, 0, 0, 0},      // |l1| - delta = -0.01: b1 else arm
        {1.0, -0.986742, 1.0, 1.0, -0.886742, 1.0, 0, 0, 0},    // |l3| - delta = +0.01: b3 then arm
        {1.0, -1.006742, 1.0, 1.0, -0.906742, 1.0, 0, 0, 0},    // |l3| - delta = -0.01: b3 else arm
    },
    {   // V2/V3 extra points
        {1.0, 0.0, 1.0, 0.125, 0.0, 0.1, 0, 0, 0},              // Sod: ut = 0 exactly (abs kink)
        {1.0, 0.3, 1.0, 1.0, -0.3, 1.2, 0, 0, 0},               // opposing streams: ut = 0 exactly
        {1.0, 0.0, 1.0, 1.0, 0.0, 1.0, 0, 0, 0},                // uniform state: all jumps 0, ut = 0
        {1.0, 0.896742, 1.0, 1.0, 0.996742, 1.0, 0, 0, 0},      // b1 flip (|l1| - delta ~ -2e-7)
        {1.0, -0.996742, 1.0, 1.0, -0.896742, 1.0, 0, 0, 0},    // b3 flip
        {1.0, -0.3, 1.0, 0.9, -0.2, 1.1, 0, 0, 0},
        {2.0, 0.5, 3.0, 1.0, -0.2, 1.0, 0, 0, 0},
        {1.0, 1.2, 1.1, 0.8, 1.3, 0.9, 0, 0, 0},
        {0.8, -1.3, 0.9, 1.0, -1.2, 1.1, 0, 0, 0},
        {1.0, 0.886742, 1.0, 1.0, 0.986742, 1.0, 0, 0, 0},
        {1.0, 0.906742, 1.0, 1.0, 1.006742, 1.0, 0, 0, 0},
    },
};

// Forward on double / dual<double>: pack the 9 flat slots into the array parameters, call, unpack F.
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
