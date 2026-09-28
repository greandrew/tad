// tests/adjoint/test_roe_flux.cpp — V1/V2/V3 for roe_flux (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierB/roe_flux.hpp"
#include "src/adjoint/roe_flux_adj.hpp"

#include <type_traits>

// roe_flux(qL[3], qR[3], F[3]): two pure-input arrays (rho, u, p) and one pure-output array of 3 slots. The `_io`
// drivers take a flat argument list: arguments 0-2 are qL, 3-5 qR (inputs), 6-8 the output slots F (io mask true);
// the output slots are written once and never read, so their pre-state is ignored (domain [0, 1] is arbitrary) and
// their adjoint on exit is 0 whatever the seed.
// Branches and kinks: the Harten-fix predicates |l1| >= delta, |l3| >= delta (source-level ifs, C1 across the switch
// but not C2), and the library abs(l2) = |ut| (kink at ut = 0; abs(l1), abs(l3) have kinks at 0 only inside the
// b = true arm, which excludes |l| < delta). With c~^2 = avg_w(c^2) + 0.2 wL wR / (wL + wR)^2 du^2 >= min(cL^2, cR^2):
// random domain rho, p in [0.8, 1.2], u in [0.2, 0.6] on both sides gives ut in [0.2, 0.6] (>= 0.2 from the abs
// kink) and ct >= sqrt(1.4 * 0.8 / 1.2) = 0.966, so |l1| - delta = 0.8 ct - ut >= 0.17 and l3 - delta >= 1.2 ct:
// every predicate stays >> 10h (h <= eps^(1/3) * 1.2 ~ 7.3e-6) from its threshold, b1 = b3 = true, l2 > 0.
// Hand-chosen V1 points (margins by hand from the formula above), each >= 0.1 from every threshold:
//   l1 in the fix region, l1 < 0 (uL = 1.0, uR = 1.1: ut 1.049, ct 1.167, l1 -0.118, delta 0.233);
//   l1 in the fix region, l1 > 0 (uL = 1.25, uR = 1.3: ut 1.274, l1 +0.107);
//   the two mirror images for l3 (u negated: l3 +0.118 and -0.107 in the fix region);
//   subsonic with ut < 0 (abs(l2) on the negative arm, ut ~ -0.3);
//   supersonic right (l1 ~ +0.9 > delta: abs(l1) positive arm) and left (l3 ~ -0.9: abs(l3) negative arm);
//   Sod's shock-tube states with a small common velocity 0.05 (density ratio 8, ut = 0.05 away from the abs kink).
// V2/V3 points additionally sit exactly on the abs(l2) kink: Sod's states at rest (ut == 0 exactly) and equal
// densities with opposite velocities (ut == 0 exactly); abs takes sign(0) = +1.
static const aad::verify::io_spec<9> roe_flux_spec{
    "roe_flux",
    {false, false, false, false, false, false, true, true, true},
    {{0.8, 1.2}, {0.2, 0.6}, {0.8, 1.2}, {0.8, 1.2}, {0.2, 0.6}, {0.8, 1.2}, {0.0, 1.0}, {0.0, 1.0}, {0.0, 1.0}},
    {   // V1 extra points (rL, uL, pL, rR, uR, pR, then 3 ignored output slots)
        {1.0, 1.00, 1.0, 0.9, 1.10, 0.85, 0, 0, 0},    // l1 in the Harten fix, l1 < 0
        {1.0, 1.25, 1.0, 0.9, 1.30, 0.85, 0, 0, 0},    // l1 in the Harten fix, l1 > 0
        {1.0, -1.00, 1.0, 0.9, -1.10, 0.85, 0, 0, 0},  // l3 in the Harten fix, l3 > 0
        {1.0, -1.25, 1.0, 0.9, -1.30, 0.85, 0, 0, 0},  // l3 in the Harten fix, l3 < 0
        {1.1, -0.4, 1.2, 0.9, -0.2, 0.9, 0, 0, 0},     // subsonic, ut < 0
        {1.0, 2.0, 1.0, 1.1, 2.2, 1.1, 0, 0, 0},       // supersonic right, l1 > delta
        {1.0, -2.0, 1.0, 1.1, -2.2, 1.1, 0, 0, 0},     // supersonic left, l3 < -delta
        {1.0, 0.05, 1.0, 0.125, 0.05, 0.1, 0, 0, 0},   // Sod states, small common velocity
    },
    {   // V2/V3 extra points
        {1.0, 1.00, 1.0, 0.9, 1.10, 0.85, 0, 0, 0},    // l1 in the Harten fix
        {1.0, -1.25, 1.0, 0.9, -1.30, 0.85, 0, 0, 0},  // l3 in the Harten fix
        {1.0, 2.0, 1.0, 1.1, 2.2, 1.1, 0, 0, 0},       // supersonic right
        {1.0, 0.0, 1.0, 0.125, 0.0, 0.1, 0, 0, 0},     // Sod at rest: ut == 0 on the abs(l2) kink
        {1.0, 0.3, 1.0, 1.0, -0.3, 0.8, 0, 0, 0},      // equal densities, opposite velocities: ut == 0
    },
};

// Forward on double / dual<double> / long double: pack the flat slots into the array parameters, call, unpack F.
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
    rL = qL[0];
    uL = qL[1];
    pL = qL[2];
    rR = qR[0];
    uR = qR[1];
    pR = qR[2];
    F0 = F[0];
    F1 = F[1];
    F2 = F[2];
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
