// tests/adjoint/test_roe_flux.cpp — V1/V2/V3 for roe_flux (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierB/roe_flux.hpp"
#include "src/adjoint/roe_flux_adj.hpp"

#include <type_traits>

// roe_flux(qL[3], qR[3], F[3]): two pure-input primitive states (rho, u, p) and one fixed-size array output of
// three slots. The `_io` drivers take a flat argument list: 0-2 qL, 3-5 qR (pure inputs), 6-8 F (output slots,
// io mask true). F is written once and never read, so its pre-state is ignored (domain [0, 1] arbitrary) and its
// adjoint on exit is 0 whatever the seed. The lambdas pack the flat arguments into C arrays and unpack afterwards.
// Kinks: s2 = |ut| at ut = 0; the Harten switches b1 (|ut - ct| >= 0.2 ct) and b2 (|ut + ct| >= 0.2 ct), where
// s1/s3 are C1 but not C2 (treated as kinks for V1). Random domain rho, p in [0.8, 1.2], u in [0.2, 0.6]: ut >= 0.2,
// ct >= ~0.97, so |l1| - delta >= ~0.17 and |l3| - delta >= ~0.9 (both unfixed arms), far beyond 10h (h <= 7.3e-6).
// For equal states (rho = p = 1) ct = sqrt(1.4) = 1.183216, delta = 0.236643, and the b1 flip is at u = 0.8 ct =
// 0.946573 (b2 at u = -0.946573). V1 hand points: u = +-0.94 (unfixed, margin 6.6e-3) and u = +-0.95 (fixed, margin
// 3.4e-3), both >= 50x the predicate's 10h; transonic states in the fix arm of l1 and of l3 (ut ~ +-1.12, |l| < 0.1,
// delta ~ 0.23); ut < 0 (other arm of |ut|); a Sod-like strong jump with u = 0.05 (ut = 0.05 >= 10^3 h from 0).
// V2/V3 add the points exactly on the kinks: Sod with u = 0 (ut = 0, sign(0) = +1), equal states with u = +-ct
// (p = 1.5625/1.4, ct = 1.25, u = +-1: |l| = delta up to rounding, either arm), and equal states (all jumps zero).
static const aad::verify::io_spec<9> roe_flux_spec{
    "roe_flux",
    {false, false, false, false, false, false, true, true, true},
    {{0.8, 1.2}, {0.2, 0.6}, {0.8, 1.2}, {0.8, 1.2}, {0.2, 0.6}, {0.8, 1.2}, {0.0, 1.0}, {0.0, 1.0}, {0.0, 1.0}},
    {   // V1 extra points (rhoL, uL, pL, rhoR, uR, pR, then 3 ignored slots)
        {1.0, 0.94, 1.0, 1.0, 0.94, 1.0, 0, 0, 0},       // l1 just unfixed (b1 true)
        {1.0, 0.95, 1.0, 1.0, 0.95, 1.0, 0, 0, 0},       // l1 just fixed (b1 false)
        {1.0, -0.94, 1.0, 1.0, -0.94, 1.0, 0, 0, 0},     // l3 just unfixed (b2 true), ut < 0
        {1.0, -0.95, 1.0, 1.0, -0.95, 1.0, 0, 0, 0},     // l3 just fixed (b2 false), ut < 0
        {1.0, 1.1, 1.0, 1.1, 1.15, 0.95, 0, 0, 0},       // transonic, l1 deep in the fix arm, jumps nonzero
        {1.0, -1.1, 1.0, 1.1, -1.15, 0.95, 0, 0, 0},     // transonic, l3 deep in the fix arm, jumps nonzero
        {1.0, -0.3, 1.0, 0.9, -0.4, 1.1, 0, 0, 0},       // ut < 0, both acoustic waves unfixed
        {1.0, 0.05, 1.0, 0.125, 0.05, 0.1, 0, 0, 0},     // Sod-like jump, ut = 0.05
    },
    {   // V2/V3 extra points
        {1.0, 0.0, 1.0, 0.125, 0.0, 0.1, 0, 0, 0},                     // Sod: ut = 0 exactly (|ut| kink)
        {1.0, 1.0, 1.5625 / 1.4, 1.0, 1.0, 1.5625 / 1.4, 0, 0, 0},     // |l1| = delta (b1 flip)
        {1.0, -1.0, 1.5625 / 1.4, 1.0, -1.0, 1.5625 / 1.4, 0, 0, 0},   // |l3| = delta (b2 flip)
        {1.0, 0.4, 1.0, 1.0, 0.4, 1.0, 0, 0, 0},                       // equal states, all jumps zero
        {1.0, 0.95, 1.0, 1.0, 0.95, 1.0, 0, 0, 0},                     // l1 fixed
        {1.0, -0.95, 1.0, 1.0, -0.95, 1.0, 0, 0, 0},                   // l3 fixed
        {1.0, 1.1, 1.0, 1.1, 1.15, 0.95, 0, 0, 0},                     // transonic, l1 fix arm
        {1.0, -1.1, 1.0, 1.1, -1.15, 0.95, 0, 0, 0},                   // transonic, l3 fix arm
        {1.0, -0.3, 1.0, 0.9, -0.4, 1.1, 0, 0, 0},                     // ut < 0
    },
};

// Forward on double / long double / dual<double>: pack qL, qR, F into arrays, call, unpack F.
static constexpr auto roe_flux_flat = [](auto& rL, auto& uL, auto& pL, auto& rR, auto& uR, auto& pR, auto& F0,
                                         auto& F1, auto& F2) {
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
