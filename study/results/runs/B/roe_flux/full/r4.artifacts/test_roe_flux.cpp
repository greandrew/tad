// tests/adjoint/test_roe_flux.cpp — V1/V2/V3 for roe_flux (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierB/roe_flux.hpp"
#include "src/adjoint/roe_flux_adj.hpp"

#include <type_traits>

// roe_flux(qL[3], qR[3], F[3]): Roe flux of the 1-D Euler equations with Harten's entropy fix. Two pure-input
// arrays (rho, u, p) and one pure output array F. The `_io` drivers take a flat argument list: arguments 0-2 are
// qL, 3-5 qR (pure inputs), 6-8 the F slots (io mask true); the pack below builds the C arrays for the call and
// unpacks afterwards. F is written once and never read, so its pre-state is ignored (domain [0, 1] arbitrary) and
// its adjoint on exit is 0 whatever the seed.
// Constraints: rho, p > 0 (sqrt(rho), and ct^2 >= min(cL^2, cR^2) > 0 for the Roe average).
// Kinks: |l1| = delta and |l3| = delta (recorded branches b1, b3; C1 there), l2 = ut = 0 (abs, a true kink).
// Random domain rho, p in [0.5, 2], u in [0.05, 0.3]: ut is a convex combination of uL, uR so ut >= 0.05; ct >= 0.59,
// so |l1| - delta = 0.8 ct - ut >= 0.17 and |l3| - delta = 0.8 ct + ut > 0.5 — every predicate is orders of magnitude
// beyond 10h (h <= 1.2e-5) at every random point (both acoustic waves on the abs arm, ut > 0).
// Hand-chosen V1 points (rL, uL, pL, rR, uR, pR, then 3 ignored F slots), margins computed by hand:
//   subsonic ut > 0 (both abs arms, |l1| - delta ~ 0.7); subsonic ut < 0 (ut ~ -0.3);
//   transonic right-going (ut 1.1747, ct 1.1544: l1 = 0.020, delta = 0.231, fix arm on s1, margin 0.21);
//   its mirror (fix arm on s3, l1 abs arm negative); supersonic right (l1 > delta, abs arm with sign +);
//   supersonic left (l3 < -delta, abs arm with sign -).
// V2/V3 additionally sit on the kinks: ut = 0 exactly (uL = uR = 0), |l1| = delta and |l3| = delta (uniform state,
// u = +-0.8 c), and the sonic point l1 = 0 inside the fix arm (uniform state, u = c), c = sqrt(1.4).
static const aad::verify::io_spec<9> roe_flux_spec{
    "roe_flux",
    {false, false, false, false, false, false, true, true, true},
    {{0.5, 2.0}, {0.05, 0.3}, {0.5, 2.0}, {0.5, 2.0}, {0.05, 0.3}, {0.5, 2.0}, {0.0, 1.0}, {0.0, 1.0}, {0.0, 1.0}},
    {   // V1 extra points
        {1.0, 0.3, 1.0, 0.8, 0.2, 0.9, 0, 0, 0},            // subsonic, ut > 0
        {1.2, -0.4, 1.5, 0.9, -0.2, 1.1, 0, 0, 0},          // subsonic, ut < 0
        {1.0, 1.2, 1.0, 1.05, 1.15, 0.95, 0, 0, 0},         // transonic: entropy fix on s1
        {1.0, -1.2, 1.0, 1.05, -1.15, 0.95, 0, 0, 0},       // transonic: entropy fix on s3
        {1.0, 3.0, 1.0, 0.9, 2.8, 0.8, 0, 0, 0},            // supersonic right: l1 > delta
        {1.0, -3.0, 1.0, 0.9, -2.8, 0.8, 0, 0, 0},          // supersonic left: l3 < -delta
    },
    {   // V2/V3 extra points
        {1.0, 0.3, 1.0, 0.8, 0.2, 0.9, 0, 0, 0},
        {1.2, -0.4, 1.5, 0.9, -0.2, 1.1, 0, 0, 0},
        {1.0, 1.2, 1.0, 1.05, 1.15, 0.95, 0, 0, 0},
        {1.0, -1.2, 1.0, 1.05, -1.15, 0.95, 0, 0, 0},
        {1.0, 3.0, 1.0, 0.9, 2.8, 0.8, 0, 0, 0},
        {1.0, -3.0, 1.0, 0.9, -2.8, 0.8, 0, 0, 0},
        {1.0, 0.0, 1.0, 0.5, 0.0, 0.8, 0, 0, 0},                                            // ut = 0 (abs kink)
        {1.0, 0.94657276529593856, 1.0, 1.0, 0.94657276529593856, 1.0, 0, 0, 0},          // |l1| = delta
        {1.0, -0.94657276529593856, 1.0, 1.0, -0.94657276529593856, 1.0, 0, 0, 0},        // |l3| = delta
        {1.0, 1.1832159566199232, 1.0, 1.0, 1.1832159566199232, 1.0, 0, 0, 0},            // l1 = 0 (sonic)
    },
};

// Pack the flat slots into qL[], qR[], F[], call, unpack (struct copies carry .v and .a both ways; test code only).
template <class S, class... A>
static void roe_flux_pack(S& a0, A&... a) {
    static_assert(sizeof...(a) + 1 == 9);
    static_assert((std::is_same_v<S, A> && ...));
    S* p[9] = {&a0, &a...};
    S qL[3];
    S qR[3];
    S F[3];
    for (int i = 0; i < 3; ++i) { qL[i] = *p[i]; qR[i] = *p[3 + i]; F[i] = *p[6 + i]; }
    if constexpr (std::is_same_v<S, aad::ad<double>>) {
        roe_flux_adj(qL, qR, F);
    } else {
        roe_flux(qL, qR, F);
    }
    for (int i = 0; i < 3; ++i) { *p[i] = qL[i]; *p[3 + i] = qR[i]; *p[6 + i] = F[i]; }
}

static constexpr auto roe_flux_flat     = [](auto&... a) { roe_flux_pack(a...); };   // double / dual<double>
static constexpr auto roe_flux_adj_flat = [](auto&... a) { roe_flux_pack(a...); };   // ad<double>

TEST_CASE("V1 finite difference: roe_flux") {
    ::aad::verify::v1_io(roe_flux_spec, roe_flux_flat, roe_flux_adj_flat);
}
TEST_CASE("V2 dot-product: roe_flux") {
    ::aad::verify::v2_io(roe_flux_spec, roe_flux_flat, roe_flux_adj_flat);
}
TEST_CASE("V3 contract: roe_flux") {
    ::aad::verify::v3_io(roe_flux_spec, roe_flux_flat, roe_flux_adj_flat);
}
