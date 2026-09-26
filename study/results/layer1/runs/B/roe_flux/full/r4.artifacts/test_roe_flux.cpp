// tests/adjoint/test_roe_flux.cpp — V1/V2/V3 for roe_flux (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierB/roe_flux.hpp"
#include "src/adjoint/roe_flux_adj.hpp"

#include <type_traits>

// roe_flux(qL[3], qR[3], F[3]): two pure-input primitive states (rho, u, p) and a pure output array F[3].
// The `_io` drivers take a flat argument list: arguments 0-2 are qL, 3-5 qR (inputs), 6-8 the F slots
// (io mask true, written once and never read, so their pre-state is ignored and their adjoint on exit is 0).
// Kinks: the contact wave s2 = |ut| at ut = 0; the Harten switches |l1| >= delta and |l3| >= delta
// (l1 = ut - ct, l3 = ut + ct, delta = 0.2 ct), i.e. ut = +-0.8 ct and ut = +-1.2 ct.
// Random domain: rho in [0.5, 1.2], u in [0.2, 0.5], p in [0.8, 1.5] on both sides. Then ut in [0.2, 0.5]
// (convex combination) and ct^2 >= min(cL^2, cR^2) >= 1.4 * 0.8 / 1.2, ct >= 0.966, so |l1| - delta =
// 0.8 ct - ut >= 0.27, |l3| - delta >= 0.97, ut >= 0.2: every predicate is far (>> 10h) from its threshold,
// and the random points take the |l1|, |l3| arms with ut > 0.
// Hand-chosen V1 points (margins computed in closed form, all >= 0.005 >> 10h ~ 6e-5 in u):
//   sonic 1-wave (Harten fix on s1): qL = (1, 1.10, 1), qR = (0.9, 1.25, 0.95): ut = 1.173, ct = 1.200, |l1| - delta = -0.21;
//   sonic 3-wave (Harten fix on s3): the mirror with u -> -u;
//   subsonic with ut < 0 (abs arm -l2); supersonic right (l1 > 0) and left (l3 < 0);
//   either side of the contact kink: ut = +-0.0057;
//   either side of each Harten switch, with qL = (1, u, 1), qR = (0.9, u, 0.95) so ut = u, ct = 1.1991 and the
//   wave strengths are nonzero: thresholds u = +-0.9593 and u = +-1.4389, points u = +-0.94, +-0.98, +-1.42, +-1.46
//   (margins ~0.02).
// V2/V3 extra points: the same, plus ut = 0 exactly (contact kink), a point numerically on the l1 switch
// (identical states rho = p = 1, u = 0.8 sqrt(1.4)), and identical states (all jumps zero).
static const aad::verify::io_spec<9> roe_flux_spec{
    "roe_flux",
    {false, false, false, false, false, false, true, true, true},
    {{0.5, 1.2}, {0.2, 0.5}, {0.8, 1.5}, {0.5, 1.2}, {0.2, 0.5}, {0.8, 1.5}, {0.0, 1.0}, {0.0, 1.0}, {0.0, 1.0}},
    {   // V1 extra points (rhoL, uL, pL, rhoR, uR, pR, then 3 ignored slots)
        {1.0,  1.10, 1.0, 0.9,  1.25, 0.95, 0, 0, 0},   // sonic 1-wave, s1 fix arm
        {1.0, -1.10, 1.0, 0.9, -1.25, 0.95, 0, 0, 0},   // sonic 3-wave, s3 fix arm
        {1.2, -0.40, 1.1, 0.8, -0.20, 0.90, 0, 0, 0},   // subsonic, ut < 0
        {1.0,  2.50, 1.0, 0.8,  2.20, 0.70, 0, 0, 0},   // supersonic, l1 > 0
        {1.0, -2.50, 1.0, 0.8, -2.20, 0.70, 0, 0, 0},   // supersonic, l3 < 0
        {1.0,  0.03, 1.0, 0.9, -0.02, 0.95, 0, 0, 0},   // contact kink, ut = +0.0057
        {1.0, -0.03, 1.0, 0.9,  0.02, 0.95, 0, 0, 0},   // contact kink, ut = -0.0057
        {1.0,  0.94, 1.0, 0.9,  0.94, 0.95, 0, 0, 0},   // l1 switch at 0.8 ct: abs arm
        {1.0,  0.98, 1.0, 0.9,  0.98, 0.95, 0, 0, 0},   // l1 switch at 0.8 ct: fix arm
        {1.0,  1.42, 1.0, 0.9,  1.42, 0.95, 0, 0, 0},   // l1 switch at 1.2 ct: fix arm
        {1.0,  1.46, 1.0, 0.9,  1.46, 0.95, 0, 0, 0},   // l1 switch at 1.2 ct: abs arm (l1 > 0)
        {1.0, -0.94, 1.0, 0.9, -0.94, 0.95, 0, 0, 0},   // l3 switch at -0.8 ct: abs arm
        {1.0, -0.98, 1.0, 0.9, -0.98, 0.95, 0, 0, 0},   // l3 switch at -0.8 ct: fix arm
        {1.0, -1.42, 1.0, 0.9, -1.42, 0.95, 0, 0, 0},   // l3 switch at -1.2 ct: fix arm
        {1.0, -1.46, 1.0, 0.9, -1.46, 0.95, 0, 0, 0},   // l3 switch at -1.2 ct: abs arm (l3 < 0)
    },
    {   // V2/V3 extra points
        {1.0,  1.10, 1.0, 0.9,  1.25, 0.95, 0, 0, 0},
        {1.0, -1.10, 1.0, 0.9, -1.25, 0.95, 0, 0, 0},
        {1.2, -0.40, 1.1, 0.8, -0.20, 0.90, 0, 0, 0},
        {1.0,  2.50, 1.0, 0.8,  2.20, 0.70, 0, 0, 0},
        {1.0, -2.50, 1.0, 0.8, -2.20, 0.70, 0, 0, 0},
        {1.0,  0.03, 1.0, 0.9, -0.02, 0.95, 0, 0, 0},
        {1.0, -0.03, 1.0, 0.9,  0.02, 0.95, 0, 0, 0},
        {1.0,  0.94, 1.0, 0.9,  0.94, 0.95, 0, 0, 0},
        {1.0,  0.98, 1.0, 0.9,  0.98, 0.95, 0, 0, 0},
        {1.0,  1.42, 1.0, 0.9,  1.42, 0.95, 0, 0, 0},
        {1.0,  1.46, 1.0, 0.9,  1.46, 0.95, 0, 0, 0},
        {1.0, -0.94, 1.0, 0.9, -0.94, 0.95, 0, 0, 0},
        {1.0, -0.98, 1.0, 0.9, -0.98, 0.95, 0, 0, 0},
        {1.0, -1.42, 1.0, 0.9, -1.42, 0.95, 0, 0, 0},
        {1.0, -1.46, 1.0, 0.9, -1.46, 0.95, 0, 0, 0},
        {1.0,  0.0,  1.0, 0.9,  0.0,  0.95, 0, 0, 0},                     // ut = 0 exactly (contact kink)
        {1.0,  0.9465727652959386, 1.0, 1.0, 0.9465727652959386, 1.0, 0, 0, 0},   // on the l1 switch (u = 0.8 sqrt(1.4))
        {0.8,  0.3,  1.2, 0.8,  0.3,  1.2,  0, 0, 0},                     // identical states, zero jumps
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
