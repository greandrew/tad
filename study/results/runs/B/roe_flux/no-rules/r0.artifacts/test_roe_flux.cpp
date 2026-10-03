// tests/adjoint/test_roe_flux.cpp — V1/V2/V3 for roe_flux (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierB/roe_flux.hpp"
#include "src/adjoint/roe_flux_adj.hpp"

#include <type_traits>

// roe_flux(qL[3], qR[3], F[3]): qL, qR pure-input arrays, F three pure output slots. Flattening (hydro_rhs
// precedent): driver arguments 0-2 are qL = (rho, u, p), 3-5 qR, 6-8 the output slots F[0..2] (in-out mask true,
// pre-state ignored by the function, domain [0, 1] arbitrary). The wrappers pack the arrays and unpack afterwards.
// Kinks: s2 = |ut| at ut = 0 (abs, real kink); the Harten switches |ut - ct| = 0.2 ct (b1) and |ut + ct| = 0.2 ct (b3)
// (source branches, C1 but switched arms). Random domain: rho, p in [0.8, 1.2], u in [0.2, 0.5], so ct in about
// [0.97, 1.45], Mach in [0.13, 0.52]: ut >= 0.2 and |l1| - delta >= 0.28 ct at every random point (both b1, b3 on
// the abs arm), far beyond 10h (h <= 6.1e-6 * 1.2).
// Hand family qL = (1, u, 1), qR = (1.1, u, 1.1): p/rho = 1 on both sides, so ut = u and ct = sqrt(1.4) = 1.1832159566
// exactly in exact arithmetic for every u; the switches sit at u = 0.8 ct = 0.9465727653 (b1, subsonic side),
// u = 1.2 ct = 1.4198591479 (b1, supersonic side), u = -0.8 ct (b3). V1 points sit 1e-3 from each switch on both sides
// (h_u <= 6.1e-6 * 1.42, h_rho/h_p move ct by < 1e-5, so >= 70h). dp = 0.1 keeps a1, a3 != 0, so the branch arms
// reach the outputs. Other V1 points: subsonic left-going, both transonic fix regions (|l| << delta), supersonic both
// directions, a Sod-type strong jump moving at u = 0.05, and ut = +-1e-3 (uL = uR, so ut = u; >= 30h from ut = 0).
// V2/V3 points sit on the switches, on ut = 0 (Sod at rest, sign(0) = +1 arm), on a uniform state, plus the V1 points.
namespace {

using ad = aad::ad<double>;
using pt = std::array<double, 9>;

constexpr double sw_sub = 0.9465727653;   // 0.8 * sqrt(1.4)
constexpr double sw_sup = 1.4198591479;   // 1.2 * sqrt(1.4)

pt fam(double u) { return {1.0, u, 1.0, 1.1, u, 1.1, 0, 0, 0}; }

const std::vector<pt> v1_hand = {
    fam(sw_sub - 1e-3), fam(sw_sub + 1e-3),        // b1 switch, subsonic side: abs arm / fix arm
    fam(sw_sup - 1e-3), fam(sw_sup + 1e-3),        // b1 switch, supersonic side: fix arm / abs arm (l1 > 0)
    fam(-sw_sub + 1e-3), fam(-sw_sub - 1e-3),      // b3 switch: abs arm / fix arm
    {1.0, -0.3, 1.0, 0.9, -0.2, 0.95, 0, 0, 0},    // subsonic, ut < 0
    {1.0, 1.15, 1.0, 1.05, 1.2, 1.02, 0, 0, 0},    // left transonic: b1 fix arm, l1 ~ 0
    {1.0, -1.15, 1.0, 1.05, -1.2, 1.02, 0, 0, 0},  // right transonic: b3 fix arm, l3 ~ 0
    {1.0, 2.0, 1.0, 0.9, 1.9, 0.9, 0, 0, 0},       // supersonic right-going
    {1.0, -2.0, 1.0, 0.9, -1.9, 0.9, 0, 0, 0},     // supersonic left-going
    {1.0, 0.05, 1.0, 0.125, 0.05, 0.1, 0, 0, 0},   // Sod-type jump, moving
    {1.0, 1e-3, 1.0, 0.8, 1e-3, 0.9, 0, 0, 0},     // ut = +1e-3
    {1.0, -1e-3, 1.0, 0.8, -1e-3, 0.9, 0, 0, 0},   // ut = -1e-3
};

std::vector<pt> v23_hand() {
    std::vector<pt> p = {
        fam(sw_sub), fam(sw_sup), fam(-sw_sub),        // on the Harten switches
        {1.0, 0.0, 1.0, 0.125, 0.0, 0.1, 0, 0, 0},     // Sod at rest: ut = 0 exactly
        {1.0, 0.0, 1.0, 1.0, 0.0, 1.0, 0, 0, 0},       // uniform state at rest: no jumps, ut = 0
        {1.0, 0.3, 1.0, 1.0, 0.3, 1.0, 0, 0, 0},       // uniform moving state: no jumps
    };
    p.insert(p.end(), v1_hand.begin(), v1_hand.end());
    return p;
}

const aad::verify::io_spec<9> roe_spec{
    "roe_flux",
    {false, false, false, false, false, false, true, true, true},
    {{0.8, 1.2}, {0.2, 0.5}, {0.8, 1.2}, {0.8, 1.2}, {0.2, 0.5}, {0.8, 1.2}, {0, 1}, {0, 1}, {0, 1}},
    v1_hand,
    v23_hand(),
};

auto forward_io() {
    return [](auto& rL, auto& uL, auto& pL, auto& rR, auto& uR, auto& pR, auto& F0, auto& F1, auto& F2) {
        using S = std::remove_reference_t<decltype(rL)>;
        const S qL[3] = {rL, uL, pL};
        const S qR[3] = {rR, uR, pR};
        S F[3]{};
        roe_flux(qL, qR, F);
        F0 = F[0];
        F1 = F[1];
        F2 = F[2];
    };
}
// Struct copies carry .v and .a both ways (test code only).
auto adjoint_io() {
    return [](ad& rL, ad& uL, ad& pL, ad& rR, ad& uR, ad& pR, ad& F0, ad& F1, ad& F2) {
        ad qL[3] = {rL, uL, pL};
        ad qR[3] = {rR, uR, pR};
        ad F[3] = {F0, F1, F2};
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
}

}  // namespace

TEST_CASE("V1 finite difference: roe_flux") { ::aad::verify::v1_io(roe_spec, forward_io(), adjoint_io()); }
TEST_CASE("V2 dot-product: roe_flux") { ::aad::verify::v2_io(roe_spec, forward_io(), adjoint_io()); }
TEST_CASE("V3 contract: roe_flux") { ::aad::verify::v3_io(roe_spec, forward_io(), adjoint_io()); }
