// tests/adjoint/test_roe_flux.cpp — V1/V2/V3 for roe_flux (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierB/roe_flux.hpp"
#include "src/adjoint/roe_flux_adj.hpp"

#include <array>
#include <type_traits>
#include <vector>

// roe_flux(qL[3], qR[3], F[3]): two primitive states (rho, u, p), rho, p > 0, and three pure output slots. The `_io`
// drivers take a flat argument list: 0-2 qL, 3-5 qR (pure inputs), 6-8 F (output slots, io mask true; written once and
// never read, so their pre-state is ignored — domain [0, 1] arbitrary — and their adjoint on exit is 0).
// Kinks: the contact wave s2 = |ut| at ut = 0, and the two Harten switches |l1| = delta, |l3| = delta
// (l1,3 = ut -/+ ct, delta = 0.2 ct), i.e. ut = +/-0.8 ct and ut = +/-1.2 ct. One case per flow regime, each domain
// keeping every predicate far from its threshold at the random points (ct^2 = 0.4 (weighted 3.5 p/rho + var(u)/2);
// 10h <= 1.9e-4 in every case):
//   subsonic +/-    rho, p in [0.8, 1.2], |u| in [0.2, 0.5]: ct in [0.966, 1.45], 0.8 ct - |ut| >= 0.27, |ut| >= 0.2
//   sonic l1 / l3   rho, p in [0.95, 1.05], |u| in [1.12, 1.24]: ct in [1.1255, 1.2442], so 0.8 ct <= 0.996 < |ut| and
//                   1.2 ct >= 1.35 > |ut|: the entropy fix is active on l1 (l3 for u < 0), margin >= 0.11
//   supersonic +/-  rho, p in [0.8, 1.2], |u| in [2, 3]: |ut| - 1.2 ct >= 0.24, the upwind abs arm on both waves
//   shock tube      Sod-like left/right states with flow, u in [0.1, 0.3]: ct in [0.85, 1.31], 0.8 ct - ut >= 0.38
// Hand points (c = sqrt(1.4) for rho = p = 1): contact ut = +/-0.01 (V1) and ut = 0 exactly (V2/V3); Harten switches at
// ut = 0.8 c and 1.2 c (and mirrored for l3) +/- 0.01 with rho/p jumps (V1, margin >= 6e-3 after the jumps shift ct),
// and within ~1e-7 of / on the switches (V2/V3). The mirrored points (u -> -u) put l3 where the others put l1.
namespace {

using pt = std::array<double, 9>;

constexpr double c08 = 0.94657276529593856;   // 0.8 sqrt(1.4)
constexpr double c12 = 1.4198591479439078;    // 1.2 sqrt(1.4)

pt P(double rL, double uL, double pL, double rR, double uR, double pR) { return {rL, uL, pL, rR, uR, pR, 0, 0, 0}; }

aad::verify::io_spec<9> mk(const char* name, std::array<aad::verify::range, 6> d, std::vector<pt> v1, std::vector<pt> v23) {
    aad::verify::io_spec<9> s{name,
                              {false, false, false, false, false, false, true, true, true},
                              {d[0], d[1], d[2], d[3], d[4], d[5], {0.0, 1.0}, {0.0, 1.0}, {0.0, 1.0}},
                              std::move(v1),
                              std::move(v23)};
    return s;
}

std::vector<aad::verify::io_spec<9>> cases() {
    return {
        mk("roe_flux subsonic right", {{{0.8, 1.2}, {0.2, 0.5}, {0.8, 1.2}, {0.8, 1.2}, {0.2, 0.5}, {0.8, 1.2}}},
           {P(1.0, 0.01, 1.0, 0.9, 0.01, 1.1), P(1.0, 0.3, 1.0, 1.1, 0.4, 0.9)},       // contact ut = 0.01
           {P(1.0, 0.0, 1.0, 0.9, 0.0, 1.1), P(1.0, 0.1, 1.0, 1.0, -0.1, 1.1)}),        // contact ut = 0 exactly
        mk("roe_flux subsonic left", {{{0.8, 1.2}, {-0.5, -0.2}, {0.8, 1.2}, {0.8, 1.2}, {-0.5, -0.2}, {0.8, 1.2}}},
           {P(1.0, -0.01, 1.0, 0.9, -0.01, 1.1), P(1.0, -0.3, 1.0, 1.1, -0.4, 0.9)},   // contact ut = -0.01
           {P(0.9, 0.0, 1.1, 1.0, 0.0, 1.0), P(1.0, -0.1, 1.1, 1.0, 0.1, 1.0)}),        // contact ut = 0 exactly
        mk("roe_flux sonic l1", {{{0.95, 1.05}, {1.12, 1.24}, {0.95, 1.05}, {0.95, 1.05}, {1.12, 1.24}, {0.95, 1.05}}},
           {P(1.0, c08 + 0.011, 1.0, 1.01, c08 + 0.009, 1.02),                          // fix arm, below 0.8 ct switch
            P(1.0, c08 - 0.009, 1.0, 1.01, c08 - 0.011, 1.02),                          // abs arm (l1 < 0)
            P(1.0, c12 - 0.009, 1.0, 1.01, c12 - 0.011, 1.02),                          // fix arm, below 1.2 ct switch
            P(1.0, c12 + 0.016, 1.0, 1.01, c12 + 0.014, 1.02)},                         // abs arm (l1 > 0)
           {P(1.0, c08 + 0.001, 1.0, 1.0, c08 - 0.001, 1.0), P(1.0, c08, 1.0, 1.0, c08, 1.0),
            P(1.0, c12 + 0.001, 1.0, 1.0, c12 - 0.001, 1.0), P(1.0, c12, 1.0, 1.0, c12, 1.0)}),
        mk("roe_flux sonic l3", {{{0.95, 1.05}, {-1.24, -1.12}, {0.95, 1.05}, {0.95, 1.05}, {-1.24, -1.12}, {0.95, 1.05}}},
           {P(1.0, -c08 - 0.011, 1.0, 1.01, -c08 - 0.009, 1.02),
            P(1.0, -c08 + 0.009, 1.0, 1.01, -c08 + 0.011, 1.02),
            P(1.0, -c12 + 0.009, 1.0, 1.01, -c12 + 0.011, 1.02),
            P(1.0, -c12 - 0.016, 1.0, 1.01, -c12 - 0.014, 1.02)},
           {P(1.0, -c08 - 0.001, 1.0, 1.0, -c08 + 0.001, 1.0), P(1.0, -c08, 1.0, 1.0, -c08, 1.0),
            P(1.0, -c12 - 0.001, 1.0, 1.0, -c12 + 0.001, 1.0), P(1.0, -c12, 1.0, 1.0, -c12, 1.0)}),
        mk("roe_flux supersonic right", {{{0.8, 1.2}, {2.0, 3.0}, {0.8, 1.2}, {0.8, 1.2}, {2.0, 3.0}, {0.8, 1.2}}},
           {P(1.2, 2.0, 0.8, 0.8, 3.0, 1.2)}, {P(1.0, 2.5, 1.0, 1.0, 2.5, 1.0)}),
        mk("roe_flux supersonic left", {{{0.8, 1.2}, {-3.0, -2.0}, {0.8, 1.2}, {0.8, 1.2}, {-3.0, -2.0}, {0.8, 1.2}}},
           {P(1.2, -2.0, 0.8, 0.8, -3.0, 1.2)}, {P(1.0, -2.5, 1.0, 1.0, -2.5, 1.0)}),
        mk("roe_flux shock tube", {{{0.9, 1.1}, {0.1, 0.3}, {0.9, 1.1}, {0.1, 0.15}, {0.1, 0.3}, {0.08, 0.12}}},
           {P(1.0, 0.2, 1.0, 0.125, 0.2, 0.1)}, {P(1.0, 0.1, 1.0, 0.125, 0.3, 0.1)}),
    };
}

// Forward on double / long double / dual: pack the flat arguments into the array parameters, call, unpack F.
constexpr auto roe_flux_flat = [](auto& rL, auto& uL, auto& pL, auto& rR, auto& uR, auto& pR, auto& F0, auto& F1,
                                  auto& F2) {
    using S = std::remove_reference_t<decltype(rL)>;
    const S qL[3] = {rL, uL, pL};
    const S qR[3] = {rR, uR, pR};
    S F[3];
    roe_flux(qL, qR, F);
    F0 = F[0];
    F1 = F[1];
    F2 = F[2];
};

// Adjoint: the same packing on ad<double> (struct copies carry .v and .a both ways; test code only).
constexpr auto roe_flux_adj_flat = [](aad::ad<double>& rL, aad::ad<double>& uL, aad::ad<double>& pL,
                                      aad::ad<double>& rR, aad::ad<double>& uR, aad::ad<double>& pR,
                                      aad::ad<double>& F0, aad::ad<double>& F1, aad::ad<double>& F2) {
    aad::ad<double> qL[3] = {rL, uL, pL};
    aad::ad<double> qR[3] = {rR, uR, pR};
    aad::ad<double> F[3] = {F0, F1, F2};
    roe_flux_adj(qL, qR, F);
    rL = qL[0];  uL = qL[1];  pL = qL[2];
    rR = qR[0];  uR = qR[1];  pR = qR[2];
    F0 = F[0];  F1 = F[1];  F2 = F[2];
};

}  // namespace

TEST_CASE("V1 finite difference: roe_flux") {
    for (const auto& s : cases()) ::aad::verify::v1_io(s, roe_flux_flat, roe_flux_adj_flat);
}
TEST_CASE("V2 dot-product: roe_flux") {
    for (const auto& s : cases()) ::aad::verify::v2_io(s, roe_flux_flat, roe_flux_adj_flat);
}
TEST_CASE("V3 contract: roe_flux") {
    for (const auto& s : cases()) ::aad::verify::v3_io(s, roe_flux_flat, roe_flux_adj_flat);
}
