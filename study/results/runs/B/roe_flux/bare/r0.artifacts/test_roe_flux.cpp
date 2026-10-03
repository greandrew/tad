// tests/adjoint/test_roe_flux.cpp — V1/V2/V3 for roe_flux (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierB/roe_flux.hpp"
#include "src/adjoint/roe_flux_adj.hpp"

#include <string>
#include <type_traits>
#include <vector>

// roe_flux(qL[3], qR[3], F[3]): qL = (rL, uL, pL), qR = (rR, uR, pR) differentiated, F three output slots.
// Flattening (hydro_rhs precedent): driver arguments 0-5 are rL, uL, pL, rR, uR, pR (pure inputs); for the io driver
// 6-8 are the output slots F[0..2] (in-out mask true, pre-state ignored by the function, domain [0, 1] arbitrary).
// Projections: V2/V3 also run once per output alone (scalar driver on F[k], other seeds 0), so each output is compared
// at its own scale (F[2] ~ u^3 and F[0] ~ u differ by 1e4 in the SI case).
// Kinks: s2 = |ut| at ut = 0 (V1 points keep |ut| >= 0.05 >> 10h; ut = 0 exactly is a V2/V3 point: equal densities with
// uL = -uR, and the Sod tube at rest). The Harten switch |l| = delta is C1 (both arms give value delta and partials
// sign(l) in l and 0 in delta there), so the sonic cases sample both arms at random points.
// Cases: subsonic left/right-moving (fix inactive), transonic with ut ~ +ct (l1 inside the fix) and ut ~ -ct (l3 inside
// the fix), supersonic (all eigenvalues positive), a Sod-like strong jump with small velocities of either sign, and
// SI-unit air (rho ~ 1.2 kg/m^3, p ~ 1e5 Pa, u ~ 100 m/s).
namespace {

using ad = aad::ad<double>;
using pt6 = std::array<double, 6>;   // rL, uL, pL, rR, uR, pR
using aad::verify::range;

struct roe_case {
    const char* name;
    range r, u, p;   // same domain for the left and right state
    std::vector<pt6> v1;
    std::vector<pt6> v23;
};

const roe_case cases[] = {
    {"subsonic right", {0.5, 2.0}, {0.1, 0.5}, {0.5, 2.0},
     {{1.0, 0.3, 1.0, 0.8, 0.2, 0.7}},
     {{1.0, 0.3, 1.0, 1.0, 0.3, 1.0}}},                        // equal states: all jumps zero
    {"subsonic left", {0.5, 2.0}, {-0.5, -0.1}, {0.5, 2.0},
     {{1.2, -0.4, 1.5, 0.9, -0.2, 0.8}},
     {{1.0, -0.3, 1.0, 1.0, -0.3, 1.0}}},
    {"transonic +", {0.8, 1.2}, {1.0, 1.35}, {0.8, 1.2},
     {{1.0, 1.1, 1.0, 0.9, 1.25, 0.85}, {1.0, 1.18, 1.0, 1.05, 1.2, 1.1}},
     {{1.0, 1.1, 1.0, 0.9, 1.25, 0.85}}},
    {"transonic -", {0.8, 1.2}, {-1.35, -1.0}, {0.8, 1.2},
     {{1.0, -1.1, 1.0, 0.9, -1.25, 0.85}, {1.0, -1.18, 1.0, 1.05, -1.2, 1.1}},
     {{1.0, -1.1, 1.0, 0.9, -1.25, 0.85}}},
    {"supersonic", {0.5, 2.0}, {2.0, 3.0}, {0.5, 2.0},
     {{1.0, 2.5, 1.0, 0.5, 2.2, 0.6}},
     {{1.0, 2.5, 1.0, 0.5, 2.2, 0.6}}},
    {"sod", {0.1, 1.0}, {-0.3, 0.3}, {0.1, 1.0},
     {{1.0, 0.05, 1.0, 0.125, 0.05, 0.1}, {1.0, -0.05, 1.0, 0.125, -0.05, 0.1}},
     {{1.0, 0.0, 1.0, 0.125, 0.0, 0.1}, {0.5, 0.2, 0.6, 0.5, -0.2, 0.3}}},   // ut = 0 exactly (s2 kink)
    {"air SI", {0.5, 1.5}, {50.0, 150.0}, {5e4, 1.5e5},
     {{1.225, 100.0, 101325.0, 1.0, 80.0, 8e4}},
     {{1.225, 100.0, 101325.0, 1.0, 80.0, 8e4}}},
};

// ---- all three outputs: io driver, 9 flat arguments ----
std::vector<std::array<double, 9>> widen_io(const std::vector<pt6>& p) {
    std::vector<std::array<double, 9>> q;
    for (const auto& a : p) q.push_back({a[0], a[1], a[2], a[3], a[4], a[5], 0, 0, 0});
    return q;
}
aad::verify::io_spec<9> io_spec(const roe_case& c, const std::string& name) {
    return aad::verify::io_spec<9>{
        name.c_str(),
        {false, false, false, false, false, false, true, true, true},
        {c.r, c.u, c.p, c.r, c.u, c.p, {0, 1}, {0, 1}, {0, 1}},
        widen_io(c.v1),
        widen_io(c.v23)};
}
auto forward_io() {
    return [](auto& rL, auto& uL, auto& pL, auto& rR, auto& uR, auto& pR, auto& f0, auto& f1, auto& f2) {
        using S = std::remove_reference_t<decltype(rL)>;
        const S qL[3] = {rL, uL, pL};
        const S qR[3] = {rR, uR, pR};
        S F[3]{};
        roe_flux(qL, qR, F);
        f0 = F[0];
        f1 = F[1];
        f2 = F[2];
    };
}
// Struct copies carry .v and .a both ways (test code only).
auto adjoint_io() {
    return [](ad& rL, ad& uL, ad& pL, ad& rR, ad& uR, ad& pR, ad& f0, ad& f1, ad& f2) {
        ad qL[3] = {rL, uL, pL};
        ad qR[3] = {rR, uR, pR};
        ad F[3] = {f0, f1, f2};
        roe_flux_adj(qL, qR, F);
        rL = qL[0];
        uL = qL[1];
        pL = qL[2];
        rR = qR[0];
        uR = qR[1];
        pR = qR[2];
        f0 = F[0];
        f1 = F[1];
        f2 = F[2];
    };
}

// ---- one output alone: scalar driver, other seeds 0 ----
aad::verify::spec<6> proj_spec(const roe_case& c, const std::string& name) {
    return aad::verify::spec<6>{name.c_str(), {c.r, c.u, c.p, c.r, c.u, c.p}, c.v1, c.v23};
}
auto forward_proj(int k) {
    return [k](auto rL, auto uL, auto pL, auto rR, auto uR, auto pR) {
        using S = decltype(rL);
        const S qL[3] = {rL, uL, pL};
        const S qR[3] = {rR, uR, pR};
        S F[3]{};
        roe_flux(qL, qR, F);
        return F[k];
    };
}
auto adjoint_proj(int k) {
    return [k](ad& rL, ad& uL, ad& pL, ad& rR, ad& uR, ad& pR, ad& o) {
        ad qL[3] = {rL, uL, pL};
        ad qR[3] = {rR, uR, pR};
        ad F[3]{};
        F[k].a = o.a;
        roe_flux_adj(qL, qR, F);
        rL = qL[0];
        uL = qL[1];
        pL = qL[2];
        rR = qR[0];
        uR = qR[1];
        pR = qR[2];
        o.v = F[k].v;
        o.a = F[k].a;
    };
}

std::string case_name(const roe_case& c, const char* what) { return std::string("roe_flux ") + c.name + " " + what; }
const char* const out_name[3] = {"F0", "F1", "F2"};

}  // namespace

TEST_CASE("V1 finite difference: roe_flux") {
    for (const auto& c : cases) {
        const std::string n = case_name(c, "all");
        ::aad::verify::v1_io(io_spec(c, n), forward_io(), adjoint_io());
    }
}
TEST_CASE("V2 dot-product: roe_flux") {
    for (const auto& c : cases) {
        const std::string n = case_name(c, "all");
        ::aad::verify::v2_io(io_spec(c, n), forward_io(), adjoint_io());
        for (int k = 0; k < 3; ++k) {
            const std::string nk = case_name(c, out_name[k]);
            ::aad::verify::v2(proj_spec(c, nk), forward_proj(k), adjoint_proj(k));
        }
    }
}
TEST_CASE("V3 contract: roe_flux") {
    for (const auto& c : cases) {
        const std::string n = case_name(c, "all");
        ::aad::verify::v3_io(io_spec(c, n), forward_io(), adjoint_io());
        for (int k = 0; k < 3; ++k) {
            const std::string nk = case_name(c, out_name[k]);
            ::aad::verify::v3(proj_spec(c, nk), forward_proj(k), adjoint_proj(k));
        }
    }
}
