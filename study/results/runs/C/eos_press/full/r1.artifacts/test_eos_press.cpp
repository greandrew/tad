// tests/adjoint/test_eos_press.cpp — V1/V2/V3 for eos_press (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierC/eos_press.hpp"
#include "src/adjoint/eos_press_adj.hpp"

// eos_press(rho, T, phase): rho, T differentiated; phase is an R7 int, fixed per case in the wrapper lambdas. The
// source branches (cold curve BM3 / Vinet / Keane, electronic term) are decided by phase alone, so they are not kinks
// in (rho, T): one spec per phase exercises every arm (BM3: 2, 3, 4; Vinet: 0, 1, 5; Keane: 6; electronic: 1).
// The debye3 calls change region where Theta/T or Theta/T0 crosses 4 (Chebyshev | exp-sum; reached by phases 4-6 in
// these domains) and change exp-sum term count where Theta/T crosses xcut/m. Both debye3 region formulas equal D3 to
// rounding, so a region change moves the value by ~1e-16 relative, and an added or dropped exp-sum term is
// ~exp(-708) — both far below V1's resolution (DESIGN §9), so neither is a kink for V1. Theta/T never reaches the
// asymptotic region (> 35.35) here. Domains: physical densities (g/cm^3) and temperatures (K) of each phase in
// MAGRATHEA planets (eta = V0/V > 0, rho > 0, T > 0). Hand-chosen points: MAGRATHEA golden inputs, the reference
// state (eta = 1, T = T0) where one applies, and the domain corners; all go in both the V1 and the V2/V3 lists.
namespace {

struct phase_case {
    const char* name;
    int phase;
    aad::verify::range rho, T;
    std::vector<std::array<double, 2>> pts;
};

const phase_case cases[] = {
    {"eos_press Fe hcp", 0, {8.4, 22.5}, {300.0, 6000.0},
     {{8.4299999999999997, 300.0}, {8.4299999999999997, 1500.0}, {22.466646933414012, 923.13533576699922},
      {8.4, 300.0}, {22.5, 6000.0}}},
    {"eos_press Fe liquid", 1, {7.5, 22.0}, {2000.0, 8000.0},
     {{21.349932416960669, 3200.0}, {7.5, 2000.0}, {22.0, 8000.0}}},
    {"eos_press Fo", 2, {3.2, 4.0}, {300.0, 2500.0},
     {{3.2216968270368671, 300.0}, {3.4535707483384952, 321.31801400877384}, {3.2, 300.0}, {4.0, 2500.0}}},
    {"eos_press Wds", 3, {3.5, 4.4}, {300.0, 2500.0},
     {{3.6665353556109346, 321.55137248848456}, {3.5, 300.0}, {4.4, 2500.0}}},
    {"eos_press Rwd", 4, {3.6, 4.6}, {300.0, 2500.0},
     {{3.9525546434850001, 340.99021912781086}, {3.6, 300.0}, {4.6, 300.0}, {4.6, 2500.0}}},
    {"eos_press Brg", 5, {4.1, 6.0}, {300.0, 4000.0},
     {{4.4908538964257305, 341.24522072586069}, {5.3806851767355415, 426.52598283875744}, {4.1, 300.0},
      {6.0, 4000.0}}},
    {"eos_press PPv", 6, {5.0, 35.0}, {300.0, 5000.0},
     {{5.4325065579985976, 428.0725056107915}, {34.72134444091779, 2629.8994293511628}, {5.0, 300.0},
      {35.0, 5000.0}}},
};

auto forward_at(const phase_case& c) {
    return [ph = c.phase](auto rho, auto T) { return eos_press(rho, T, ph); };
}
auto adjoint_at(const phase_case& c) {
    return [ph = c.phase](aad::ad<double>& rho, aad::ad<double>& T, aad::ad<double>& y) {
        eos_press_adj(rho, T, ph, y);
    };
}

aad::verify::spec<2> make_spec(const phase_case& c) {
    return aad::verify::spec<2>{c.name, {c.rho, c.T}, c.pts, c.pts};
}

}  // namespace

TEST_CASE("V1 finite difference: eos_press") {
    for (const auto& c : cases) ::aad::verify::v1(make_spec(c), forward_at(c), adjoint_at(c));
}
TEST_CASE("V2 dot-product: eos_press") {
    for (const auto& c : cases) ::aad::verify::v2(make_spec(c), forward_at(c), adjoint_at(c));
}
TEST_CASE("V3 contract: eos_press") {
    for (const auto& c : cases) ::aad::verify::v3(make_spec(c), forward_at(c), adjoint_at(c));
}
