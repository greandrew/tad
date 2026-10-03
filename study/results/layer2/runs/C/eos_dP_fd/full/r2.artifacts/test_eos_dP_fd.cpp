// tests/adjoint/test_eos_dP_fd.cpp — V1/V2/V3 for eos_dP_fd (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierC/eos_dP_fd.hpp"
#include "src/adjoint/eos_dP_fd_adj.hpp"

#include <array>
#include <vector>

// eos_dP_fd(rho, T, P, phase, wrt): rho, T, P differentiated; phase (0-6) and wrt (0: d/drho, 1: d/dT) are R7 and fixed
// per case, one case per (phase, wrt). Arms: A = first pass only (!b1), B = second pass accepted (b1 && b2),
// C = second pass rejected (b1 && !b2). b1 compares GSL's rounding estimate `round` with the truncation estimate `trunc`,
// b2 the two passes' error estimates; where these sit at the rounding level of the eos_press differences the arm flips
// within one V1 step (a kink for V1, DESIGN §9).
// Each case has a `stable` spec (V1, V2, V3) whose domain keeps the arm fixed at x +- 10h in every component (h the V1
// step of that domain), plus V1 hand points of the other arms that are fixed at x +- 10h, and a `physical` spec (V2, V3
// only) over the phase's physical (rho, T) domain (as test_eos_press) with P in [0, 200] GPa, where arms are
// rounding-driven. Physical hand points: arm C points where one exists, and one point on the abs kink f = 0 of e3
// (P = P_EOS at the first-pass point x - h, so fm1 == 0 exactly).
// Fixity was checked on dense grids over each stable box (every grid point and its x +- k h, k = -10..10, per component)
// and on each spec's actual V1 points, so it does not rest on the seed.
// Arm coverage in V1: every case covers its dominant arm through the random points; hand points add A (Fe liquid, Brg
// wrt rho) and B (Fo, Wds, Rwd, Brg wrt T; PPv wrt rho). No arm-C point, and no arm-B point for Fe hcp, Fe liquid and
// PPv wrt T, is fixed at x +- 10h (a scan of ~2800 C points found none): those arms are V2/V3 only.
// Fe liquid wrt rho: no box inside eos_press's verified rho 7.0-12.5 is arm-fixed (dense scans: at most 94 % of
// points, best near rho 7.0); the stable box rho 6.0-6.4 (arm B, 4096/4096 grid points fixed) lies below it. eos_press
// there is the same code path (Vinet cold curve, electronic Pth); eos_press_adj passed V1 1.7e-10, V2 8.9e-16, V3 on
// rho 6.0-7.0 x T 1811-5000 for phase 1 when this box was chosen.
// Brg wrt rho: stable box rho 4.0-4.3, T 2650-5000, inside eos_press's verified rho 4.0-6.5 (arm B, 2744/2744 fixed).
// Fe hcp wrt rho: OPEN. No box in rho 8.5-16.5 is arm-fixed at x +- 10h; the arm flips in rho, T and P alike (a 0.001 wide
// rho box is 20-60 % unfixed); 6 of this spec's 8 random points are not fixed. Pending the §9 decision on wrt=rho.
namespace {

using pt = std::array<double, 3>;

// (rho, T, P) with P = eos_press at the first-pass point x - h: f(x - h) = 0 exactly, the kink of abs(fm1) in e3.
pt on_kink(int phase, int wrt, double rho, double T) {
    return wrt == 0 ? pt{rho, T, eos_press(rho - 1E-4, T, phase)} : pt{rho, T, eos_press(rho, T - 1E-2, phase)};
}

struct fd_case {
    int phase;
    int wrt;
    aad::verify::spec<3> stable;     // V1, V2, V3
    aad::verify::spec<3> physical;   // V2, V3 only
};

std::vector<fd_case> cases() {
    return {
        {0, 0,
         {"eos_dP_fd phase 0 Fe hcp wrt rho stable", {{13.9, 14.0}, {3000.0, 6000.0}, {0.0, 1.0}},
          {{13.77, 5141.0, 24.0}, {13.81, 3720.0, 107.0}, {13.51, 3661.0, 76.0}}, {}},
         {"eos_dP_fd phase 0 Fe hcp wrt rho physical", {{8.5, 14.0}, {300.0, 6000.0}, {0.0, 200.0}}, {},
          {{9.2, 300.0, 0.0}, on_kink(0, 0, 11.0, 2500.0)}}},
        {0, 1,
         {"eos_dP_fd phase 0 Fe hcp wrt T stable", {{9.0, 14.0}, {300.0, 6000.0}, {0.0, 20.0}}, {}, {}},
         {"eos_dP_fd phase 0 Fe hcp wrt T physical", {{8.5, 14.0}, {300.0, 6000.0}, {0.0, 200.0}}, {},
          {{10.0, 300.0, 50.0}, on_kink(0, 1, 11.0, 2500.0)}}},
        {1, 0,
         {"eos_dP_fd phase 1 Fe liquid wrt rho stable", {{6.0, 6.4}, {1811.0, 5000.0}, {0.0, 5.0}},
          {{12.3, 7568.0, 12.0}, {12.2, 2630.0, 27.0}, {12.49, 1880.0, 4.0}}, {}},
         {"eos_dP_fd phase 1 Fe liquid wrt rho physical", {{7.0, 12.5}, {1811.0, 8000.0}, {0.0, 200.0}}, {},
          {{9.7, 1811.0, 0.0}, on_kink(1, 0, 10.0, 4000.0)}}},
        {1, 1,
         {"eos_dP_fd phase 1 Fe liquid wrt T stable", {{7.5, 12.5}, {1811.0, 8000.0}, {0.0, 20.0}}, {}, {}},
         {"eos_dP_fd phase 1 Fe liquid wrt T physical", {{7.0, 12.5}, {1811.0, 8000.0}, {0.0, 200.0}}, {},
          {on_kink(1, 1, 10.0, 4000.0)}}},
        {2, 0,
         {"eos_dP_fd phase 2 Fo wrt rho stable", {{3.2, 4.2}, {300.0, 2500.0}, {0.0, 200.0}}, {}, {}},
         {"eos_dP_fd phase 2 Fo wrt rho physical", {{3.2, 4.2}, {300.0, 2500.0}, {0.0, 200.0}}, {},
          {on_kink(2, 0, 3.7, 1500.0)}}},
        {2, 1,
         {"eos_dP_fd phase 2 Fo wrt T stable", {{3.2, 4.2}, {300.0, 2500.0}, {120.0, 200.0}},
          {{3.2, 300.0, 0.0}, {3.27, 370.0, 1.0}}, {}},
         {"eos_dP_fd phase 2 Fo wrt T physical", {{3.2, 4.2}, {300.0, 2500.0}, {0.0, 200.0}}, {},
          {{4.1, 300.0, 50.0}, on_kink(2, 1, 3.7, 1500.0)}}},
        {3, 0,
         {"eos_dP_fd phase 3 Wds wrt rho stable", {{3.4, 4.4}, {300.0, 2500.0}, {0.0, 200.0}}, {}, {}},
         {"eos_dP_fd phase 3 Wds wrt rho physical", {{3.4, 4.4}, {300.0, 2500.0}, {0.0, 200.0}}, {},
          {on_kink(3, 0, 3.9, 1500.0)}}},
        {3, 1,
         {"eos_dP_fd phase 3 Wds wrt T stable", {{3.4, 4.4}, {300.0, 2500.0}, {120.0, 200.0}},
          {{3.4, 300.0, 0.0}, {3.5, 300.0, 0.0}}, {}},
         {"eos_dP_fd phase 3 Wds wrt T physical", {{3.4, 4.4}, {300.0, 2500.0}, {0.0, 200.0}}, {},
          {on_kink(3, 1, 3.9, 1500.0)}}},
        {4, 0,
         {"eos_dP_fd phase 4 Rwd wrt rho stable", {{3.5, 4.1}, {300.0, 2500.0}, {0.0, 200.0}}, {}, {}},
         {"eos_dP_fd phase 4 Rwd wrt rho physical", {{3.5, 4.4}, {300.0, 2500.0}, {0.0, 200.0}}, {},
          {on_kink(4, 0, 4.0, 1500.0)}}},
        {4, 1,
         {"eos_dP_fd phase 4 Rwd wrt T stable", {{3.5, 4.4}, {300.0, 2500.0}, {120.0, 200.0}},
          {{3.5, 300.0, 0.0}, {3.59, 300.0, 0.0}}, {}},
         {"eos_dP_fd phase 4 Rwd wrt T physical", {{3.5, 4.4}, {300.0, 2500.0}, {0.0, 200.0}}, {},
          {on_kink(4, 1, 4.0, 1500.0)}}},
        {5, 0,
         {"eos_dP_fd phase 5 Brg wrt rho stable", {{4.0, 4.3}, {2650.0, 5000.0}, {0.0, 200.0}},
          {{4.89, 842.0, 195.0}, {6.13, 522.0, 23.0}}, {}},
         {"eos_dP_fd phase 5 Brg wrt rho physical", {{4.0, 6.5}, {300.0, 5000.0}, {0.0, 200.0}}, {},
          {{4.7, 300.0, 0.0}, on_kink(5, 0, 5.5, 2500.0)}}},
        {5, 1,
         {"eos_dP_fd phase 5 Brg wrt T stable", {{5.5, 6.5}, {300.0, 5000.0}, {0.0, 20.0}}, {{4.23, 316.0, 5.0}}, {}},
         {"eos_dP_fd phase 5 Brg wrt T physical", {{4.0, 6.5}, {300.0, 5000.0}, {0.0, 200.0}}, {},
          {on_kink(5, 1, 5.5, 2500.0)}}},
        {6, 0,
         {"eos_dP_fd phase 6 PPv wrt rho stable", {{6.3, 7.0}, {300.0, 5000.0}, {0.0, 50.0}},
          {{4.82, 3524.0, 7.0}, {4.8, 2838.0, 40.0}, {4.85, 4573.0, 48.0}}, {}},
         {"eos_dP_fd phase 6 PPv wrt rho physical", {{4.8, 7.0}, {300.0, 5000.0}, {0.0, 200.0}}, {},
          {on_kink(6, 0, 6.0, 2000.0)}}},
        {6, 1,
         {"eos_dP_fd phase 6 PPv wrt T stable", {{6.0, 7.0}, {300.0, 5000.0}, {0.0, 20.0}}, {}, {}},
         {"eos_dP_fd phase 6 PPv wrt T physical", {{4.8, 7.0}, {300.0, 5000.0}, {0.0, 200.0}}, {},
          {on_kink(6, 1, 6.0, 2000.0)}}},
    };
}

auto forward(int phase, int wrt) {
    return [phase, wrt](auto rho, auto T, auto P) { return eos_dP_fd(rho, T, P, phase, wrt); };
}
auto adjoint(int phase, int wrt) {
    return [phase, wrt](aad::ad<double>& rho, aad::ad<double>& T, aad::ad<double>& P, aad::ad<double>& y) {
        eos_dP_fd_adj(rho, T, P, phase, wrt, y);
    };
}

}  // namespace

TEST_CASE("V1 finite difference: eos_dP_fd") {
    for (const auto& c : cases()) ::aad::verify::v1(c.stable, forward(c.phase, c.wrt), adjoint(c.phase, c.wrt));
}
TEST_CASE("V2 dot-product: eos_dP_fd") {
    for (const auto& c : cases()) {
        ::aad::verify::v2(c.stable, forward(c.phase, c.wrt), adjoint(c.phase, c.wrt));
        ::aad::verify::v2(c.physical, forward(c.phase, c.wrt), adjoint(c.phase, c.wrt));
    }
}
TEST_CASE("V3 contract: eos_dP_fd") {
    for (const auto& c : cases()) {
        ::aad::verify::v3(c.stable, forward(c.phase, c.wrt), adjoint(c.phase, c.wrt));
        ::aad::verify::v3(c.physical, forward(c.phase, c.wrt), adjoint(c.phase, c.wrt));
    }
}
