// tests/adjoint/test_shot_residual.cpp — V1/V2/V3 for shot_residual (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierC/shot_residual.hpp"
#include "src/adjoint/shot_residual_adj.hpp"

#include <array>
#include <type_traits>
#include <vector>

// shot_residual(Rp, Pc, Tc, M, fc, Tsurf, P0, ode_tol, F[3]): Rp (cm), Pc (microbar), Tc (K), M (Earth masses) and fc
// differentiated; Tsurf = 300 K, P0 = 1e5 microbar and ode_tol are R7, fixed per case in the wrapper lambdas. Three
// differentiated outputs, so the `_io` drivers run on a flat argument list: 0 Rp, 1 Pc, 2 Tc, 3 M, 4 fc (pure inputs),
// 5-7 F (output slots, io mask true; written once, never read: pre-state ignored, domain [0, 1] arbitrary, adjoint 0 on
// exit). Inputs in power-of-two units U (exact rescaling) so V1's relative criterion judges derivatives of order one;
// F is dimensionless. Domains and points are declared in cgs and divided by U in make_spec.
// Points: neighbourhoods of golden MAGRATHEA shots (tests/primal/test_shot_residual.cpp), ode_tol 1e-10.
// Case "earth" (M = 1, fc = 0.325): the fitting mass lies in the core, so the inside-out branch integrates the core only
// (mantle arm not taken) and the outside-in branch the mantle and then the core (core arm taken).
// Case "fit shift" (fc within 5e-5 of 0.2): the core-mantle boundary lies within 1e-4 Mtot of 0.2 Mtot, so the fitting
// mass is moved up (bfit); the inside-out branch then crosses into the mantle (mantle arm taken) and the outside-in branch
// reaches the fitting mass in the mantle (core arm not taken). The bfit threshold |fc - 0.2| = 1e-4 is >= 5e-5 away, far
// beyond 10 h (h = 1.2e-6 in fc).
// Case "small core" (fc 0.17-0.19): mantle arm taken without the shift, core arm not taken.
// Case "liquid core" (Tc 8500-9500 K at Pc 4.30-4.40e12): above the Fe melting line (8219-8356 K there) and below the
// 10000 K limit, so the centre is Fe liquid (ph_c = 1: liquid constants of the adiabatic step); arms as in "earth".
// V2/V3 extra points of case "earth": far trial points of the golden set where the outside-in branch collapses (Rp 0.55
// and 0.40 of the root, pressure reaches 1e15 microbar) and is extrapolated to the fitting mass (bex2), and where the
// inside-out branch reaches P0 before the fitting mass (Pc/5 and Pc/20 of the root) and is extrapolated to it (bex).
// In both the last grid point is chosen by the step control (a loop-count kink for V1), and the grid point before it
// is a non-differentiated output of integrate_layer, so they are V2/V3 points only. The failure exits (no phase, a
// density or integration failure) set F to NaN, a constant.
namespace {

constexpr int NA = 8;
using pt = std::array<double, NA>;
constexpr double Tsurf = 300.0;
constexpr double P0 = 1e5;

struct scase {
    const char* name;
    double tol;
    double U[NA];
    aad::verify::range dom[5];   // cgs domains of the five inputs
    std::vector<pt> v1;          // cgs, outputs 0
    std::vector<pt> v23;         // cgs, outputs 0
};

// A cgs point (Rp, Pc, Tc, M, fc); output slots 0.
pt P5(double Rp, double Pc, double Tc, double M, double fc) { return pt{Rp, Pc, Tc, M, fc, 0, 0, 0}; }

std::vector<scase> make_cases() {
    std::vector<scase> cs;
    cs.push_back(scase{"shot_residual earth", 1e-10,
                       {0x1p29, 0x1p42, 0x1p9, 1.0, 0x1p-2, 1.0, 1.0, 1.0},
                       {{6.270e8, 6.285e8}, {4.30e12, 4.40e12}, {600.0, 620.0}, {0.99, 1.01}, {0.315, 0.335}},
                       {},
                       {P5(345277803.99130595, 4343730776337.5728, 610.03110387664265, 1, 0.325),
                        P5(251111130.17549521, 4343730776337.5728, 610.03110387664265, 1, 0.325),
                        P5(627777825.43873799, 868746155267.51465, 610.03110387664265, 1, 0.325),
                        P5(627777825.43873799, 217186538816.87866, 610.03110387664265, 1, 0.325)}});
    cs.push_back(scase{"shot_residual fit shift", 1e-10,
                       {0x1p29, 0x1p41, 0x1p9, 1.0, 0x1p-3, 1.0, 1.0, 1.0},
                       {{6.355e8, 6.365e8}, {3.40e12, 3.46e12}, {562.0, 576.0}, {0.935, 0.945}, {0.19995, 0.20005}},
                       {P5(636038648.59090722, 3429548467433.3706, 569.19373687279813, 0.94, 0.2)},
                       {}});
    cs.push_back(scase{"shot_residual small core", 1e-10,
                       {0x1p29, 0x1p41, 0x1p9, 1.0, 0x1p-3, 1.0, 1.0, 1.0},
                       {{6.33e8, 6.43e8}, {3.10e12, 3.45e12}, {555.0, 585.0}, {0.95, 1.0}, {0.17, 0.19}},
                       {},
                       {}});
    cs.push_back(scase{"shot_residual liquid core", 1e-10,
                       {0x1p29, 0x1p42, 0x1p13, 1.0, 0x1p-2, 1.0, 1.0, 1.0},
                       {{6.270e8, 6.285e8}, {4.30e12, 4.40e12}, {8500.0, 9500.0}, {0.99, 1.01}, {0.315, 0.335}},
                       {},
                       {}});
    return cs;
}

aad::verify::io_spec<NA> make_spec(const scase& c) {
    aad::verify::io_spec<NA> sp{c.name, {}, {}, {}, {}};
    for (int i = 0; i < NA; ++i) {
        sp.io[i] = (i >= 5);
        sp.domain[i] = (i >= 5) ? aad::verify::range{0.0, 1.0} : aad::verify::range{c.dom[i].lo / c.U[i], c.dom[i].hi / c.U[i]};
    }
    auto scale = [&](pt p) { for (int i = 0; i < 5; ++i) p[i] /= c.U[i]; return p; };
    for (const auto& p : c.v1) sp.v1_points.push_back(scale(p));
    for (const auto& p : c.v23) sp.v23_points.push_back(scale(p));
    return sp;
}

auto forward_at(const scase& c) {
    return [c](auto& Rp, auto& Pc, auto& Tc, auto& M, auto& fc, auto& F0, auto& F1, auto& F2) {
        using S = std::remove_reference_t<decltype(Rp)>;
        S F[3];
        shot_residual(S(c.U[0]) * Rp, S(c.U[1]) * Pc, S(c.U[2]) * Tc, S(c.U[3]) * M, S(c.U[4]) * fc, S(Tsurf), S(P0), S(c.tol),
                      F);
        F0 = S(1.0 / c.U[5]) * F[0];
        F1 = S(1.0 / c.U[6]) * F[1];
        F2 = S(1.0 / c.U[7]) * F[2];
    };
}

auto adjoint_at(const scase& c) {
    return [c](auto&... a) {
        aad::ad<double>* s[NA] = {&a...};
        aad::ad<double> x[5];
        for (int i = 0; i < 5; ++i) x[i].v = c.U[i] * s[i]->v;
        aad::ad<double> F[3];
        for (int i = 0; i < 3; ++i) F[i].a = s[5 + i]->a / c.U[5 + i];
        shot_residual_adj(x[0], x[1], x[2], x[3], x[4], Tsurf, P0, c.tol, F);
        for (int i = 0; i < 5; ++i) s[i]->a += c.U[i] * x[i].a;
        for (int i = 0; i < 3; ++i) {
            s[5 + i]->v = F[i].v / c.U[5 + i];
            s[5 + i]->a = F[i].a;
        }
    };
}

}  // namespace

TEST_CASE("V1 finite difference: shot_residual") {
    for (const auto& c : make_cases()) ::aad::verify::v1_io(make_spec(c), forward_at(c), adjoint_at(c));
}
TEST_CASE("V2 dot-product: shot_residual") {
    for (const auto& c : make_cases()) ::aad::verify::v2_io(make_spec(c), forward_at(c), adjoint_at(c));
}
TEST_CASE("V3 contract: shot_residual") {
    for (const auto& c : make_cases()) ::aad::verify::v3_io(make_spec(c), forward_at(c), adjoint_at(c));
}
