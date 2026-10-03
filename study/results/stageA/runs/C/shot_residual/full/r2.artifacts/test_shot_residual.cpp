// tests/adjoint/test_shot_residual.cpp — V1/V2/V3 for shot_residual (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierC/shot_residual.hpp"
#include "src/adjoint/shot_residual_adj.hpp"

#include <array>
#include <cmath>
#include <type_traits>
#include <vector>

// shot_residual(Rp, Pc, Tc, M, fc, Tsurf, P0, ode_tol, F[3]). Differentiated: Rp (cm), Pc (microbar), Tc (K), M (Earth
// masses), fc. Tsurf, P0 and ode_tol are R7 and fixed per case in the wrapper lambdas. Flat `_io` argument list: 0 Rp,
// 1 Pc, 2 Tc, 3 M, 4 fc (pure inputs), 5-7 F (output slots, io mask true; written once, never read: pre-state ignored,
// domain [0, 1] arbitrary, adjoint 0 on exit). Units: every input is expressed in the power of two nearest the middle
// of its domain (exact rescaling; F is dimensionless), so derivatives are O(1) and V1's floor is meaningful
// (test_integrate_layer.cpp precedent).
// Paths. The step-size control of integrate_layer is not differentiated (its documented derivative, taken at the
// executed step sequence, agrees with finite differences to about 300 ode_tol relative), so V1 runs at ode_tol 1e-10.
// Every random point reaches the fitting mass on both branches by the final-step clip at m_end, with the core Fe hcp
// throughout (no core phase crossing; the mantle's crossings move with the inputs and are differentiated).
// Cases: fitting mass in the core (fc ~ 0.325: inside-out core only, outside-in mantle then core, b_c), fitting mass
// in the mantle (fc ~ 0.15: inside-out core then mantle, b_m; outside-in mantle only), and the fitting mass moved into
// the mantle because the core-mantle boundary lies within 1e-4 Mtot of 0.2 Mtot (fc ~ 0.20005, b_fit; V1 points >= 25 h
// from the window edges fc = 0.2 +- 1e-4). V2/V3 hand points: fc = 0.2 exactly (b_fit), and fc on both edges of the
// window; a central pressure far too low, so the inside-out branch reaches P0 before the fitting mass and is
// extrapolated to it (b_x: it ends where the step control put the grid, so V2/V3 only); a radius far too small, so the
// outside-in branch reaches P_max before the fitting mass and is extrapolated (b_y, V2/V3 only).
namespace {

constexpr int NA = 8;
using pt = std::array<double, NA>;

struct scase {
    const char* name;
    double Tsurf;
    double P0;
    double ode_tol;
    aad::verify::range dom[5];   // Rp cm, Pc microbar, Tc K, M Earth masses, fc
    std::vector<pt> v1;          // physical units, outputs 0
    std::vector<pt> v23;         // physical units, outputs 0
};

pt P5(double Rp, double Pc, double Tc, double M, double fc) { return pt{Rp, Pc, Tc, M, fc, 0, 0, 0}; }

double pow2_near(double lo, double hi) { return std::exp2(std::round(std::log2(0.5 * (std::fabs(lo) + std::fabs(hi))))); }

std::array<double, NA> units(const scase& c) {
    std::array<double, NA> U{};
    for (int i = 0; i < 5; ++i) U[i] = pow2_near(c.dom[i].lo, c.dom[i].hi);
    for (int i = 5; i < NA; ++i) U[i] = 1.0;
    return U;
}

std::vector<scase> make_cases() {
    std::vector<scase> cs;
    // fitting mass in the core: Earth-like trial shots, 1 bar / 300 K surface.
    cs.push_back(scase{"shot_residual core fitting point", 300, 1e6, 1e-10,
                       {{6.30e8, 6.45e8}, {3.5e12, 3.7e12}, {3800, 4200}, {0.95, 1.05}, {0.31, 0.34}},
                       {},
                       {P5(6.371e8, 3.6e12, 4000, 1.0, 0.325), P5(6.371e8, 1e11, 1500, 1.0, 0.325),
                        P5(2e8, 3.6e12, 4000, 1.0, 0.325)}});
    // fitting mass in the mantle
    cs.push_back(scase{"shot_residual mantle fitting point", 300, 1e6, 1e-10,
                       {{6.45e8, 6.60e8}, {3.0e12, 3.2e12}, {3800, 4200}, {0.95, 1.05}, {0.14, 0.16}},
                       {},
                       {}});
    // fitting mass moved into the mantle (b_fit)
    cs.push_back(scase{"shot_residual moved fitting point", 300, 1e6, 1e-10,
                       {{6.40e8, 6.55e8}, {3.2e12, 3.4e12}, {3800, 4200}, {0.95, 1.05}, {0.20003, 0.20007}},
                       {},
                       {P5(6.47e8, 3.3e12, 4000, 1.0, 0.2), P5(6.47e8, 3.3e12, 4000, 1.0, 0.1999),
                        P5(6.47e8, 3.3e12, 4000, 1.0, 0.2001)}});
    return cs;
}

aad::verify::io_spec<NA> make_spec(const scase& c) {
    const auto U = units(c);
    aad::verify::io_spec<NA> sp{c.name, {}, {}, {}, {}};
    for (int i = 0; i < NA; ++i) {
        sp.io[i] = (i >= 5);
        sp.domain[i] = (i >= 5) ? aad::verify::range{0, 1} : aad::verify::range{c.dom[i].lo / U[i], c.dom[i].hi / U[i]};
    }
    auto scale = [&](pt p) { for (int i = 0; i < 5; ++i) p[i] /= U[i]; return p; };
    for (const auto& p : c.v1) sp.v1_points.push_back(scale(p));
    for (const auto& p : c.v23) sp.v23_points.push_back(scale(p));
    return sp;
}

// Forward on double / long double / dual: unscale the inputs, call, copy the residual out.
auto forward_at(const scase& c) {
    return [c, U = units(c)](auto& Rp, auto& Pc, auto& Tc, auto& M, auto& fc, auto& F0, auto& F1, auto& F2) {
        using S = std::remove_reference_t<decltype(Rp)>;
        S F[3];
        shot_residual(S(U[0]) * Rp, S(U[1]) * Pc, S(U[2]) * Tc, S(U[3]) * M, S(U[4]) * fc, S(c.Tsurf), S(c.P0),
                      S(c.ode_tol), F);
        F0 = F[0];
        F1 = F[1];
        F2 = F[2];
    };
}

// Adjoint: the same unit changes on ad<double> (test code only): input values times U, input adjoints accumulate
// times U; F values and adjoints (0 on exit) copied back.
auto adjoint_at(const scase& c) {
    return [c, U = units(c)](auto&... a) {
        aad::ad<double>* s[NA] = {&a...};
        aad::ad<double> Rp(U[0] * s[0]->v), Pc(U[1] * s[1]->v), Tc(U[2] * s[2]->v), M(U[3] * s[3]->v),
            fc(U[4] * s[4]->v);
        aad::ad<double> F[3];
        for (int i = 0; i < 3; ++i) F[i].a = s[5 + i]->a;
        shot_residual_adj(Rp, Pc, Tc, M, fc, c.Tsurf, c.P0, c.ode_tol, F);
        s[0]->a += U[0] * Rp.a;
        s[1]->a += U[1] * Pc.a;
        s[2]->a += U[2] * Tc.a;
        s[3]->a += U[3] * M.a;
        s[4]->a += U[4] * fc.a;
        for (int i = 0; i < 3; ++i) {
            s[5 + i]->v = F[i].v;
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
