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
// domain [0, 1] arbitrary, adjoint 0 on exit). Units: every input is expressed in the power of two nearest the middle of
// its domain (exact rescaling, test_integrate_layer.cpp precedent), so derivatives are O(1) and V1's floor is meaningful;
// F is dimensionless and O(0.1-1), unit 1.
// Paths (checked against an instrumented copy of the forward while choosing the domains): with fc in [0.30, 0.35] the
// fitting mass 0.2 Mtot lies in the core, so the inside-out branch stays in the core (bm false) and the outside-in branch
// runs the mantle (Fo -> Wds -> Rwd -> Brg -> PPv) and then the core (bo true); with fc in [0.12, 0.18] it lies in the
// mantle (bm true, bo false). Every random point reaches the fitting mass on both branches (bx, by false). The integration
// derivative is taken at the executed step sequence (integrate_layer.hpp), so V1 holds to about 300 ode_tol relative,
// below V1's 1e-6 at 1e-10.
// V1 hand points: fc = 0.20005 (bfit true: the fitting mass moves up by 2e-4 Mtot into the mantle, ~40h from the bfit
// threshold at |fc - 0.2| = 1e-4) and fc = 0.20015 (bfit false, the outside-in branch enters the core for 1.5e-4 Mtot,
// ~24h from the threshold). V2/V3 hand points: fc = 0.2 (bfit true) and fc = 0.2001 (on the bfit threshold); Pc = 1e12
// and Pc = 3e11 (the inside-out pressure reaches P0 before the fitting mass: bx, the P0 extrapolation; at 3e11 the centre
// is Fe liquid, ph_c = 1); Rp = 4e8 (the outside-in pressure reaches P_max in the mantle: bo false, by, the radius-0
// extrapolation). The bx/by extrapolations read the grid point before the last one, which is where the step control put
// the grid (a non-differentiated ctl output of integrate_layer), so they are V2/V3 points only. The hot case (Tc ~ 6000 K,
// Tsurf 1600 K) crosses from Fe hcp to Fe liquid inside the inside-out core branch.
// Not reached: bg (rho_c below 0.01 or not finite; rho_c is finite and ~10 g/cm^3 once ok2 holds), M1 = 0.9 Mc ME (a
// core below 1.2e14 g), and the failure exits (their outputs are NaN, no V1-V3 check).
namespace {

constexpr int NA = 8;
using pt = std::array<double, NA>;

struct scase {
    const char* name;
    double Tsurf;
    double P0;
    double ode_tol;
    aad::verify::range dom[5];   // Rp, Pc, Tc, M, fc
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
    cs.push_back(scase{"shot_residual core fit", 300, 1e6, 1e-10,
                       {{6.30e8, 6.45e8}, {3.5e12, 3.7e12}, {2900, 3100}, {0.95, 1.05}, {0.30, 0.35}},
                       {P5(6.371e8, 3.6e12, 3000, 1.0, 0.20015)},
                       {P5(6.371e8, 3.6e12, 3000, 1.0, 0.2001), P5(6.371e8, 1e12, 3000, 1.0, 0.325),
                        P5(6.371e8, 3e11, 3000, 1.0, 0.325), P5(4e8, 3.6e12, 3000, 1.0, 0.325)}});
    cs.push_back(scase{"shot_residual mantle fit", 300, 1e6, 1e-10,
                       {{6.30e8, 6.45e8}, {3.5e12, 3.7e12}, {2900, 3100}, {0.95, 1.05}, {0.12, 0.18}},
                       {P5(6.371e8, 3.6e12, 3000, 1.0, 0.20005)},
                       {P5(6.371e8, 3.6e12, 3000, 1.0, 0.2)}});
    cs.push_back(scase{"shot_residual core fit hot", 1600, 1e6, 1e-10,
                       {{6.30e8, 6.45e8}, {3.5e12, 3.7e12}, {5950, 6100}, {0.95, 1.05}, {0.30, 0.35}},
                       {},
                       {}});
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

// Forward on double / long double / dual: unscale the inputs, call, copy F out (unit 1).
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

// Adjoint: the same unit changes on ad<double> (test code only): input values times U, input adjoints accumulate times
// U; F seeds, values and adjoints (0 on exit) copied through (unit 1).
auto adjoint_at(const scase& c) {
    return [c, U = units(c)](auto&... a) {
        aad::ad<double>* s[NA] = {&a...};
        aad::ad<double> x[5];
        aad::ad<double> F[3];
        for (int i = 0; i < 5; ++i) x[i].v = U[i] * s[i]->v;
        for (int i = 0; i < 3; ++i) F[i].a = s[5 + i]->a;
        shot_residual_adj(x[0], x[1], x[2], x[3], x[4], c.Tsurf, c.P0, c.ode_tol, F);
        for (int i = 0; i < 5; ++i) s[i]->a += U[i] * x[i].a;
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
