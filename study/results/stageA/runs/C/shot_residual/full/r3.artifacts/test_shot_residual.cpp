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
// masses), fc. Tsurf = 300 K, P0 = 1e6 microbar (1 bar) and ode_tol = 1e-11 are R7, fixed in the wrapper lambdas. Flat
// `_io` argument list: 0 Rp, 1 Pc, 2 Tc, 3 M, 4 fc (pure inputs), 5-7 F (output slots, io mask true; written once, never
// read: pre-state ignored, domain [0, 1] arbitrary, adjoint 0 on exit). Rp, Pc and Tc are expressed in the power of two
// nearest the middle of their domain (exact rescaling, test_integrate_layer.cpp precedent), so derivatives are O(1) and
// V1's floor is meaningful; M, fc and F are O(1) already.
// Paths (checked with a copy of the forward that reports its path). Earth-like shots, all phases found, both sides reach
// the fitting mass. Core fit (fc 0.30-0.35): inside-out through the core only (hcp), outside-in through the mantle (Fo,
// Wds, Rwd, Brg, PPv crossings, each cut at the phase boundary by integrate_layer) and on into the core (bc). Mantle fit
// (fc 0.10-0.15): inside-out through the core and on into the mantle (bm), outside-in through the mantle only. Fit at the
// core-mantle boundary (fc 0.20003-0.20007): MAGRATHEA's fitting-mass shift (bf, |fc - 0.2| < 1e-4, >= 3e-5 = 25 h from
// its flip), then as the mantle fit. The min(Mfit, Mc) / min(Mtot - Mfit, Mm) kinks sit at fc = 0.2 (0.2002 with bf), >=
// 1.3e-4 from every random point. V1 hand point: Tc = 7000 K, where the inside-out core melts (hcp -> liquid crossing).
// V2/V3 hand points: the extrapolation of a branch that stops short of the fitting mass inside-out (Pc = 3e11: P reaches
// P0 at 0.03 Mtot, be) and outside-in (Rp = 4e8 / 5e8: P reaches P_max in the mantle, bx; with and without bc/bm), and
// fc = 0.2001 on the bf flip. The extrapolations read the grid point before the last one, which is a non-differentiated
// output of integrate_layer (it depends on where the step control put the grid), so they are not V1 points. The failure
// exits (F = NaN) have no V1-V3 check.
// ode_tol. The step control is not differentiated (integrate_layer.hpp), so F jumps where the executed step sequence
// changes; at 1e-10 one random point (core fit, fc) has such a change between x - h and x + h, a jump of 7e-12 in F that
// gives 1.6e-6 in the difference quotient (at 0.95 h and 1.1 h the quotient agrees with the tangent to 1e-9). The jump
// scales with ode_tol (2e-7 at 1e-11, 5e-9 at 1e-12: below V1 resolution, DESIGN §9), but the rounding of the chord
// through each phase-boundary crossing step grows as 1/ode_tol (integrate_layer test) and reaches 1.6e-6 relative on the
// Rp derivatives through the mantle crossings at 1e-12. 1e-11 keeps both below V1 resolution (max 4.3e-7).
namespace {

constexpr int NA = 8;
using pt = std::array<double, NA>;

struct scase {
    const char* name;
    aad::verify::range dom[5];   // Rp, Pc, Tc, M, fc (cgs)
    std::vector<pt> v1;          // cgs, outputs 0
    std::vector<pt> v23;         // cgs, outputs 0
};

constexpr double Tsurf = 300.0;
constexpr double P0 = 1e6;
constexpr double ode_tol = 1e-11;

pt P5(double Rp, double Pc, double Tc, double M, double fc) { return pt{Rp, Pc, Tc, M, fc, 0, 0, 0}; }

double pow2_near(double lo, double hi) { return std::exp2(std::round(std::log2(0.5 * (std::fabs(lo) + std::fabs(hi))))); }

std::array<double, NA> units(const scase& c) {
    std::array<double, NA> U{};
    for (int i = 0; i < NA; ++i) U[i] = 1.0;
    for (int i = 0; i < 3; ++i) U[i] = pow2_near(c.dom[i].lo, c.dom[i].hi);
    return U;
}

std::vector<scase> make_cases() {
    std::vector<scase> cs;
    cs.push_back(scase{"shot_residual core fit",
                       {{6.30e8, 6.45e8}, {3.5e12, 3.7e12}, {2800, 3200}, {0.95, 1.05}, {0.30, 0.35}},
                       {P5(6.371e8, 3.6e12, 7000, 1.0, 0.325)},
                       {P5(6.371e8, 3.0e11, 2000, 1.0, 0.325), P5(4.0e8, 3.6e12, 3000, 1.0, 0.325)}});
    cs.push_back(scase{"shot_residual mantle fit",
                       {{6.30e8, 6.45e8}, {3.5e12, 3.7e12}, {2800, 3200}, {0.95, 1.05}, {0.10, 0.15}},
                       {},
                       {P5(5.0e8, 3.6e12, 3000, 1.0, 0.12)}});
    cs.push_back(scase{"shot_residual fit at CMB",
                       {{6.30e8, 6.45e8}, {3.5e12, 3.7e12}, {2800, 3200}, {0.95, 1.05}, {0.20003, 0.20007}},
                       {},
                       {P5(6.371e8, 3.6e12, 3000, 1.0, 0.2001)}});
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

// Forward on double / long double / dual: unscale the inputs, call.
auto forward_at(const scase& c) {
    return [U = units(c)](auto& Rp, auto& Pc, auto& Tc, auto& M, auto& fc, auto& F0, auto& F1, auto& F2) {
        using S = std::remove_reference_t<decltype(Rp)>;
        S F[3];
        shot_residual(S(U[0]) * Rp, S(U[1]) * Pc, S(U[2]) * Tc, S(U[3]) * M, S(U[4]) * fc, S(Tsurf), S(P0), S(ode_tol), F);
        F0 = F[0];
        F1 = F[1];
        F2 = F[2];
    };
}

// Adjoint: the same unit changes on ad<double> (test code only): input values times U, input adjoints accumulated
// times U; F is dimensionless (seeds and values copied through, output adjoints 0 on exit copied back).
auto adjoint_at(const scase& c) {
    return [U = units(c)](auto&... a) {
        aad::ad<double>* s[NA] = {&a...};
        aad::ad<double> Rp(U[0] * s[0]->v), Pc(U[1] * s[1]->v), Tc(U[2] * s[2]->v), M(U[3] * s[3]->v),
            fc(U[4] * s[4]->v);
        aad::ad<double> F[3];
        for (int i = 0; i < 3; ++i) F[i].a = s[5 + i]->a;
        shot_residual_adj(Rp, Pc, Tc, M, fc, Tsurf, P0, ode_tol, F);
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
