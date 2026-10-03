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
// domain [0, 1] arbitrary, adjoint 0 on exit). Units: every input in the power of two nearest the middle of its domain
// (exact rescaling, test_integrate_layer.cpp precedent), so the derivatives of the dimensionless F are O(1) and V1's floor
// is meaningful; F is not rescaled.
// Paths. Each case's random domain keeps one path: no failure, the same branch of the fitting-mass move (b_fit), the same
// inside-out / outside-in layer sequence (bm, bc) and no extrapolation (be_i, be_o). The step-size control inside
// integrate_layer is not differentiated (its documented derivative at the executed step sequence, ~300 ode_tol relative).
// Points where a branch stops short of the fitting mass (P <= P0 inside-out, P >= 1e15 microbar outside-in) end where the
// step control put the grid and use its undifferentiated previous grid point (shot_residual.hpp), so they are V2/V3
// points (integrate_layer P_stop precedent). b_fit is true for |fc - 0.2| < 1e-4 (independent of M): fc = 0.2 sits
// 1e-4 >> 10h from both of its edges, so it is a V1 point.
// Cases (golden points from tests/primal/test_shot_residual.cpp): Earth-like, fitting mass in the core (fc > 0.2: inside-out
// core only, outside-in mantle then core), with V2/V3 hand points far from the root: Pc / 5 (the inside-out branch reaches
// P0 before the fitting mass: extrapolated), Rp 0.55x (the outside-in branch collapses to P >= 1e15: extrapolated), Rp 1.3x
// and Pc 1.5x (no extrapolation, F far from 0); fitting mass in the mantle (fc < 0.2: inside-out core then mantle,
// outside-in mantle only), with the b_fit point fc = 0.2 (Mfit moved up by 2e-4 Mtot) as a V1 and a V2/V3 point (its
// M = 0.94 is inside the M domain; fc = 0.2 stays outside the fc domain so no random point samples the b_fit arm);
// liquid core: the other arm of the central-phase switch (ph_c = 1, Fe liquid: V0 = 7.957, gamma0 = 2.033, beta = 1.168,
// gammainf = 0, phase-1 eos_density / eos_dP), hot centre, fitting mass in the core. ph_c = 1 needs Tc above the melting
// curve max(12.8 Pg + 2424, 13.7 Pg + 2328) (Pg in GPa), Pg >= (Tc - 3020) / 110 and Tc < 1e4: over the domain the melting
// curve is <= 7328 K (>= 570 K below Tc) and (Tc - 3020) / 110 <= 46 GPa (<= 355 GPa), >> 10h (h ~ 0.05 K, 2e7 microbar).
// V1 point at Pc 3.6e12, Tc 8000 (740 K above the curve); V2/V3 points: the same, Rp 6.0e8 (F far from 0), Rp 5.5e8 (the
// outside-in branch collapses to P >= 1e15: extrapolated) and Tc 7300 (40 K above the melting curve).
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
    cs.push_back(scase{"shot_residual core fit", 300, 1e5, 1e-10,
                       {{6.25e8, 6.30e8}, {4.30e12, 4.38e12}, {600, 620}, {0.98, 1.02}, {0.31, 0.34}},
                       {P5(627777825.43873799, 4343730776337.5728, 610.03110387664265, 1, 0.325)},
                       {P5(627777825.43873799, 868746155267.51465, 610.03110387664265, 1, 0.325),
                        P5(345277803.99130595, 4343730776337.5728, 610.03110387664265, 1, 0.325),
                        P5(816111173.07035947, 4343730776337.5728, 610.03110387664265, 1, 0.325),
                        P5(627777825.43873799, 6515596164506.3594, 793.04043503963544, 1, 0.325)}});
    cs.push_back(scase{"shot_residual mantle fit", 300, 1e5, 1e-10,
                       {{6.40e8, 6.50e8}, {3.10e12, 3.30e12}, {555, 575}, {0.93, 1.02}, {0.15, 0.18}},
                       {P5(636038648.59090722, 3429548467433.3706, 569.19373687279813, 0.94, 0.2)},
                       {P5(636043328.68065608, 3451714398004.6226, 568.38494581066573, 0.94, 0.2)}});
    cs.push_back(scase{"shot_residual liquid core", 300, 1e5, 1e-10,
                       {{6.25e8, 6.35e8}, {3.55e12, 3.65e12}, {7900, 8100}, {0.98, 1.02}, {0.31, 0.34}},
                       {P5(6.30e8, 3.60e12, 8000, 1, 0.325)},
                       {P5(6.30e8, 3.60e12, 8000, 1, 0.325),
                        P5(6.00e8, 3.60e12, 8000, 1, 0.325),
                        P5(5.50e8, 3.60e12, 8000, 1, 0.325),
                        P5(6.30e8, 3.60e12, 7300, 1, 0.325)}});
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

// Forward on double / long double / dual: unscale the inputs, call, return F in the output slots.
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

// Adjoint: the same unit changes on ad<double> (test code only): input values times U, input adjoints accumulated times U;
// F values and adjoints (0 on exit) copied back.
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
