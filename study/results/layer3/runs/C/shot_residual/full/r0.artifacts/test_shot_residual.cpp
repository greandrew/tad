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
// differentiated; Tsurf, P0 and ode_tol are R7, fixed per case in the wrapper lambdas. Three differentiated outputs, so the
// `_io` drivers run on a flat argument list: 0 Rp, 1 Pc, 2 Tc, 3 M, 4 fc (pure inputs), 5-7 F (output slots, io mask
// true; written once, never read: pre-state ignored, domain [0, 1] arbitrary, adjoint 0 on exit).
// Units: Rp, Pc and Tc in a power-of-two unit U per case (exact rescaling), so V1's relative criterion judges derivatives
// of order one; F is dimensionless. Domains and points are declared in cgs and divided by U in make_spec.
// Points: MAGRATHEA Earth-like shots (tests/primal/test_shot_residual.cpp golden rows) and their neighbourhoods.
// ode_tol is 1e-11: the derivative is taken at the executed step sequence (integrate_layer's contract), so V1's
// difference quotient also sees the omitted response of the step control, which scales with ode_tol (measured on the
// core-fit case: V1 4.1e-6 at 1e-10, 3.8e-7 at 1e-11, fc component; V2 at condition factor 1 in both).
// Arms: core fit (fc > 0.2) takes bs (no inside-out mantle) and bc (outside-in core); fitting-mass shift (fc within
// 1e-4 of 0.2: bfit, random points >= 2e-5 = 16h from both edges) and mantle fit (fc < 0.2) take bm and bsc. The bfit
// else arm on both sides of the band (fc = 0.1997, 0.2003) is in V1; the band edges fc = 0.1999, 0.2001 in V2/V3 only.
// Far trial shots (V2/V3 only; each ends on a step the step grid chooses, the P_stop / P_max exit, a loop-count kink for
// V1): Rp far too small, the outside-in collapse to P >= 1e15 (be_o, golden rows 73, 74), Rp too large, Pc/Tc off
// (rows 75-77) at P0 = 1e5; Pc far too low, inside-out pressure reaching P0 before the fitting mass (be_i), at P0 = 1e10
// (the mantle-fit case). At P0 = 1e5 the same be_i shots (rows 71, 72) are not tested: there the inside-out P_stop exit
// retries a step whose right-hand side is not finite, and integrate_layer_adj itself returns NaN input adjoints for every
// output seed (its forward is finite; test_integrate_layer.cpp lists this exit as not covered).
// Not covered: the failure returns (no phase, a non-finite density or integration) give F = NaN, a constant.
namespace {

constexpr int NA = 8;
using pt = std::array<double, NA>;

struct scase {
    const char* name;
    double Tsurf;
    double P0;
    double tol;
    double U[5];
    aad::verify::range dom[5];   // cgs domains of the five inputs
    std::vector<pt> v1;          // cgs, outputs 0
    std::vector<pt> v23;         // cgs, outputs 0
};

// A cgs point: (Rp, Pc, Tc, M, fc); output slots 0.
pt P5(double Rp, double Pc, double Tc, double M, double fc) { return pt{Rp, Pc, Tc, M, fc, 0, 0, 0}; }

std::vector<scase> make_cases() {
    std::vector<scase> cs;
    // fitting mass in the core (fc > 0.2): inside-out core only (bs), outside-in mantle then core (bc)
    cs.push_back(scase{"shot_residual core fit", 300.0, 1e5, 1e-11, {0x1p29, 0x1p42, 0x1p9, 1.0, 1.0},
                       {{6.2e8, 6.35e8}, {4.2e12, 4.5e12}, {590.0, 630.0}, {0.97, 1.03}, {0.31, 0.34}},
                       {P5(627777825.43873799, 4343730776337.5728, 610.03110387664265, 1.0, 0.325)},
                       {P5(345277803.99130595, 4343730776337.5728, 610.03110387664265, 1.0, 0.325),
                        P5(251111130.17549521, 4343730776337.5728, 610.03110387664265, 1.0, 0.325),
                        P5(816111173.07035947, 4343730776337.5728, 610.03110387664265, 1.0, 0.325),
                        P5(627777825.43873799, 6515596164506.3594, 793.04043503963544, 1.0, 0.325),
                        P5(640333381.94751275, 4213418853047.4453, 488.02488310131412, 1.0, 0.325)}});
    // core-mantle boundary within 1e-4 Mtot of 0.2 Mtot: the fitting mass moves up by 2e-4 Mtot (bfit) into the mantle,
    // inside-out core then a short mantle segment (bm), outside-in mantle only (bsc)
    cs.push_back(scase{"shot_residual fitting-mass shift", 300.0, 1e5, 1e-11, {0x1p29, 0x1p41, 0x1p9, 1.0, 1.0},
                       {{6.3e8, 6.42e8}, {3.35e12, 3.55e12}, {555.0, 585.0}, {0.92, 0.96}, {0.19992, 0.20008}},
                       {P5(636038648.59090722, 3429548467433.3706, 569.19373687279813, 0.94, 0.2),
                        P5(636038648.59090722, 3429548467433.3706, 569.19373687279813, 0.94, 0.2003),
                        P5(636038648.59090722, 3429548467433.3706, 569.19373687279813, 0.94, 0.1997)},
                       {P5(636043328.68065608, 3451714398004.6226, 568.38494581066573, 0.94, 0.2),
                        P5(636038648.59090722, 3429548467433.3706, 569.19373687279813, 0.94, 0.2001),
                        P5(636038648.59090722, 3429548467433.3706, 569.19373687279813, 0.94, 0.1999)}});
    // fitting mass well inside the mantle (fc < 0.2): inside-out core then mantle (bm), outside-in mantle only (bsc);
    // surface pressure 1 GPa, so the low-Pc shots' inside-out branch stops at P0 with finite callee adjoints (be_i)
    cs.push_back(scase{"shot_residual mantle fit, P0 1 GPa", 300.0, 1e10, 1e-11, {0x1p29, 0x1p41, 0x1p9, 1.0, 1.0},
                       {{6.35e8, 6.5e8}, {3.15e12, 3.5e12}, {550.0, 580.0}, {0.95, 1.05}, {0.15, 0.18}},
                       {},
                       {P5(627777825.43873799, 868746155267.51465, 610.03110387664265, 1.0, 0.325),
                        P5(627777825.43873799, 217186538816.87866, 610.03110387664265, 1.0, 0.325)}});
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
        shot_residual(S(c.U[0]) * Rp, S(c.U[1]) * Pc, S(c.U[2]) * Tc, S(c.U[3]) * M, S(c.U[4]) * fc, S(c.Tsurf), S(c.P0),
                      S(c.tol), F);
        F0 = F[0];
        F1 = F[1];
        F2 = F[2];
    };
}

auto adjoint_at(const scase& c) {
    return [c](auto&... a) {
        aad::ad<double>* s[NA] = {&a...};
        aad::ad<double> x[5];
        for (int i = 0; i < 5; ++i) x[i].v = c.U[i] * s[i]->v;
        aad::ad<double> F[3];
        for (int i = 0; i < 3; ++i) F[i].a = s[5 + i]->a;
        shot_residual_adj(x[0], x[1], x[2], x[3], x[4], c.Tsurf, c.P0, c.tol, F);
        for (int i = 0; i < 5; ++i) s[i]->a += c.U[i] * x[i].a;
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
