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
// differentiated; Tsurf, P0 and ode_tol are R7, fixed per case in the wrapper lambdas (Tsurf 300 K, P0 1e5 microbar as in
// the golden runs of tests/primal/test_shot_residual.cpp). F is an array of three output slots, so the `_io` drivers run
// on a flat argument list: 0 Rp, 1 Pc, 2 Tc, 3 M, 4 fc (pure inputs), 5-7 F (output slots, io mask true; written once,
// never read: pre-state ignored, domain [0, 1] arbitrary, adjoint 0 on exit).
// Units: Rp, Pc and Tc in power-of-two units U (exact rescaling) so that V1's relative criterion judges derivatives of
// order one; domains and points are declared in cgs and divided by U in make_spec. F is dimensionless.
// Cases (arms observed at the declared points):
// - Earth-like planet, core fraction 0.325 (golden converged shot, ode_tol 1e-10): the fitting mass lies in the core, so
//   inside-out stops in the core (no mantle call) and outside-in continues into the core (bc). Hand-chosen points are
//   golden trial points far from the root: a large Rp and the two Tc/Pc trial points (V1 and V2/V3, same arms), and two
//   small-Rp points whose outside-in pressure reaches P_max before the fitting mass (the outside-in extrapolation, by;
//   V2/V3 only: the extrapolation interpolates with the grid point before the last one, a non-differentiated output of
//   integrate_layer (DESIGN §4: nothing is differentiated through it), which moves with the step grid, so the forward's
//   derivative there is by construction not the difference quotient: observed fd 4e-4 against a tangent of 20), and the
//   golden small-Pc trial point (Pc = 8.687e11) whose inside-out pressure reaches P0 before the fitting mass (the
//   inside-out extrapolation, bx; V2/V3 only for the same reason: it interpolates with the ctl values Mprev/Tprev).
// - core fraction 0.2 (golden rows with fc = 0.2): |fc - 0.2| < 1e-4 moves the fitting mass up by 2e-4 Mtot (bf), past
//   the core-mantle boundary, so inside-out also integrates the mantle (bm) and outside-in stops in the mantle (no core
//   call). The fc domain keeps both bf thresholds (0.2 +- 1e-4) at least 2e-5 away, > 10 h = 1.2e-5. ode_tol 1e-11: at
//   1e-10 one random point has a step-count change of the adaptive integration between fc - h and fc + h (an R5 count
//   kink: the long-double difference quotient equals the tangent to 1e-10 at h/16 ... h/2, 2h and 8h, but is off by
//   2.2e-6 at h); at 1e-11 such a change moves F by less than V1 resolves (DESIGN §9, integrate_layer test precedent).
// - liquid centre (ode_tol 1e-10): Tc 8800-9200 K at 430-440 GPa is above the Fe melting line, so the central phase is
//   Fe liquid (the switch's case 1); the core stays liquid inside-out to the fitting mass, outside-in core stays Fe hcp.
// Every random point keeps its case's arms (no predicate within 10 h of flipping): the fitting-mass and extrapolation
// tests compare masses that differ by >= 1e-4 Mtot, and the phases at the start points are far from their boundaries.
// The derivative is taken at the executed step sequence of integrate_layer (its contract): V1's difference quotient also
// sees the omitted response of the step control, of the order of the tolerance.
// Known failure: at the bx point (small_Pc) V2 and V3 fail until integrate_layer_adj is re-derived for its P_stop exit:
// <ybar,ydot> = 64.724 finite, xbar NaN for Pc, Tc, M, fc (Rp finite) as of 2026-09-28. The NaN was traced earlier to
// integrate_layer_adj called alone on that point's inside-out core arguments (its integration ends at the P_stop exit,
// forward and tangent finite); the outside-in branch, which gives Rp's adjoint, stays finite.
// Not covered:
// - the density-guess reset (bg: the central density is finite and far above 0.01 at any physical Pc, Tc) and the
//   failure exits (no phase, a density or integration failure): F is NaN there, a constant.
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
    // far golden trial points of the Earth-like run (tests/primal/test_shot_residual.cpp, ode_tol 1e-10)
    const pt big_Rp = P5(816111173.07035947, 4343730776337.5728, 610.03110387664265, 1, 0.325);
    const pt hot = P5(627777825.43873799, 6515596164506.3594, 793.04043503963544, 1, 0.325);
    const pt cold = P5(640333381.94751275, 4213418853047.4453, 488.02488310131412, 1, 0.325);
    const pt small_Rp1 = P5(345277803.99130595, 4343730776337.5728, 610.03110387664265, 1, 0.325);   // by
    const pt small_Rp2 = P5(251111130.17549521, 4343730776337.5728, 610.03110387664265, 1, 0.325);   // by
    const pt small_Pc = P5(627777825.43873799, 868746155267.51465, 610.03110387664265, 1, 0.325);    // bx
    cs.push_back(scase{"shot_residual Earth fc 0.325", 300.0, 1e5, 1e-10,
                       {0x1p29, 0x1p42, 0x1p9, 1.0, 1.0},
                       {{6.25e8, 6.30e8}, {4.30e12, 4.39e12}, {600.0, 620.0}, {0.98, 1.02}, {0.315, 0.335}},
                       {big_Rp, hot, cold},
                       {big_Rp, hot, cold, small_Rp1, small_Rp2, small_Pc}});
    cs.push_back(scase{"shot_residual fc 0.2 shifted fitting mass", 300.0, 1e5, 1e-11,
                       {0x1p29, 0x1p42, 0x1p9, 1.0, 1.0},
                       {{6.35e8, 6.37e8}, {3.42e12, 3.48e12}, {560.0, 575.0}, {0.93, 0.95}, {0.19992, 0.20008}},
                       {P5(636043328.68065608, 3451714398004.6226, 568.38494581066573, 0.94, 0.2)},
                       {P5(636043328.68065608, 3451714398004.6226, 568.38494581066573, 0.94, 0.2)}});
    cs.push_back(scase{"shot_residual liquid centre", 300.0, 1e5, 1e-10,
                       {0x1p29, 0x1p42, 0x1p13, 1.0, 1.0},
                       {{6.25e8, 6.30e8}, {4.30e12, 4.39e12}, {8800.0, 9200.0}, {0.98, 1.02}, {0.315, 0.335}},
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
        aad::ad<double> F[3];
        for (int i = 0; i < 5; ++i) x[i].v = c.U[i] * s[i]->v;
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
