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
// differentiated; Tsurf, P0 and ode_tol are R7, fixed per case in the wrapper lambdas (Tsurf = 300 K throughout; P0 =
// 1e5 microbar as in every golden MAGRATHEA shot of tests/primal/test_shot_residual.cpp, except the extrapolation case).
// Three differentiated outputs, so the `_io` drivers run on a flat argument list: 0 Rp, 1 Pc, 2 Tc, 3 M, 4 fc (pure
// inputs), 5-7 F (output slots, io mask true; written once, never read: pre-state ignored, domain [0, 1] arbitrary,
// adjoint 0 on exit).
// Units: Rp 2^29 cm, Pc 2^42 microbar, Tc 2^9 K (exact power-of-two rescaling, so V1's relative criterion judges
// derivatives of order one); M, fc and F in their own units. Domains and points are declared in physical units and
// divided by U in make_spec.
// ode_tol = 1e-11. The step-size control inside integrate_layer is not differentiated (its contract): the derivative is
// taken at the executed step sequence. Both branches cross the mantle phase boundaries, whose crossing step is cut at the
// boundary by a chord; at ode_tol 1e-12 its rounding in f<double> (test_integrate_layer.cpp) put dF/dRp 1.0-1.5e-6
// relative from the difference quotient on f<long double> while V2 held at 1e-14; 1e-11 is test_integrate_layer.cpp's
// setting for mantle crossings.
// Cases (Earth-like planets near the solver's root, the configurations of the golden shots):
// - core: fc > 0.2, so the fitting mass 0.2 Mtot lies in the core: inside-out reaches it in the core (mantle arm not
//   taken), outside-in runs through the whole mantle and continues into the core (core arm). V1 hand point: the golden
//   converged shot. V2/V3 hand points: golden far trial points — Rp = 3.45e8 and 2.51e8 (outside-in collapses at P >=
//   1e15 microbar: the outside extrapolation), Rp = 8.16e8 and Pc = 6.5e12 / Tc = 793 K (far from the root).
//   Liquid-iron centre (ph_c = 1, the second arm of the core phase table): Pc = 4.3e12 (430 GPa) with Tc = 9000 K (V1
//   and V2/V3) and Tc = 8250 K (V2/V3), above both melting lines 12.8 P + 2424 = 7928 K and 13.7 P + 2328 = 8219 K and
//   below Anderson's 10000 K; the V1 point is 781 K from the binding line, h(Tc) = 0.055 K. The random points (Tc 600-620
//   K) all have a solid centre.
//   P0 = 1e5 inside extrapolation, V2/V3 hand points Pc = 8.7e11 and 2.2e11 (golden far trial points): inside-out ends at
//   integrate_layer's P_stop exit (last step overshoots to P = 3e4-5e4 microbar) before the fitting mass. There f<dual> is
//   finite (dF/dM = 1.2, 2.1, -1.5 at 8.7e11), while integrate_layer_adj called alone on the first inside-out call (dir
//   +1, layer 0, P_stop = 1e5) returns NaN for m0, y0, h0 and rho0 under every single output seed, including out[0] whose
//   tangent is exactly (1, 0, ...); the same call with P_stop = 1e10 matches the tangent. So these two points fail V2/V3
//   (NaN adjoints for Pc, Tc, M, fc) until integrate_layer_adj is re-derived; they are kept on purpose.
// - mantle: fc < 0.2: inside-out continues into the mantle (mantle arm), outside-in reaches the fitting mass in the
//   mantle (core arm not taken). V1 hand point: fc = 0.2 (golden shot), where the fitting mass lies on the core-mantle
//   boundary and is moved up by 2e-4 Mtot (bfit): the predicate flips at |fc - 0.2| = 1e-4, 80 fc-steps h away on each
//   side.
// - extrapolation: P0 = 1e10 microbar, V2/V3 hand points Pc = 8.7e11 and 2.2e11 (golden far trial points): inside-out
//   reaches P0 before the fitting mass, the inside extrapolation, with the P_stop exit at 1 GPa, where the callee's
//   adjoint is finite (the same path at the golden P0 = 1e5 is in the core case). Its random points are the core case's
//   domain.
// The extrapolations use the grid point before the last one, a non-differentiated output of integrate_layer that moves
// with the step grid, so V1's difference quotient sees a dependence the derivative deliberately omits: extrapolation
// points are V2/V3 only (V2 checks the adjoint against f<dual>, which omits the same dependence).
// Not covered: the failure exits (no phase, a density or integration failure) set F to NaN, a constant.
// Not covered, unreachable: the start-density arm brg (rho_c < 0.01 or not finite). It is tested only after the ok2
// return, so rho_c is finite there. rho_c = eos_density(Pc, Tc, -1, ph_c) with ph_c in {0, 1} starts Newton at
// mmol/V0 + Pc[GPa]/1e3 >= min(8.43, 55.845/7.957 = 7.018) g/cm^3. Each iteration moves by at most a factor 0.95, and
// there are at most 100, so any finite return is >= 7.018 * 0.95^100 = 0.0416 > 0.01 for every input. The arm mirrors
// the forward and has no test point.
namespace {

constexpr int NA = 8;
using pt = std::array<double, NA>;

struct scase {
    const char* name;
    double P0;
    double tol;
    aad::verify::range dom[5];   // physical domains of the five inputs
    std::vector<pt> v1;          // physical units, outputs 0
    std::vector<pt> v23;         // physical units, outputs 0
};

constexpr double U[NA] = {0x1p29, 0x1p42, 0x1p9, 1, 1, 1, 1, 1};
constexpr double Tsurf = 300;

pt P5(double Rp, double Pc, double Tc, double M, double fc) { return pt{Rp, Pc, Tc, M, fc, 0, 0, 0}; }

std::vector<scase> make_cases() {
    std::vector<scase> cs;
    cs.push_back(scase{"shot_residual core", 1e5, 1e-11,
                       {{6.26e8, 6.30e8}, {4.30e12, 4.39e12}, {600.0, 620.0}, {0.98, 1.02}, {0.31, 0.34}},
                       {P5(627777825.43873799, 4343730776337.5728, 610.03110387664265, 1, 0.32500000000000001),
                        P5(627777825.43873799, 4.3e12, 9000, 1, 0.32500000000000001)},
                       {P5(345277803.99130595, 4343730776337.5728, 610.03110387664265, 1, 0.32500000000000001),
                        P5(251111130.17549521, 4343730776337.5728, 610.03110387664265, 1, 0.32500000000000001),
                        P5(816111173.07035947, 4343730776337.5728, 610.03110387664265, 1, 0.32500000000000001),
                        P5(627777825.43873799, 6515596164506.3594, 793.04043503963544, 1, 0.32500000000000001),
                        P5(627777825.43873799, 4.3e12, 9000, 1, 0.32500000000000001),
                        P5(627777825.43873799, 4.3e12, 8250, 1, 0.32500000000000001),
                        P5(627777825.43873799, 868746155267.51465, 610.03110387664265, 1, 0.32500000000000001),
                        P5(627777825.43873799, 217186538816.87866, 610.03110387664265, 1, 0.32500000000000001)}});
    cs.push_back(scase{"shot_residual mantle", 1e5, 1e-11,
                       {{6.33e8, 6.40e8}, {3.15e12, 3.35e12}, {555.0, 570.0}, {0.93, 0.97}, {0.16, 0.19}},
                       {P5(636043328.68065608, 3451714398004.6226, 568.38494581066573, 0.93999999999999995, 0.2)},
                       {}});
    cs.push_back(scase{"shot_residual extrapolation", 1e10, 1e-11,
                       {{6.26e8, 6.30e8}, {4.30e12, 4.39e12}, {600.0, 620.0}, {0.98, 1.02}, {0.31, 0.34}},
                       {},
                       {P5(627777825.43873799, 868746155267.51465, 610.03110387664265, 1, 0.32500000000000001),
                        P5(627777825.43873799, 217186538816.87866, 610.03110387664265, 1, 0.32500000000000001)}});
    return cs;
}

aad::verify::io_spec<NA> make_spec(const scase& c) {
    aad::verify::io_spec<NA> sp{c.name, {}, {}, {}, {}};
    for (int i = 0; i < NA; ++i) {
        sp.io[i] = (i >= 5);
        sp.domain[i] = (i >= 5) ? aad::verify::range{0.0, 1.0} : aad::verify::range{c.dom[i].lo / U[i], c.dom[i].hi / U[i]};
    }
    auto scale = [](pt p) { for (int i = 0; i < 5; ++i) p[i] /= U[i]; return p; };
    for (const auto& p : c.v1) sp.v1_points.push_back(scale(p));
    for (const auto& p : c.v23) sp.v23_points.push_back(scale(p));
    return sp;
}

auto forward_at(const scase& c) {
    return [c](auto& Rp, auto& Pc, auto& Tc, auto& M, auto& fc, auto& F0, auto& F1, auto& F2) {
        using S = std::remove_reference_t<decltype(Rp)>;
        S F[3];
        shot_residual(S(U[0]) * Rp, S(U[1]) * Pc, S(U[2]) * Tc, M, fc, S(Tsurf), S(c.P0), S(c.tol), F);
        F0 = F[0];
        F1 = F[1];
        F2 = F[2];
    };
}

auto adjoint_at(const scase& c) {
    return [c](auto&... a) {
        aad::ad<double>* s[NA] = {&a...};
        aad::ad<double> Rp(U[0] * s[0]->v), Pc(U[1] * s[1]->v), Tc(U[2] * s[2]->v), M(s[3]->v), fc(s[4]->v);
        aad::ad<double> F[3];
        for (int i = 0; i < 3; ++i) F[i].a = s[5 + i]->a;
        shot_residual_adj(Rp, Pc, Tc, M, fc, Tsurf, c.P0, c.tol, F);
        s[0]->a += U[0] * Rp.a;
        s[1]->a += U[1] * Pc.a;
        s[2]->a += U[2] * Tc.a;
        s[3]->a += M.a;
        s[4]->a += fc.a;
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
