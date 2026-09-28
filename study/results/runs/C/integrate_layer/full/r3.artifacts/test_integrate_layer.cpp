// tests/adjoint/test_integrate_layer.cpp — V1/V2/V3 for integrate_layer (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierC/integrate_layer.hpp"
#include "src/adjoint/integrate_layer_adj.hpp"

#include <array>
#include <type_traits>
#include <vector>

// integrate_layer(m0, y0[3], h0, rho0, m_end, Mtot, P_stop, ode_tol, dir, layer, phase0, out[4], ctl[4]): m0, y0 = (r cm,
// P microbar, T K), h0, rho0 (g/cm^3), m_end and Mtot (g) differentiated; P_stop, ode_tol, dir, layer and phase0 are R7,
// fixed per case in the wrapper lambdas; ctl is the non-differentiated output (DESIGN §4, R7), not checked. Four
// differentiated outputs, so the `_io` drivers run on a flat argument list: 0 m0, 1-3 y0, 4 h0, 5 rho0, 6 m_end, 7 Mtot
// (pure inputs), 8-11 out = (m, r, P, T) at the end (output slots, io mask true; written once, never read by the
// caller: pre-state ignored, domain [0, 1] arbitrary, adjoint 0 on exit).
// Units: every argument and output in a power-of-two unit U (exact rescaling, as test_evolve_step.cpp): m0, m_end, m
// 2^90, r 2^28, P 2^40, T 2^10, h0 2^80, rho0 1, Mtot 2^92. Domains and hand points are declared in cgs and divided by U
// in make_spec.
// Cases: short layer segments that each cross phase boundaries, so that every boundary-coefficient arm of the crossing
// step is exercised (mantle q = 6 PPv->Brg, q = 5 Brg->Rwd, else and q = 4 Ol->Wds->Rwd outside-in; core line1 false
// hcp->liquid at 200 GPa, line1 true liquid->hcp at 90 GPa), each with the halving loop, the chord and the boundary
// Newton loop; plus a segment with no crossing (MAGRATHEA golden row, tests/primal/test_integrate_layer.cpp). Every
// random point ends at m_end (the final-step clip), dir = +1 and -1 are both covered, P_stop is not reached.
// V1 premise (DESIGN §9, the forward's documentation): the step-size control is not differentiated, so V1 compares the
// adjoint with finite differences of the whole integration only where the end point is pinned by the m_end clip and
// the step-sequence changes between x +- h move the value below V1's resolution (ode_tol = 1e-10; observed max rel err
// <= 1e-6 at these domains). Points in V2/V3 only (V2 checks the adjoint against f<dual>, which drops the same
// dependences): (1) P_stop exits (the end mass then moves with the non-differentiated steps; V1 d/dh0 differs by O(1)
// as designed); (2) the no-halving crossing (h0 = 3e17 <= hmax = 5.97e17 g crosses PPv->Brg in its first step, so the
// crossing step is cut without the halving loop; start 100 microbar above the boundary, a kink for V1); (3) the core
// liquid->hcp crossing at 90 GPa (the melting line and the adiabat are nearly parallel, |g| changes by ~3e-7 K across
// hmax against terms of ~7e3 K, and the chord's tangent (g0 dg1 - g1 dg0)/(g0 - g1)^2 carries that cancellation:
// f<dual> differs from converged finite differences by ~3e-6 relative at ode_tol 1e-10 and 5e-4 at 1e-12, FD stable in
// step and precision; a property of the forward's tangent, which V2 confirms the adjoint reproduces); the random points
// of that case stay in the liquid, far from the melting line; (4) golden whole-layer runs (whole core from the centre,
// whole mantle from the surface with several crossings), where step-sequence changes are dense.
// Not covered: failures (NaN outputs), the badfunc retry (a right-hand side that is not finite) and a crossing whose ends
// do not bracket the boundary; they need non-finite values or states outside the EOS ranges (test_evolve_step.cpp).
namespace {

constexpr int NA = 12;
using pt = std::array<double, NA>;

constexpr double U[NA] = {0x1p90, 0x1p28, 0x1p40, 0x1p10, 0x1p80, 1.0, 0x1p90, 0x1p92, 0x1p90, 0x1p28, 0x1p40, 0x1p10};

struct lcase {
    const char* name;
    int dir;
    int layer;
    int phase0;
    double P_stop;
    double ode_tol;
    aad::verify::range cgs[8];   // m0, r, P, T, h0, rho0, m_end, Mtot
    std::vector<pt> v1;          // cgs, outputs 0
    std::vector<pt> v23;         // cgs, outputs 0
};

// A cgs point: (m0, r, P, T, h0, rho0, m_end, Mtot); output slots 0.
pt P8(double m0, double r, double P, double T, double h0, double g, double me, double M) {
    return pt{m0, r, P, T, h0, g, me, M, 0, 0, 0, 0};
}

std::vector<lcase> make_cases() {
    std::vector<lcase> cs;
    cs.push_back(lcase{"integrate_layer mantle in PPv->Brg", 1, 1, 6, 1e5, 1e-10,
                       {{1.94e27, 1.95e27}, {3.47e8, 3.49e8}, {1.310e12, 1.315e12}, {2450.0, 2550.0},
                        {5e23, 2e24}, {5.4, 5.6}, {1.98e27, 1.99e27}, {5.9e27, 6.0e27}},
                       {},
                       {P8(1.94e27, 3.48e8, 1.3e12 + 100.0, 2500.0, 3e17, 5.5, 1.945e27, 5.97e27)}});
    cs.push_back(lcase{"integrate_layer mantle in Brg->Rwd", 1, 1, 5, 1e5, 1e-10,
                       {{4.90e27, 4.92e27}, {5.70e8, 5.72e8}, {2.31e11, 2.33e11}, {1750.0, 1850.0},
                        {5e23, 2e24}, {4.3, 4.5}, {4.95e27, 4.96e27}, {5.9e27, 6.0e27}},
                       {},
                       {}});
    cs.push_back(lcase{"integrate_layer mantle out Ol->Wds->Rwd", -1, 1, 2, 1e15, 1e-10,
                       {{4.6e26, 4.8e26}, {6.06e8, 6.08e8}, {1.020e11, 1.035e11}, {380.0, 420.0},
                        {5e23, 2e24}, {3.3, 3.5}, {5.4e26, 5.5e26}, {5.9e27, 6.0e27}},
                       {},
                       {P8(0, 627786569.47848773, 100000, 300, 38970676770223760, 3.2216970699172753,
                           4.0312350000000001e27, 5.9722e27)}});
    cs.push_back(lcase{"integrate_layer core in hcp->liquid", 1, 0, 0, 1e5, 1e-10,
                       {{8.7e26, 8.9e26}, {2.59e8, 2.61e8}, {2.00e12, 2.01e12}, {5010.0, 5030.0},
                        {5e23, 2e24}, {12.3, 12.7}, {9.9e26, 1.0e27}, {5.9e27, 6.0e27}},
                       {},
                       {P8(1e14, 11729.838251060526, 4376366458390.6777, 608.93215879066963, 25000000000000,
                           14.792286858998841, 1.1944400000000001e27, 5.9722e27)}});
    cs.push_back(lcase{"integrate_layer core out liquid", -1, 0, 1, 1e15, 1e-10,
                       {{3.99e27, 4.00e27}, {2.99e8, 3.01e8}, {9.00e11, 9.02e11}, {3700.0, 3720.0},
                        {5e23, 2e24}, {10.5, 11.0}, {4.005e27, 4.01e27}, {5.9e27, 6.0e27}},
                       {},
                       {P8(3.995e27, 3.0e8, 9.01e11, 3590.0, 1e24, 10.8, 4.065e27, 5.95e27),
                        P8(4.005e27, 2.995e8, 9.005e11, 3587.0, 6e23, 10.6, 4.068e27, 5.97e27)}});
    cs.push_back(lcase{"integrate_layer mantle in PPv", 1, 1, 6, 1.59e12, 1e-10,
                       {{1.1225e27, 1.1230e27}, {2.7560e8, 2.7570e8}, {1.5970e12, 1.5990e12}, {455.0, 460.0},
                        {1.2e23, 1.3e23}, {5.7, 5.8}, {1.1238e27, 1.1240e27}, {5.60e27, 5.62e27}},
                       {P8(1.1227736e27, 275642000.75224197, 1597890242263.7283, 457.25394462927494,
                           1.2310070383013952e23, 5.7601749411686614, 1.1238963736e27, 5.6138679999999999e27)},
                       {P8(1.1227736e27, 275642000.75224197, 1597890242263.7283, 457.25394462927494,
                           1.2310070383013952e23, 5.7601749411686614, 1.145e27, 5.6138679999999999e27),
                        P8(1.1229e27, 2.7565e8, 1.5985e12, 458.0, 1.25e23, 5.75, 1.15e27, 5.61e27)}});
    return cs;
}

aad::verify::io_spec<NA> make_spec(const lcase& c) {
    aad::verify::io_spec<NA> sp{c.name, {}, {}, {}, {}};
    for (int i = 0; i < NA; ++i) {
        sp.io[i] = (i >= 8);
        sp.domain[i] = (i >= 8) ? aad::verify::range{0, 1} : aad::verify::range{c.cgs[i].lo / U[i], c.cgs[i].hi / U[i]};
    }
    auto scale = [](pt p) { for (int i = 0; i < 8; ++i) p[i] /= U[i]; return p; };
    for (const auto& p : c.v1) sp.v1_points.push_back(scale(p));
    for (const auto& p : c.v23) sp.v23_points.push_back(scale(p));
    return sp;
}

auto forward_at(const lcase& c) {
    return [dir = c.dir, layer = c.layer, ph = c.phase0, Ps = c.P_stop, tol = c.ode_tol](
               auto& m0, auto& r, auto& P, auto& T, auto& h0, auto& g, auto& me, auto& Mtot, auto& o0, auto& o1,
               auto& o2, auto& o3) {
        using S = std::remove_reference_t<decltype(m0)>;
        const S y0[3] = {S(U[1]) * r, S(U[2]) * P, S(U[3]) * T};
        S out[4];
        aad::scalar_t<S> ctl[4];
        integrate_layer(S(U[0]) * m0, y0, S(U[4]) * h0, S(U[5]) * g, S(U[6]) * me, S(U[7]) * Mtot, S(Ps), S(tol), dir,
                        layer, ph, out, ctl);
        o0 = S(1.0 / U[8]) * out[0];
        o1 = S(1.0 / U[9]) * out[1];
        o2 = S(1.0 / U[10]) * out[2];
        o3 = S(1.0 / U[11]) * out[3];
    };
}

auto adjoint_at(const lcase& c) {
    return [dir = c.dir, layer = c.layer, ph = c.phase0, Ps = c.P_stop, tol = c.ode_tol](auto&... a) {
        aad::ad<double>* s[NA] = {&a...};
        aad::ad<double> m0(U[0] * s[0]->v), h0(U[4] * s[4]->v), g(U[5] * s[5]->v), me(U[6] * s[6]->v),
            Mtot(U[7] * s[7]->v);
        aad::ad<double> y0[3], out[4];
        for (int i = 0; i < 3; ++i) y0[i].v = U[1 + i] * s[1 + i]->v;
        for (int i = 0; i < 4; ++i) out[i].a = s[8 + i]->a / U[8 + i];
        double ctl[4];
        integrate_layer_adj(m0, y0, h0, g, me, Mtot, Ps, tol, dir, layer, ph, out, ctl);
        s[0]->a += U[0] * m0.a;
        s[4]->a += U[4] * h0.a;
        s[5]->a += U[5] * g.a;
        s[6]->a += U[6] * me.a;
        s[7]->a += U[7] * Mtot.a;
        for (int i = 0; i < 3; ++i) s[1 + i]->a += U[1 + i] * y0[i].a;
        for (int i = 0; i < 4; ++i) {
            s[8 + i]->v = out[i].v / U[8 + i];
            s[8 + i]->a = out[i].a;
        }
    };
}

}  // namespace

TEST_CASE("V1 finite difference: integrate_layer") {
    for (const auto& c : make_cases()) ::aad::verify::v1_io(make_spec(c), forward_at(c), adjoint_at(c));
}
TEST_CASE("V2 dot-product: integrate_layer") {
    for (const auto& c : make_cases()) ::aad::verify::v2_io(make_spec(c), forward_at(c), adjoint_at(c));
}
TEST_CASE("V3 contract: integrate_layer") {
    for (const auto& c : make_cases()) ::aad::verify::v3_io(make_spec(c), forward_at(c), adjoint_at(c));
}
