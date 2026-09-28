// tests/adjoint/test_integrate_layer.cpp — V1/V2/V3 for integrate_layer (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierC/integrate_layer.hpp"
#include "src/adjoint/integrate_layer_adj.hpp"

#include <array>
#include <cmath>
#include <type_traits>
#include <vector>

// integrate_layer(m0, y0[3], h0, rho0, m_end, Mtot, P_stop, ode_tol, dir, layer, phase0, out[4], ctl[4]): m0, y0 = (r cm,
// P microbar, T K), h0 (g), rho0 (g/cm^3), m_end and Mtot (g) differentiated; P_stop, ode_tol, dir, layer and phase0
// are R7, fixed per case in the wrapper lambdas; ctl is the non-differentiated output (DESIGN §4, R7), not checked.
// Four differentiated outputs, so the `_io` drivers run on a flat argument list: 0 m0, 1-3 y0, 4 h0, 5 rho0, 6 m_end,
// 7 Mtot (pure inputs), 8-11 out = (m, r, P, T) (output slots, io mask true; written once, never read: pre-state
// ignored, domain [0, 1] arbitrary, adjoint 0 on exit).
// Units: every argument and output in a power-of-two unit U (exact rescaling) chosen per case from its domain, so all
// derivatives are O(1) and V1/V2 see every component: m0, m_end and out m share one unit, y0 and out (r, P, T) share
// theirs. Domains are declared in cgs and divided by U in make_spec.
// Paths. The step-size control is not differentiated (the forward's contract): the adjoint is the derivative at the
// executed step sequence, and V1's difference quotient also sees the steps' response to the state, of the order of
// the tolerance. ode_tol = 1e-10 keeps that below V1's 1e-6 (the forward documents ~300 ode_tol). The end mass is
// the clip at m_end (out m = m_end exactly). Cases: core outside-in and inside-out (from the centre, golden
// neighbourhoods of tests/primal/test_integrate_layer.cpp, layer shortened) without a phase change; mantle outside-in
// Ol -> Wds -> Rwd, mantle inside-out PPv -> Brg and a hot core inside-out Fe hcp -> Fe liquid (layer 0 boundary,
// start 7-54 K below the melting line at ~125 GPa; every random point ends liquid), each crossing with the halving
// loop (dm >> hmax = M_E ode_tol) and the cut at the boundary.
// The switch follows the boundary, so its motion is differentiated; the halving count and the grid points left by
// the halving loop change under a V1 step, but they move the value only at the tolerance level (the forward's
// design), so they are not kinks. V2/V3 add full golden layers (the mantle from the surface with four crossings,
// the core outside-in). The stop at P_stop (case "P_stop"): the loop ends after the step that crosses P_stop, so
// the end point is set by the (non-differentiated) step control; V1's difference quotient sees that and cannot
// agree, so that case runs V2/V3 only (V2 checks the adjoint against f<dual>, which follows the same convention).
// Branch points. Layer-0 boundary: line 2 (T > 13.7 P + 2328, above 320/3 GPa) by the 125 GPa hot core, line 1
// (T > 12.8 P + 2424, below it) by a hot core started at 95 GPa 2-7 K below the line (V1 and V2/V3). Along line 1 the
// adiabat runs nearly parallel to the melting line, so T_out(T0) curves strongly once the crossing lies further out:
// at a 15 K margin V1's central difference at the harness step carries a truncation error of 2.5e-6 relative in
// d(r, T)_out / d T0 (it scales as h^2 and does not depend on ode_tol), hence the small margins; the meeting
// point of the lines (a kink) by a V2/V3 start at P = 320/3 GPa three quanta below the line, where the crossing step
// starts. The boundary fraction always takes at least one Newton step (the forward), so its derivative is the
// boundary's; the clamp s -> 0 takes effect at a V2/V3 start one quantum below line 2 (P = 121.4659 GPa), where the
// Newton correction of the rounding in g exceeds the chord's s. Non-bracketing crossing steps (the switch stays at
// the end of the step): V2/V3 starts exactly on the boundary (g0 == 0 in double), for line 2 at 120 GPa and for line 1
// at 95 GPa and at 320/3 GPa. The badfunc halving retry: V2/V3-only case "mantle in badfunc" (first step 2e25-1e26 g
// from 0.1 GPa overshoots to P < 0, the density is NaN; the layer then ends at P_stop, so no V1). KNOWN FAILURE there
// (V2 NaN, V3 not doubled): the failed attempt's outputs are discarded (adjoint 0), but evolve_step_adj's reverse of
// that attempt multiplies those zeros by its NaN partials (0 * NaN = NaN) into t0, h, rho_guess, y0; a fix belongs in
// evolve_step_adj or the library, not in this function.
// Not reachable, so not targeted: inside the halving loop a fixed step whose right-hand side is not finite (b1F, !fnF)
// or that the control rejects (rjF). Every fixed step has the old phase, starts inside the step just accepted
// (length dm, finite, error ratio <= 1.1) and is at most dm/2 long, so its error ratio is ~1/32 of an accepted one and
// its right-hand side is evaluated on the same stretch of solution; none occurred in 400 runs over the cases below
// with ode_tol 1e-10-1e-4 and h0 1e21-1e26 g. The clamp s -> 1 (the crossing step's end on the boundary to rounding)
// cannot be placed from the inputs. Failure exits (NaN outputs) cannot pass V3's value check (NaN != NaN).
namespace {

constexpr int NA = 12;
using pt = std::array<double, NA>;

struct lcase {
    const char* name;
    int dir;
    int layer;
    int phase0;
    double P_stop;
    double ode_tol;
    aad::verify::range dom[8];   // cgs: m0, r0, P0, T0, h0, rho0, m_end, Mtot
    std::vector<pt> v1;          // cgs, outputs 0
    std::vector<pt> v23;         // cgs, outputs 0
    bool run_v1;
};

// A cgs point: (m0, r, P, T, h0, rho0, m_end, Mtot); output slots 0.
pt P8(double m0, double r, double P, double T, double h0, double rho0, double m_end, double M) {
    return pt{m0, r, P, T, h0, rho0, m_end, M, 0, 0, 0, 0};
}

double p2(double x) { return std::exp2(std::round(std::log2(x))); }   // power of two nearest to x (exact scaling)

std::array<double, NA> units(const lcase& c) {
    std::array<double, NA> u{};
    for (int i = 0; i < 8; ++i) u[i] = p2(std::max(std::fabs(c.dom[i].lo), std::fabs(c.dom[i].hi)));
    u[8] = u[6];    // out m: unit of m_end
    u[9] = u[1];    // out r
    u[10] = u[2];   // out P
    u[11] = u[3];   // out T
    return u;
}

std::vector<lcase> make_cases() {
    std::vector<lcase> cs;
    // core outside-in, Fe hcp throughout (golden row 1 neighbourhood, layer shortened)
    cs.push_back(lcase{"integrate_layer core out", -1, 0, 0, 1e15, 1e-10,
                       {{4.00e27, 4.06e27}, {3.25e8, 3.32e8}, {1.50e12, 1.56e12}, {445.0, 462.0}, {1.2e23, 1.5e23},
                        {11.6, 12.1}, {4.25e27, 4.35e27}, {5.90e27, 6.05e27}},
                       {P8(4.031235e27, 328512700.08320326, 1528503236004.8301, 453.83399337307327, 1.3742999250651413e23,
                           11.854083614096316, 4.3e27, 5.9722e27)},
                       {P8(4.031235e27, 328512700.08320326, 1528503236004.8301, 453.83399337307327, 1.3742999250651413e23,
                           11.854083614096316, 4.7777599999999999e27, 5.9722e27)},
                       true});
    // core inside-out from the centre, Fe hcp throughout (golden row 61 neighbourhood, layer shortened)
    cs.push_back(lcase{"integrate_layer core in", +1, 0, 0, 1e5, 1e-10,
                       {{0.8e14, 1.2e14}, {11600.0, 11850.0}, {4.2e12, 4.5e12}, {595.0, 620.0}, {2e13, 3e13},
                        {14.6, 15.0}, {2e26, 3e26}, {5.90e27, 6.05e27}},
                       {P8(1e14, 11729.838251060526, 4376366458390.6777, 608.93215879066963, 2.5e13, 14.792286858998841, 2.5e26,
                           5.9722e27)},
                       {},
                       true});
    // mantle outside-in across Ol -> Wds -> Rwd (synthetic start at ~9.8 GPa, ~2 GPa of layer)
    cs.push_back(lcase{"integrate_layer mantle out Ol-Wds-Rwd", -1, 1, 2, 1e15, 1e-10,
                       {{4.4e26, 4.6e26}, {6.05e8, 6.12e8}, {9.6e10, 9.9e10}, {375.0, 395.0}, {5e23, 1e24}, {3.4, 3.7},
                        {5.5e26, 5.7e26}, {5.90e27, 6.05e27}},
                       {},
                       {P8(0.0, 627786569.47848773, 100000.0, 300.0, 38970676770223760.0, 3.2216970699172753, 4.0312350000000001e27,
                           5.9722e27)},
                       true});
    // mantle inside-out across PPv -> Brg (synthetic start at ~118 GPa)
    cs.push_back(lcase{"integrate_layer mantle in PPv-Brg", +1, 1, 6, 1e5, 1e-10,
                       {{1.49e27, 1.51e27}, {3.45e8, 3.55e8}, {1.175e12, 1.185e12}, {450.0, 470.0}, {1e23, 1.5e23},
                        {5.4, 5.8}, {1.57e27, 1.59e27}, {5.5e27, 5.7e27}},
                       {},
                       {},
                       true});
    // hot core inside-out across Fe hcp -> Fe liquid (synthetic start at ~125 GPa, 7-54 K below the melting line)
    // V2/V3: start exactly on line 2 (g0 == 0: the crossing step does not bracket) and one quantum below it (the
    // Newton step is clamped to s = 0)
    cs.push_back(lcase{"integrate_layer core in hcp-liquid", +1, 0, 0, 1e5, 1e-10,
                       {{1.49e27, 1.51e27}, {3.15e8, 3.25e8}, {1.24e12, 1.26e12}, {4000.0, 4020.0}, {5e23, 1e24},
                        {12.0, 13.0}, {1.85e27, 1.87e27}, {5.90e27, 6.05e27}},
                       {},
                       {P8(1.5e27, 3.2e8, 1.2e12, 3972.0, 7e23, 12.5, 1.6e27, 5.9722e27),
                        P8(1.5e27, 3.2e8, 1214659000000.0, 3992.0828299999994, 7e23, 12.5, 1.52e27, 5.9722e27)},
                       true});
    // hot core inside-out across Fe hcp -> Fe liquid below 320/3 GPa (line 1): start at ~95 GPa, 2-7 K below the
    // melting line, crossing at ~94 GPa. V2/V3: on the meeting point of the two lines (three quanta below, bracketing)
    // and exactly on it (g0 == 0), and exactly on line 1 at 95 GPa (g0 == 0)
    cs.push_back(lcase{"integrate_layer core in hcp-liquid line 1", +1, 0, 0, 1e5, 1e-10,
                       {{1.49e27, 1.51e27}, {3.15e8, 3.25e8}, {0.949e12, 0.951e12}, {3634.0, 3636.5}, {5e23, 1e24},
                        {12.0, 13.0}, {1.85e27, 1.87e27}, {5.90e27, 6.05e27}},
                       {},
                       {P8(1.5e27, 3.2e8, 1066666666666.6667, 3789.3333333333326, 7e23, 12.5, 1.52e27, 5.9722e27),
                        P8(1.5e27, 3.2e8, 1066666666666.6667, 3789.3333333333335, 7e23, 12.5, 1.52e27, 5.9722e27),
                        P8(1.5e27, 3.2e8, 0.95e12, 3640.0, 7e23, 12.5, 1.6e27, 5.9722e27)},
                       true});
    // mantle inside-out from 0.1 GPa with a first step that overshoots to P < 0: the badfunc halving retry; the layer
    // ends at P_stop (V2/V3 only, see the header)
    cs.push_back(lcase{"integrate_layer mantle in badfunc", +1, 1, 2, 1e5, 1e-10,
                       {{5.49e27, 5.51e27}, {6.15e8, 6.25e8}, {0.9e9, 1.1e9}, {1490.0, 1510.0}, {2e25, 1e26}, {3.2, 3.4},
                        {5.90e27, 5.95e27}, {5.95e27, 6.0e27}},
                       {},
                       {},
                       false});
    // mantle inside-out stopped by P_stop before m_end (V2/V3 only, see the header)
    cs.push_back(lcase{"integrate_layer mantle in P_stop", +1, 1, 6, 1.16e12, 1e-10,
                       {{1.49e27, 1.51e27}, {3.45e8, 3.55e8}, {1.175e12, 1.185e12}, {450.0, 470.0}, {1e23, 1.5e23},
                        {5.4, 5.8}, {1.57e27, 1.59e27}, {5.5e27, 5.7e27}},
                       {},
                       {},
                       false});
    return cs;
}

aad::verify::io_spec<NA> make_spec(const lcase& c) {
    const auto U = units(c);
    aad::verify::io_spec<NA> sp{c.name, {}, {}, {}, {}};
    for (int i = 0; i < NA; ++i) {
        sp.io[i] = (i >= 8);
        sp.domain[i] = (i >= 8) ? aad::verify::range{0, 1} : aad::verify::range{c.dom[i].lo / U[i], c.dom[i].hi / U[i]};
    }
    auto scale = [&](pt p) { for (int i = 0; i < 8; ++i) p[i] /= U[i]; return p; };
    for (const auto& p : c.v1) sp.v1_points.push_back(scale(p));
    for (const auto& p : c.v23) sp.v23_points.push_back(scale(p));
    return sp;
}

auto forward_at(const lcase& c) {
    return [dir = c.dir, layer = c.layer, ph = c.phase0, Ps = c.P_stop, tol = c.ode_tol, U = units(c)](
               auto& m0, auto& r, auto& P, auto& T, auto& h0, auto& rho0, auto& m_end, auto& Mtot, auto& om, auto& orr,
               auto& oP, auto& oT) {
        using S = std::remove_reference_t<decltype(m0)>;
        const S y0[3] = {S(U[1]) * r, S(U[2]) * P, S(U[3]) * T};
        S out[4];
        aad::scalar_t<S> ctl[4];
        integrate_layer(S(U[0]) * m0, y0, S(U[4]) * h0, S(U[5]) * rho0, S(U[6]) * m_end, S(U[7]) * Mtot, S(Ps), S(tol), dir,
                        layer, ph, out, ctl);
        om = S(1.0 / U[8]) * out[0];
        orr = S(1.0 / U[9]) * out[1];
        oP = S(1.0 / U[10]) * out[2];
        oT = S(1.0 / U[11]) * out[3];
    };
}

auto adjoint_at(const lcase& c) {
    return [dir = c.dir, layer = c.layer, ph = c.phase0, Ps = c.P_stop, tol = c.ode_tol, U = units(c)](auto&... a) {
        aad::ad<double>* s[NA] = {&a...};
        aad::ad<double> m0(U[0] * s[0]->v), h0(U[4] * s[4]->v), rho0(U[5] * s[5]->v), m_end(U[6] * s[6]->v),
            Mtot(U[7] * s[7]->v);
        aad::ad<double> y0[3], out[4];
        for (int i = 0; i < 3; ++i) y0[i].v = U[1 + i] * s[1 + i]->v;
        for (int i = 0; i < 4; ++i) out[i].a = s[8 + i]->a / U[8 + i];
        double ctl[4];
        integrate_layer_adj(m0, y0, h0, rho0, m_end, Mtot, Ps, tol, dir, layer, ph, out, ctl);
        s[0]->a += U[0] * m0.a;
        s[4]->a += U[4] * h0.a;
        s[5]->a += U[5] * rho0.a;
        s[6]->a += U[6] * m_end.a;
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
    for (const auto& c : make_cases())
        if (c.run_v1) ::aad::verify::v1_io(make_spec(c), forward_at(c), adjoint_at(c));
}
TEST_CASE("V2 dot-product: integrate_layer") {
    for (const auto& c : make_cases()) ::aad::verify::v2_io(make_spec(c), forward_at(c), adjoint_at(c));
}
TEST_CASE("V3 contract: integrate_layer") {
    for (const auto& c : make_cases()) ::aad::verify::v3_io(make_spec(c), forward_at(c), adjoint_at(c));
}
