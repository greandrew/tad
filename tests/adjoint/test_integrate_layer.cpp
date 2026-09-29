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

// integrate_layer(m0, y0[3], h0, rho0, m_end, Mtot, P_stop, ode_tol, dir, layer, phase0, out[4], ctl[4]). Differentiated:
// m0, y0 = (r cm, P microbar, T K), h0, rho0 (g/cm^3), m_end, Mtot (g). P_stop, ode_tol, dir, layer and phase0 are R7 and
// fixed per case in the wrapper lambdas; ctl is a non-differentiated output (DESIGN §4, R7), not checked. Flat `_io`
// argument list: 0 m0, 1-3 y0, 4 h0, 5 rho0, 6 m_end, 7 Mtot (pure inputs), 8-11 out = (m, r, P, T) at the end (output
// slots, io mask true; written once, never read: pre-state ignored, domain [0, 1] arbitrary, adjoint 0 on exit).
// Units: every argument and output is expressed in a power-of-two unit (exact rescaling), per case the power of two
// nearest the middle of the argument's domain (outputs: m_end, r, P, T), so derivatives are O(1) and V1's floor is
// meaningful (test_evolve_step.cpp precedent).
// Paths. The random domains of each case keep the phase at y0 equal to phase0, the end state >= 0.3 GPa / 50 K from every
// phase boundary, and the end mass at m_end (final-step clip) or, in the P_stop case, at the step that passes P_stop.
// The step-size control is not differentiated (the forward's documented derivative, taken at the executed step sequence),
// so V1 holds only to about 300 ode_tol relative (integrate_layer.hpp), below V1's 1e-6 at 1e-10 (the outside-in core
// crossing does not reach it: see there). A layer that ends at P_stop ends where the step control put the grid, so P_stop
// exits are V2/V3 points. Where the
// phase-boundary halving loop keeps a different set of grid points at x +- h the boundary point it finds is the same
// root to the tolerance of its tiny fixed steps, so that is not a kink; the boundary Newton's recorded count converges
// to 1e-13 of g's terms, a count flip below V1 resolution (DESIGN §9).
// Cases: mantle Brg -> Rwd inside-out and Rwd -> Brg outside-in, core Fe hcp -> Fe liquid inside-out (each with the
// halving loop and the cut of the crossing step), core liquid outside-in, mantle Brg and Fo single phase, mantle Brg one
// clipped step at ode_tol 1e-4; V2/V3 hand points: the core liquid -> hcp crossing outside-in, a first step h0 <= hmax
// that crosses the Brg boundary at once (no halving loop), a first step with no bracket (switch at the end of the step),
// the Brg -> Rwd crossing at 1e-4 (the boundary Newton loop iterates), a layer stopped by P_stop, and a surface layer
// whose first attempts reach P < 0 (badfunc, the step halved and retried by the layer loop). Not reached: a fixed step of
// the halving loop rejected by the control or non-finite, and the failure exits (their outputs are NaN, no V1-V3 check).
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
    aad::verify::range dom[8];   // cgs: m0, r, P, T, h0, rho0, m_end, Mtot
    std::vector<pt> v1;          // cgs, outputs 0
    std::vector<pt> v23;         // cgs, outputs 0
};

// A cgs point: (m0, r, P, T, h0, rho0, m_end, Mtot); output slots 0.
pt P8(double m0, double r, double P, double T, double h0, double rho0, double m_end, double Mtot) {
    return pt{m0, r, P, T, h0, rho0, m_end, Mtot, 0, 0, 0, 0};
}

double pow2_near(double lo, double hi) { return std::exp2(std::round(std::log2(0.5 * (std::fabs(lo) + std::fabs(hi))))); }

std::array<double, NA> units(const lcase& c) {
    std::array<double, NA> U{};
    for (int i = 0; i < 8; ++i) U[i] = pow2_near(c.dom[i].lo, c.dom[i].hi);
    U[8] = U[6];
    U[9] = U[1];
    U[10] = U[2];
    U[11] = U[3];
    return U;
}

std::vector<lcase> make_cases() {
    std::vector<lcase> cs;
    constexpr double ME = 5.9722e27;
    // mantle, inside-out: Brg (5) at ~30 GPa, 2000 K to Rwd (4) at ~21.4 GPa (boundaries 22.6 and 20.4 GPa). V2/V3 hand
    // points: Brg 10 microbar above its boundary (22.48 GPa at 2000 K) with h0 = 1e17 <= hmax = 6e17 g (dP ~ -30
    // microbar): the first step crosses, dm <= hmax, so the crossing step is cut without the halving loop; y0 in Rwd (21
    // GPa) with phase0 = 5 and h0 = 1e17: the first step "changes" the phase, the Brg curve does not change sign over it
    // (no bracket), so the switch stays at the end of the step.
    cs.push_back(lcase{"integrate_layer mantle Brg-Rwd in", +1, 1, 5, 1e6, 1e-10,
                       {{3.49e27, 3.51e27}, {4.95e8, 5.05e8}, {2.98e11, 3.02e11}, {1950, 2050}, {5e23, 2e24}, {4.2, 4.6},
                        {3.79e27, 3.81e27}, {5.9e27, 6.1e27}},
                       {P8(3.5e27, 5e8, 3e11, 2000, 1e24, 4.4247, 3.8e27, ME)},
                       {P8(3.5e27, 5e8, 224800000010.0, 2000, 1e17, 4.3, 3.6e27, ME),
                        P8(3.5e27, 5e8, 2.1e11, 2000, 1e17, 4.2, 3.6e27, ME)}});
    // mantle, outside-in: Rwd (4) at ~21 GPa, 1900 K to Brg (5) at ~34 GPa
    cs.push_back(lcase{"integrate_layer mantle Rwd-Brg out", -1, 1, 4, 1e15, 1e-10,
                       {{1.49e27, 1.51e27}, {5.25e8, 5.35e8}, {2.08e11, 2.12e11}, {1870, 1930}, {5e23, 2e24}, {3.6, 4.0},
                        {1.89e27, 1.91e27}, {5.9e27, 6.1e27}},
                       {P8(1.5e27, 5.3e8, 2.1e11, 1900, 1e24, 3.7915, 1.9e27, ME)},
                       {}});
    // core, inside-out: Fe hcp (0) at ~330 GPa, 6700 K to Fe liquid (1) at ~297 GPa
    cs.push_back(lcase{"integrate_layer core hcp-liquid in", +1, 0, 0, 1e6, 1e-10,
                       {{4.9e25, 5.1e25}, {0.99e8, 1.01e8}, {3.28e12, 3.32e12}, {6650, 6750}, {5e23, 2e24}, {13.0, 14.0},
                        {1.95e26, 2.05e26}, {5.9e27, 6.1e27}},
                       {P8(5e25, 1e8, 3.3e12, 6700, 1e24, 13.5, 2e26, ME)},
                       {}});
    // core, outside-in (m = Mtot - enclosed mass): Fe liquid (1) at ~297 GPa, 6500 K, single phase over ~9 GPa (the
    // melting line 13.7 P + 2328 K stays >= 35 K below T). V2/V3 hand point: on to Fe hcp (0) at ~330 GPa (halving loop,
    // cut, Newton). That crossing is not a V1 point: the core's boundary curve is in K with terms ~1e4 K and changes by
    // only ~1e-6 K over a crossing step hc <= hmax = ME ode_tol at 1e-10, so the chord s = g0 / (g0 - g1) (the Newton
    // test already holds there) carries the rounding of g0 - g1, ~1e-5 relative and growing as 1/ode_tol, into the
    // switch position's derivative, while the undifferentiated step response grows as ode_tol. The forward's own
    // derivative (f<dual>) then differs from FD by 1e-6 - 1e-5 (observed 5e-5 at 1e-12, 3e-6 at 1e-10, 9e-6 at 3e-10,
    // 1e-5 at 1e-9); V2 agrees with it to 1e-14 throughout.
    cs.push_back(lcase{"integrate_layer core liquid out", -1, 0, 1, 1e15, 1e-10,
                       {{5.7715e27, 5.7735e27}, {1.54e8, 1.56e8}, {2.96e12, 2.98e12}, {6470, 6530}, {5e23, 2e24},
                        {12.5, 13.5}, {5.816e27, 5.818e27}, {5.971e27, 5.974e27}},
                       {P8(5.7722e27, 1.55e8, 2.97e12, 6500, 1e24, 13.0, 5.817e27, 5.9722e27)},
                       {P8(5.7722e27, 1.55e8, 2.97e12, 6500, 1e24, 13.0, 5.921e27, 5.9722e27)}});
    // mantle, inside-out, single phase (Brg) to m_end at ~28.5 GPa, above P_stop = 25 GPa. V2/V3 hand point: m_end far
    // beyond, the layer stops at the first grid point with P <= P_stop. Its mass is where the step control put the grid,
    // which the derivative at the executed step sequence does not follow (integrate_layer.hpp), so it is not a V1 point.
    cs.push_back(lcase{"integrate_layer mantle Brg P_stop in", +1, 1, 5, 2.5e11, 1e-10,
                       {{3.49e27, 3.51e27}, {4.95e8, 5.05e8}, {2.98e11, 3.02e11}, {1950, 2050}, {5e23, 2e24}, {4.2, 4.6},
                        {3.55e27, 3.56e27}, {5.9e27, 6.1e27}},
                       {},
                       {P8(3.5e27, 5e8, 3e11, 2000, 1e24, 4.4247, 4.5e27, ME)}});
    // mantle, inside-out, Fo (2) at ~5 GPa, 1600 K, single phase to m_end (P_stop = 0.2 GPa not reached). V2/V3 hand
    // point: Fo at 0.5 GPa near the surface, h0 = 5e25 g reaches P < 0 (rho = NaN): evolve_step returns badfunc, the layer
    // loop halves the step and retries with a recomputed start derivative until a grid point has P <= P_stop.
    cs.push_back(lcase{"integrate_layer mantle Fo / badfunc retry in", +1, 1, 2, 2e9, 1e-10,
                       {{5.0e27, 5.02e27}, {6.0e8, 6.1e8}, {4.9e10, 5.1e10}, {1590, 1610}, {5e23, 2e24}, {3.2, 3.5},
                        {5.1e27, 5.12e27}, {5.9e27, 6.1e27}},
                       {},
                       {P8(5.9555e27, 6.3e8, 5e9, 1600, 5e25, 3.3, 6.05e27, 6.1e27)}});
    // mantle, inside-out, Brg, coarse tolerance 1e-4: random points are one step clipped at m_end (m_end - m0 < h0), so
    // no control-chosen step length enters. V2/V3 hand point: the Brg -> Rwd crossing at 1e-4, where the crossing step
    // (hc <= hmax = 6e23 g) is long enough that the chord misses the boundary by more than the Newton test allows, so the
    // bounded Newton loop on the step fraction iterates (at ode_tol <= 1e-6 the chord already passes the test).
    cs.push_back(lcase{"integrate_layer mantle Brg coarse / Newton in", +1, 1, 5, 1e6, 1e-4,
                       {{3.49e27, 3.51e27}, {4.95e8, 5.05e8}, {2.98e11, 3.02e11}, {1950, 2050}, {3e25, 4e25}, {4.2, 4.6},
                        {3.515e27, 3.518e27}, {5.9e27, 6.1e27}},
                       {},
                       {P8(3.5e27, 5e8, 3e11, 2000, 1e24, 4.4247, 3.8e27, ME)}});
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

// Forward on double / long double / dual: unscale the inputs, call, rescale the outputs.
auto forward_at(const lcase& c) {
    return [c, U = units(c)](auto& m0, auto& r, auto& P, auto& T, auto& h0, auto& rho0, auto& m_end, auto& Mtot, auto& om,
                             auto& orr, auto& oP, auto& oT) {
        using S = std::remove_reference_t<decltype(m0)>;
        const S y0[3] = {S(U[1]) * r, S(U[2]) * P, S(U[3]) * T};
        S out[4];
        aad::scalar_t<S> ctl[4];
        integrate_layer(S(U[0]) * m0, y0, S(U[4]) * h0, S(U[5]) * rho0, S(U[6]) * m_end, S(U[7]) * Mtot, S(c.P_stop),
                        S(c.ode_tol), c.dir, c.layer, c.phase0, out, ctl);
        om = S(1.0 / U[8]) * out[0];
        orr = S(1.0 / U[9]) * out[1];
        oP = S(1.0 / U[10]) * out[2];
        oT = S(1.0 / U[11]) * out[3];
    };
}

// Adjoint: the same unit changes on ad<double> (test code only): input values times U, output seeds times 1/U;
// input adjoints accumulate times U, output values reported times 1/U, output adjoints (0 on exit) copied back.
auto adjoint_at(const lcase& c) {
    return [c, U = units(c)](auto&... a) {
        aad::ad<double>* s[NA] = {&a...};
        aad::ad<double> m0(U[0] * s[0]->v), h0(U[4] * s[4]->v), rho0(U[5] * s[5]->v), m_end(U[6] * s[6]->v),
            Mtot(U[7] * s[7]->v);
        aad::ad<double> y0[3], out[4];
        for (int i = 0; i < 3; ++i) y0[i].v = U[1 + i] * s[1 + i]->v;
        for (int i = 0; i < 4; ++i) out[i].a = s[8 + i]->a / U[8 + i];
        double ctl[4];
        integrate_layer_adj(m0, y0, h0, rho0, m_end, Mtot, c.P_stop, c.ode_tol, c.dir, c.layer, c.phase0, out, ctl);
        s[0]->a += U[0] * m0.a;
        for (int i = 0; i < 3; ++i) s[1 + i]->a += U[1 + i] * y0[i].a;
        s[4]->a += U[4] * h0.a;
        s[5]->a += U[5] * rho0.a;
        s[6]->a += U[6] * m_end.a;
        s[7]->a += U[7] * Mtot.a;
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
