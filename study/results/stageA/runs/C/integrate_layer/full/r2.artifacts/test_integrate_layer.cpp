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
// P microbar, T K), h0, rho0 (g/cm^3), m_end and Mtot (g) differentiated; P_stop, ode_tol, dir, layer and phase0 are R7
// and fixed per case in the wrapper lambdas; ctl is the non-differentiated output (DESIGN §4, R7), not checked. Flat
// `_io` argument list: 0 m0, 1-3 y0, 4 h0, 5 rho0, 6 m_end, 7 Mtot (pure inputs), 8-11 out = (m, r, P, T) (output slots,
// io mask true; written once, never read: pre-state ignored, domain [0, 1] arbitrary, adjoint 0 on exit).
// Units as in test_evolve_step.cpp: every argument and output in a power-of-two unit U (exact rescaling): m0, m_end, m
// 2^90, Mtot 2^92, h0 2^83, r 2^28, P 2^40, T 2^10, rho 1.
// What V1 can check. The forward's derivative is taken at the executed step sequence: every step length after the first
// comes from the step control on values (R7), so a finite difference of the whole integration sees the steps' response
// to the inputs and the tangent does not. Where the output is the state at m_end this response is truncation-level and
// V1 holds at moderate tolerances; two effects set the choices below. (1) The boundary fraction of a crossing step is the
// chord s = g0 / (g0 - g1) whenever its residual is already below 1e-13 of g's terms (no Newton step), and at tight
// tolerances the crossing step (<= M_earth * ode_tol) is so short that g0 - g1 is only ~1e2-1e3 times the rounding of
// g's cancelling terms: the tangent of the switch position then carries a relative error ~ rounding / (g0 - g1), which
// grows as ode_tol shrinks (core, dT/dT0: 2e-8 at 1e-9, 3e-6 at 1e-10, 8e-5 at 1e-12, 2e-3 at 1e-13, against a
// finite difference stable to 1e-9 over tolerances and steps); adjoint and tangent agree to 1e-15 throughout. The tight
// mantle crossing cases therefore run at ode_tol = 1e-9; tight core crossings are V2/V3 points (see the core cases).
// (2) A layer that stops at P_stop ends at a step whose length came from the control, so its end mass has a derivative
// the tangent omits; the P_stop case stops after the first step (h0, which is differentiated). Paths that V1 cannot
// compare — the backup loop at a loose tolerance (its fixed steps are dm / 2^k of a non-differentiated dm), a retried
// step (badfunc: h halved on values) followed by a P_stop exit, full golden layers with hundreds of controlled steps —
// are V2/V3 hand points only (V2/V3 compare the adjoint with the tangent on the same path). Loose tolerance crossings are
// V1-exact when the whole window is one clipped final step (h0 > m_end - m0 <= M_earth * ode_tol): the crossing step is
// m_end - m0, the chord and Newton run on it, and the step after the switch is clipped to m_end again, so no step length
// is a control value.
// Every V1 point keeps the same path at x +- h_i: domains keep the start phase >= 1e9 microbar / >= 6 K from its
// boundary and the crossing inside the window; value-dependent counts inside the callees (eos_density's Newton count,
// the boundary Newton count, the number of controlled steps and backup halvings) move the result below V1 resolution,
// so they are count flips, not kinks (DESIGN §9). Failure exits (no phase, a step that cannot meet the tolerance,
// a failed boundary refinement, an unrecoverable right-hand side) set every output to NaN: no V1-V3 comparison is
// possible and they are not tested; their mirrors take only zero seeds. Arms no point reaches: the no-bracket arm
// (g0, g1 of one sign although the phase changed; with these boundary lines the step that changes the phase changes
// the sign of g), a backup fixed step rejected by the control (status failure), and non-finite right-hand sides inside
// the backup loop and the crossing step.
// Physical states: hot mantle and core states around MAGRATHEA's default phase boundaries (PPv/Brg: P = 112.5 + 7e-3 T
// GPa; Fe hcp/liquid: T = 13.7 P + 2328 above 106.7 GPa, T = 12.8 P + 2424 below, the `line1` switch), and golden-layer
// start states of tests/primal/test_integrate_layer.cpp (cold Earth-like planet) for the full-layer hand points.
namespace {

constexpr int NA = 12;
using pt = std::array<double, NA>;

constexpr double U[NA] = {0x1p90, 0x1p28, 0x1p40, 0x1p10, 0x1p83, 1.0, 0x1p90, 0x1p92, 0x1p90, 0x1p28, 0x1p40, 0x1p10};

struct lcase {
    const char* name;
    int dir;
    int layer;
    int phase;
    double P_stop;
    double tol;
    aad::verify::range dom[8];   // cgs: m0, r, P, T, h0, rho0, m_end, Mtot
    std::vector<pt> v1;          // cgs, outputs 0
    std::vector<pt> v23;         // cgs, outputs 0
};

// A cgs point: (m0, r, P, T, h0, rho0, m_end, Mtot); output slots 0.
pt P8(double m0, double r, double P, double T, double h0, double rho0, double m_end, double Mtot) {
    return pt{m0, r, P, T, h0, rho0, m_end, Mtot, 0, 0, 0, 0};
}

std::vector<lcase> make_cases() {
    std::vector<lcase> cs;
    // Mantle inside-out, PPv -> Brg, tight: a controlled step crosses the boundary (dm > hmax), the backup loop halves
    // to hmax with restores and grid points, and the crossing step is cut at the boundary; some points first end a
    // backup in the old phase and cross on the next step. V1 hand point: the density start rho0 = -1. V2/V3 add a
    // start 5 GPa above the boundary.
    cs.push_back(lcase{"integrate_layer mantle PPv->Brg in", +1, 1, 6, 1e8, 1e-9,
                       {{1.99e27, 2.01e27}, {3.45e8, 3.55e8}, {1.32e12, 1.34e12}, {2400, 2600}, {1e25, 3e25}, {5.3, 5.5},
                        {2.09e27, 2.11e27}, {4.9e27, 5.1e27}},
                       {P8(2.0e27, 3.5e8, 1.33e12, 2500, 2e25, -1, 2.1e27, 5e27)},
                       {P8(2.0e27, 3.5e8, 1.345e12, 2400, 3e25, 5.4, 2.12e27, 5e27)}});
    // Mantle outside-in (m0, m_end are Mtot minus the enclosed mass), Brg -> PPv, tight.
    cs.push_back(lcase{"integrate_layer mantle Brg->PPv out", -1, 1, 5, 1e15, 1e-9,
                       {{2.89e27, 2.91e27}, {3.55e8, 3.65e8}, {1.27e12, 1.29e12}, {2400, 2600}, {1e25, 3e25}, {5.1, 5.3},
                        {2.99e27, 3.01e27}, {4.9e27, 5.1e27}},
                       {},
                       {P8(2.9e27, 3.6e8, 1.25e12, 2600, 1e25, 5.2, 3.05e27, 5e27)}});
    // Core inside-out, Fe hcp -> liquid, loose (hmax = 5.97e25): random points are one clipped final step
    // (m_end - m0 in [4.1e25, 5.7e25]) crossing above 106.7 GPa (line1 false, melting point 6-30 K above T0, Newton 2
    // iterations); the V1 hand point crosses at 100 GPa (line1 true, Newton 3 iterations). V2/V3: m_end - m0 = 1e26 > hmax
    // (backup loop) in both line1 arms, and a crossing after controlled steps. Tight core crossings are V2/V3 points of
    // the two tight core cases below: there the backup loop bisects the boundary down to hmax, a finite-difference step
    // moves the boundary by ~1e4 hmax, so the grid points before it move at every x +- h_i and the output jumps at
    // truncation level (observed 8e-6 against V1's 1e-6 at ode_tol = 1e-9; tighter tolerances meet the chord effect
    // above instead).
    cs.push_back(lcase{"integrate_layer core hcp->liquid in", +1, 0, 0, 1e5, 1e-2,
                       {{0.999e27, 1.001e27}, {2.38e8, 2.42e8}, {1.995e12, 2.005e12}, {5045, 5055}, {1e26, 2e26}, {11.8, 12.2},
                        {1.042e27, 1.056e27}, {5.9e27, 6.1e27}},
                       {P8(1.6e27, 3.0e8, 1.0e12, 3698, 1.5e26, 10.5, 1.655e27, 6e27)},
                       {P8(1.0e27, 2.4e8, 2.0e12, 5050, 2e26, 12.0, 1.1e27, 6e27),
                        P8(1.6e27, 3.0e8, 1.0e12, 3698, 2e26, 10.5, 1.7e27, 6e27),
                        P8(1.0e27, 2.4e8, 2.0e12, 5030, 2e25, 12.0, 1.1e27, 6e27)}});
    // Core outside-in, Fe liquid -> hcp, loose: one clipped final step (m_end - m0 in [4.1e25, 5.7e25]), T0 10-34 K
    // above the melting point. V2/V3: m_end - m0 = 1e26 > hmax (backup loop).
    cs.push_back(lcase{"integrate_layer core liquid->hcp out", -1, 0, 1, 1e15, 1e-2,
                       {{4.899e27, 4.901e27}, {2.48e8, 2.52e8}, {1.895e12, 1.905e12}, {4948, 4958}, {1e26, 2e26}, {11.4, 11.8},
                        {4.942e27, 4.956e27}, {5.9e27, 6.1e27}},
                       {},
                       {P8(4.9e27, 2.5e8, 1.9e12, 4960, 2e26, 11.6, 5.0e27, 6e27)}});
    // Core outside-in in the liquid, tight: random points stay >= 200 K above the melting point (no phase change);
    // V2/V3: the liquid -> hcp crossing at ode_tol = 1e-10 (backup loop, crossing step <= 6e17 g).
    cs.push_back(lcase{"integrate_layer core liquid out", -1, 0, 1, 1e15, 1e-10,
                       {{4.89e27, 4.91e27}, {2.48e8, 2.52e8}, {1.89e12, 1.91e12}, {5150, 5250}, {5e24, 1.5e25}, {11.2, 11.6},
                        {4.99e27, 5.01e27}, {5.9e27, 6.1e27}},
                       {},
                       {P8(4.9e27, 2.5e8, 1.9e12, 5000, 1e25, 11.6, 5.0e27, 6e27)}});
    // Mantle inside-out, PPv -> Brg at a loose tolerance (hmax = 5.97e25): random points are one clipped final step
    // (h0 > m_end - m0 in [2.5e25, 5.5e25]) that crosses, is cut at the boundary by chord + Newton (2 iterations) and
    // continued by a second clipped step. V2/V3: m_end - m0 = 1e26 > hmax (backup loop at a loose tolerance, Newton)
    // from a clipped and from a controlled first step, and a first unclipped step h0 = 5e25 that crosses (direct
    // crossing, then a controlled step).
    cs.push_back(lcase{"integrate_layer mantle PPv->Brg loose", +1, 1, 6, 1e8, 1e-2,
                       {{1.99e27, 2.01e27}, {3.45e8, 3.55e8}, {1.305e12, 1.312e12}, {2450, 2550}, {1e26, 2e26}, {5.3, 5.5},
                        {2.035e27, 2.045e27}, {4.9e27, 5.1e27}},
                       {P8(2.0e27, 3.5e8, 1.31e12, 2500, 1.5e26, -1, 2.045e27, 5e27)},
                       {P8(2.0e27, 3.5e8, 1.33e12, 2500, 2e26, 5.4, 2.1e27, 5e27),
                        P8(2.0e27, 3.5e8, 1.33e12, 2500, 2e25, 5.4, 2.1e27, 5e27),
                        P8(2.0e27, 3.5e8, 1.31e12, 2500, 5e25, 5.4, 2.1e27, 5e27)}});
    // Mantle inside-out within Brg, no phase change, tight: controlled steps and a final clipped step.
    cs.push_back(lcase{"integrate_layer mantle Brg in", +1, 1, 5, 1e5, 1e-9,
                       {{3.49e27, 3.51e27}, {4.95e8, 5.05e8}, {4.95e11, 5.05e11}, {1950, 2050}, {1e25, 3e25}, {4.4, 4.6},
                        {3.59e27, 3.61e27}, {5.9e27, 6.1e27}},
                       {},
                       {}});
    // Mantle inside-out, the pressure stop after the first step: P1 <= 4.967e11 < P_stop = 4.97e11 < P0 for every
    // random point, so the output is the state after one step of length h0 (differentiated).
    cs.push_back(lcase{"integrate_layer mantle P_stop", +1, 1, 5, 4.97e11, 1e-9,
                       {{3.49e27, 3.51e27}, {4.95e8, 5.05e8}, {4.99e11, 5.01e11}, {1950, 2050}, {1.5e25, 2.5e25}, {4.4, 4.6},
                        {3.9e27, 4.1e27}, {5.9e27, 6.1e27}},
                       {},
                       {}});
    // Mantle inside-out near the surface (Fo), tolerance and P_stop of the retry scenario. Random points: short windows
    // ending at m_end (P stays >= 4e10). V2/V3: h0 = 5e26 drives the stages to P < 0 (density NaN, badfunc), the step
    // is retried with h halved three times, and the layer ends at P_stop.
    cs.push_back(lcase{"integrate_layer mantle retry", +1, 1, 2, 5e9, 1e-10,
                       {{5.79e27, 5.81e27}, {6.15e8, 6.25e8}, {5.4e10, 5.6e10}, {1450, 1550}, {1e25, 2e25}, {3.25, 3.35},
                        {5.84e27, 5.86e27}, {5.97e27, 5.98e27}},
                       {},
                       {P8(5.8e27, 6.2e8, 3e10, 1500, 5e26, 3.3, 5.97e27, 5.9722e27)}});
    // Golden outside-in mantle (tests/primal, row 1 of the mantle block): the random points are windows of 4-6e25 g
    // from the surface (about 15 controlled steps); V2/V3 add the whole layer (112 steps, four backup loops of ~27
    // halvings, phase changes Fo -> Wds -> Rwd -> Brg -> PPv with restores, grid points, direct crossings and backups
    // ending in the old phase).
    cs.push_back(lcase{"integrate_layer mantle golden out", -1, 1, 2, 1e15, 1e-10,
                       {{0.0, 1e20}, {6.27e8, 6.29e8}, {1e5, 2e5}, {300, 310}, {3.5e16, 4.5e16}, {3.2, 3.25},
                        {4e25, 6e25}, {5.9e27, 6.0e27}},
                       {},
                       {P8(0, 627786569.47848773, 100000, 300, 38970676770223760, 3.2216970699172753, 4.0312350000000001e+27,
                           5.9722e+27)}});
    // Golden inside-out core (row 1 of the inside-out core block): the random points are windows from the central ball
    // to 1-2e24 g (about 390 controlled steps); V2/V3 add the whole core (506 steps) and the hot Fe hcp -> liquid
    // crossings at ode_tol = 1e-10 above 106.7 GPa (line1 false) and at 100 GPa (line1 true), each with a backup loop.
    cs.push_back(lcase{"integrate_layer core golden in", +1, 0, 0, 1e5, 1e-10,
                       {{0.95e14, 1.05e14}, {1.17e4, 1.18e4}, {4.37e12, 4.38e12}, {605, 612}, {2.4e13, 2.6e13}, {14.7, 14.9},
                        {1e24, 2e24}, {5.9e27, 6.0e27}},
                       {},
                       {P8(100000000000000, 11729.838251060526, 4376366458390.6777, 608.93215879066963, 25000000000000,
                           14.792286858998841, 1.1944400000000001e+27, 5.9722e+27),
                        P8(1.0e27, 2.4e8, 2.0e12, 5030, 1e25, 12.0, 1.1e27, 6e27),
                        P8(1.6e27, 3.0e8, 1.0e12, 3690, 1e25, 10.5, 1.7e27, 6e27)}});
    return cs;
}

aad::verify::io_spec<NA> make_spec(const lcase& c) {
    aad::verify::io_spec<NA> sp{c.name, {}, {}, {}, {}};
    for (int i = 0; i < NA; ++i) {
        sp.io[i] = (i >= 8);
        sp.domain[i] = (i >= 8) ? aad::verify::range{0, 1} : aad::verify::range{c.dom[i].lo / U[i], c.dom[i].hi / U[i]};
    }
    auto scale = [](pt p) { for (int i = 0; i < 8; ++i) p[i] /= U[i]; return p; };
    for (const auto& p : c.v1) sp.v1_points.push_back(scale(p));
    for (const auto& p : c.v23) sp.v23_points.push_back(scale(p));
    return sp;
}

// Forward on double / long double / dual: unscale the inputs, call, rescale the outputs.
auto forward_at(const lcase& c) {
    return [dir = c.dir, layer = c.layer, ph = c.phase, Ps = c.P_stop, tol = c.tol](
               auto& m0, auto& r, auto& P, auto& T, auto& h0, auto& rho0, auto& me, auto& Mt, auto& o0, auto& o1, auto& o2,
               auto& o3) {
        using S = std::remove_reference_t<decltype(m0)>;
        const S y0[3] = {S(U[1]) * r, S(U[2]) * P, S(U[3]) * T};
        S out[4];
        aad::scalar_t<S> ctl[4];
        integrate_layer(S(U[0]) * m0, y0, S(U[4]) * h0, S(U[5]) * rho0, S(U[6]) * me, S(U[7]) * Mt, S(Ps), S(tol), dir,
                        layer, ph, out, ctl);
        o0 = S(1.0 / U[8]) * out[0];
        o1 = S(1.0 / U[9]) * out[1];
        o2 = S(1.0 / U[10]) * out[2];
        o3 = S(1.0 / U[11]) * out[3];
    };
}

// Adjoint: the same unit changes on ad<double> (test code only): input values times U, output seeds times 1/U;
// input adjoints accumulate times U, output values reported times 1/U, output adjoints (0 on exit) copied back.
auto adjoint_at(const lcase& c) {
    return [dir = c.dir, layer = c.layer, ph = c.phase, Ps = c.P_stop, tol = c.tol](auto&... a) {
        aad::ad<double>* s[NA] = {&a...};
        aad::ad<double> m0(U[0] * s[0]->v), h0(U[4] * s[4]->v), rho0(U[5] * s[5]->v), me(U[6] * s[6]->v),
            Mt(U[7] * s[7]->v);
        aad::ad<double> y0[3], out[4];
        for (int i = 0; i < 3; ++i) y0[i].v = U[1 + i] * s[1 + i]->v;
        for (int k = 0; k < 4; ++k) out[k].a = s[8 + k]->a / U[8 + k];
        double ctl[4];
        integrate_layer_adj(m0, y0, h0, rho0, me, Mt, Ps, tol, dir, layer, ph, out, ctl);
        s[0]->a += U[0] * m0.a;
        for (int i = 0; i < 3; ++i) s[1 + i]->a += U[1 + i] * y0[i].a;
        s[4]->a += U[4] * h0.a;
        s[5]->a += U[5] * rho0.a;
        s[6]->a += U[6] * me.a;
        s[7]->a += U[7] * Mt.a;
        for (int k = 0; k < 4; ++k) {
            s[8 + k]->v = out[k].v / U[8 + k];
            s[8 + k]->a = out[k].a;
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
