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

// integrate_layer(m0, y0[3], h0, rho0, m_end, Mtot, P_stop, ode_tol, dir, layer, phase0, out[4], ctl[4]). Differentiated:
// m0, y0 = (r cm, P microbar, T K), h0, rho0 (g/cm^3), m_end, Mtot (g). P_stop, ode_tol, dir, layer and phase0 are R7 and
// fixed per case in the wrapper lambdas; ctl is the non-differentiated output (DESIGN §4, R7), not checked. Flat `_io`
// argument list: 0 m0, 1-3 y0, 4 h0, 5 rho0, 6 m_end, 7 Mtot (pure inputs), 8-11 out = (m, r, P, T) (output slots, io
// mask true; written once, never read: pre-state ignored, domain [0, 1] arbitrary, adjoint 0 on exit).
// Units: every argument and output is expressed in a power-of-two unit U (exact rescaling) so that all are O(1) and V1's
// floor max(1, |fd|, |f|/D_i) is the elasticity scale: masses 2^90 g (Mtot 2^92), h0 2^80, r 2^28, P 2^40, T 2^10, rho 2^3.
// Paths. The derivative is taken at the executed step sequence (the step control runs on values), which agrees with a
// finite difference of the whole integration to the level of the tolerance (forward documentation), so every case runs at
// ode_tol = 1e-10 and V1 compares against the long-double integration (its own step sequence). Discrete changes between
// x +- h_i (number of steps, rejections, halvings, whether the phase-boundary step is cut right after the halving or one
// adaptive step later) move the result by the order of the tolerance, below V1's resolution (DESIGN §9 count flips).
// V1 cases (random points and hand points): mantle and core layers without a phase change (dir +1 and -1); a mantle
// PPv -> Brg crossing inside-out (q = 6 arm) and a double Fo -> Wds -> Rwd crossing outside-in (q = 3, 4; halving loop,
// boundary cut by the chord, both "cut after the halving" and "cut one step later" occur among the points); Brg -> Rwd
// inside-out and Rwd -> Brg outside-in (q = 5, the only boundary with cTT != 0); a start phase that does not match the
// state (phase0 = Brg in the PPv field): the halving loop restores every fixed step and the final step is not bracketed,
// so the switch stays at its end. Every domain keeps each boundary >= 5e24 g inside [m0, m_end] (the Brg cases: >= 3e25 g
// at all their points), the stop pressure out of reach and the start phase fixed.
// V2/V3-only cases, excluded from V1 for a stated reason each: (a) core hcp <-> liquid crossings (layer 0): at ~270 GPa in
// both directions (grid-point P > 106.7 GPa, line1 false) and at ~38 GPa liquid -> hcp inside-out (line1 true): the chord
// s = g0/(g0 - g1) divides by a difference of order (dg/dm)·hc <= (dg/dm)·M_earth·ode_tol computed from terms of order
// T ~ 3000-6000 K, so the forward's own tangent carries a relative error ~ eps·T/|g0 - g1| (observed 1e-6 at 1e-10, 2e-4
// at 1e-12 in the boundary-motion term, which dominates dr/dT) — the forward's conditioning, identical in f<dual> and the
// adjoint; (b) stops at P_stop (inside-out near the surface with 20+ halvings of steps whose stages reach P < 0, and
// outside-in in the core): where the stop falls depends on the step grid, so the output is not differentiable there;
// (c) ode_tol = 1e-6 crossings, where the step fraction needs Newton iterations after the chord (at 1e-10 the chord is
// already converged: nN = 0; here nN = 1 at 17 of the 18 points, checked by instrumenting a scratch copy), and where the
// whole integration agrees with finite differences only to ~1e-3; (d) the Newton clamp s = min(max(., 0), 1) active: a
// Newton iterate leaves [0, 1] only when the chord lands past the maximum of the old phase's g along the step (g concave,
// the trajectory grazing the boundary). After the halving loop that cannot happen: the step [G, G + h] ends with the last
// liquid point at G + 2h, so the new phase covers [G + h, G + 2h] and g still rises at the step end. So the case makes the
// first adaptive step (h0 <= hmax, no halving) the crossing step, at ode_tol = 1e-3 (hmax = 6e24 g), where the hcp adiabat
// (slope ~12.8 K/GPa near 73 GPa) grazes the melting line; its points clamp at 0 (max active, then converged, nN = 4) or
// at 1 (min active in every iteration, nN = nb_max = 8), both hand points and 9 of its 10 points (instrumented). V1 is
// meaningless there (tolerance 1e-3, and the boundary position is ill-conditioned at a graze).
// Not reachable with finite outputs, so not tested: failure exits (outputs NaN: no phase, step below hmax/10, a
// right-hand side still not finite at the smallest retry), and inside the halving loop a fixed step rejected by the
// control or with a non-finite right-hand side (the halved steps are shorter than an accepted one).
namespace {

constexpr int NA = 12;
using pt = std::array<double, NA>;

constexpr double U[NA] = {0x1p90, 0x1p28, 0x1p40, 0x1p10, 0x1p80, 0x1p3, 0x1p90, 0x1p92, 0x1p90, 0x1p28, 0x1p40, 0x1p10};

struct lcase {
    const char* name;
    bool with_v1;    // V1 applies (see the header); V2/V3 always run
    int dir;
    int layer;
    int phase0;
    double P_stop;
    double ode_tol;
    aad::verify::range m0, r, P, T, h0, rho, m_end, Mtot;
    std::vector<pt> v1;    // cgs, outputs 0
    std::vector<pt> v23;   // cgs, outputs 0
};

// A cgs point: (m0, r, P, T, h0, rho0, m_end, Mtot); output slots 0.
pt P8(double m0, double r, double P, double T, double h0, double rho0, double m_end, double Mtot) {
    return pt{m0, r, P, T, h0, rho0, m_end, Mtot, 0, 0, 0, 0};
}

std::vector<lcase> make_cases() {
    std::vector<lcase> cs;
    // mantle PPv inside-out, no phase change (MAGRATHEA's inside-out mantle layer near the fitting mass)
    cs.push_back(lcase{"integrate_layer mantle PPv in", true, +1, 1, 6, 1e5, 1e-10,
                       {1.12e27, 1.13e27}, {2.74e8, 2.78e8}, {1.58e12, 1.62e12}, {440.0, 480.0}, {1e23, 1.5e23},
                       {5.6, 5.9}, {1.14e27, 1.15e27}, {5.5e27, 5.7e27},
                       {P8(1.1227736e27, 2.7564200075224197e8, 1.5978902422637283e12, 457.25394462927494,
                           1.2310070383013952e23, 5.7601749411686614, 1.1238963736e27, 5.613868e27)},
                       {}});
    // core hcp outside-in, no phase change (MAGRATHEA's outside-in core layer, shortened)
    cs.push_back(lcase{"integrate_layer core hcp out", true, -1, 0, 0, 1e15, 1e-10,
                       {4.0e27, 4.05e27}, {3.2e8, 3.35e8}, {1.50e12, 1.55e12}, {440.0, 470.0}, {1.2e23, 1.6e23},
                       {11.7, 12.0}, {4.1e27, 4.15e27}, {5.9e27, 6.05e27},
                       {P8(4.031235e27, 3.2851270008320326e8, 1.5285032360048301e12, 453.83399337307327,
                           1.3742999250651413e23, 11.854083614096316, 4.1e27, 5.9722e27)},
                       {}});
    // core hcp inside-out, no phase change (hot inner core, far below the melting curve)
    cs.push_back(lcase{"integrate_layer core hcp in", true, +1, 0, 0, 1e5, 1e-10,
                       {0.95e26, 1.05e26}, {1.45e8, 1.55e8}, {2.68e12, 2.72e12}, {5000.0, 5500.0}, {8e23, 1.2e24},
                       {12.5, 13.5}, {1.25e26, 1.3e26}, {5.9e27, 6.05e27},
                       {P8(1e26, 1.5e8, 2.7e12, 5200.0, 1e24, 13.0, 1.28e26, 5.97e27)},
                       {}});
    // mantle PPv -> Brg inside-out: halving loop, boundary cut by the chord
    cs.push_back(lcase{"integrate_layer mantle PPv-Brg in", true, +1, 1, 6, 1e5, 1e-10,
                       {1.195e27, 1.205e27}, {2.78e8, 2.82e8}, {1.175e12, 1.185e12}, {450.0, 470.0}, {5e23, 2e24},
                       {5.5, 5.9}, {1.24e27, 1.245e27}, {5.5e27, 5.7e27},
                       {P8(1.2e27, 2.8e8, 1.18e12, 460.0, 1e24, 5.7, 1.24e27, 5.6e27),
                        P8(1.2e27, 2.8e8, 1.18e12, 461.11, 1e24, 5.7, 1.24e27, 5.6e27)},
                       {}});
    // mantle Fo -> Wds -> Rwd outside-in: two phase changes, each with its halving loop
    cs.push_back(lcase{"integrate_layer mantle Fo-Wds-Rwd out", true, -1, 1, 2, 1e15, 1e-10,
                       {3.95e26, 4.05e26}, {5.95e8, 6.05e8}, {0.99e11, 1.01e11}, {430.0, 470.0}, {5e23, 2e24},
                       {3.3, 3.7}, {4.85e26, 4.9e26}, {5.9e27, 6.05e27},
                       {P8(4e26, 6.0e8, 1.0e11, 450.0, 1e24, 3.5, 4.8e26, 5.97e27)},
                       {}});
    // mantle Brg -> Rwd inside-out and Rwd -> Brg outside-in: the Brg boundary P = 24.3 - 2.12e-4 T - 3.49e-7 T^2 GPa
    // (the only boundary with a T^2 term), about 24.13 GPa at 450 K; halving loop, boundary cut by the chord
    cs.push_back(lcase{"integrate_layer mantle Brg-Rwd in", true, +1, 1, 5, 1e5, 1e-10,
                       {4.895e27, 4.905e27}, {5.73e8, 5.77e8}, {2.48e11, 2.52e11}, {440.0, 460.0}, {5e23, 2e24},
                       {4.1, 4.3}, {4.975e27, 4.985e27}, {5.9e27, 6.05e27},
                       {P8(4.9e27, 5.75e8, 2.5e11, 450.0, 1e24, 4.2, 4.98e27, 5.97e27)},
                       {}});
    cs.push_back(lcase{"integrate_layer mantle Rwd-Brg out", true, -1, 1, 4, 1e15, 1e-10,
                       {0.995e27, 1.005e27}, {5.73e8, 5.77e8}, {2.28e11, 2.32e11}, {440.0, 460.0}, {5e23, 2e24},
                       {4.0, 4.2}, {1.095e27, 1.105e27}, {5.9e27, 6.05e27},
                       {P8(1.0e27, 5.75e8, 2.3e11, 450.0, 1e24, 4.1, 1.1e27, 5.97e27)},
                       {}});
    // start phase not matching the state (Brg given, PPv field): every fixed step of the halving loop restores, and the
    // last one is not bracketed by the Brg/PPv boundary, so the switch to PPv stays at the end of that step
    cs.push_back(lcase{"integrate_layer mantle phase0 mismatch in", true, +1, 1, 5, 1e5, 1e-10,
                       {1.12e27, 1.13e27}, {2.74e8, 2.78e8}, {1.58e12, 1.62e12}, {440.0, 480.0}, {1e23, 1.5e23},
                       {5.6, 5.9}, {1.14e27, 1.15e27}, {5.5e27, 5.7e27},
                       {P8(1.1227736e27, 2.7564200075224197e8, 1.5978902422637283e12, 457.25394462927494,
                           1.2310070383013952e23, 5.7601749411686614, 1.1238963736e27, 5.613868e27)},
                       {}});
    // (a) core hcp -> liquid inside-out and liquid -> hcp outside-in (V2/V3 only: chord conditioning, see header)
    cs.push_back(lcase{"integrate_layer core hcp-liquid in", false, +1, 0, 0, 1e5, 1e-10,
                       {0.98e26, 1.02e26}, {1.48e8, 1.52e8}, {2.695e12, 2.705e12}, {5985.0, 6010.0}, {8e23, 1.2e24},
                       {12.5, 13.5}, {1.8e26, 1.85e26}, {5.9e27, 6.05e27},
                       {},
                       {P8(1e26, 1.5e8, 2.7e12, 6000.0, 1e24, 13.0, 1.6e26, 5.97e27)}});
    cs.push_back(lcase{"integrate_layer core liquid-hcp out", false, -1, 0, 1, 1e15, 1e-10,
                       {5.79e27, 5.81e27}, {1.48e8, 1.52e8}, {2.655e12, 2.665e12}, {5995.0, 6010.0}, {8e23, 1.2e24},
                       {12.5, 13.5}, {5.86e27, 5.87e27}, {5.97e27, 6.0e27},
                       {},
                       {P8(5.8e27, 1.5e8, 2.66e12, 6000.0, 1e24, 13.0, 5.84e27, 5.97e27)}});
    // (a) low-pressure core liquid -> hcp inside-out (about 38 GPa, below 106.7 GPa: the 12.8 P + 2424 line binds, line1)
    cs.push_back(lcase{"integrate_layer core liquid-hcp lowP in", false, +1, 0, 1, 1e5, 1e-10,
                       {0.98e26, 1.02e26}, {1.30e8, 1.32e8}, {3.98e11, 4.02e11}, {2942.0, 2948.0}, {8e23, 1.2e24},
                       {10.3, 10.7}, {1.45e26, 1.5e26}, {5.9e27, 6.05e27},
                       {},
                       {P8(1e26, 1.31e8, 4e11, 2945.0, 1e24, 10.5, 1.5e26, 5.97e27)}});
    // (b) stop at P_stop: inside-out near the surface (steps whose stages reach P < 0 are retried with half the step)
    // and outside-in in the core (stop pressure 1.54e12 reached on the way)
    cs.push_back(lcase{"integrate_layer mantle surface retry in", false, +1, 1, 2, 1e5, 1e-10,
                       {5.88e27, 5.92e27}, {6.25e8, 6.35e8}, {0.8e9, 1.2e9}, {290.0, 310.0}, {5e24, 2e25},
                       {3.2, 3.4}, {5.96e27, 5.98e27}, {5.98e27, 6.0e27},
                       {},
                       {P8(5.9e27, 6.3e8, 1e9, 300.0, 1e25, 3.3, 5.97e27, 5.97e27)}});
    cs.push_back(lcase{"integrate_layer core hcp stop out", false, -1, 0, 0, 1.54e12, 1e-10,
                       {4.0e27, 4.05e27}, {3.2e8, 3.35e8}, {1.50e12, 1.53e12}, {440.0, 470.0}, {1.2e23, 1.6e23},
                       {11.7, 12.0}, {4.1e27, 4.15e27}, {5.9e27, 6.05e27},
                       {},
                       {P8(4.031235e27, 3.2851270008320326e8, 1.5285032360048301e12, 453.83399337307327,
                           1.3742999250651413e23, 11.854083614096316, 4.1e27, 5.9722e27)}});
    // (c) ode_tol = 1e-6: Newton iterations on the step fraction after the chord, both directions
    cs.push_back(lcase{"integrate_layer mantle PPv-Brg newton in", false, +1, 1, 6, 1e5, 1e-6,
                       {1.195e27, 1.205e27}, {2.78e8, 2.82e8}, {1.175e12, 1.185e12}, {450.0, 470.0}, {5e23, 2e24},
                       {5.5, 5.9}, {1.24e27, 1.245e27}, {5.5e27, 5.7e27},
                       {},
                       {P8(1.2e27, 2.8e8, 1.18e12, 460.0, 1e24, 5.7, 1.24e27, 5.6e27)}});
    cs.push_back(lcase{"integrate_layer mantle Fo-Wds newton out", false, -1, 1, 2, 1e15, 1e-6,
                       {3.95e26, 4.05e26}, {5.95e8, 6.05e8}, {0.99e11, 1.01e11}, {430.0, 470.0}, {5e23, 2e24},
                       {3.3, 3.7}, {4.4e26, 4.45e26}, {5.9e27, 6.05e27},
                       {},
                       {P8(4e26, 6.0e8, 1.0e11, 450.0, 1e24, 3.5, 4.4e26, 5.97e27)}});
    // (d) active Newton clamp: the first step (h0 <= hmax at ode_tol = 1e-3, no halving) is the crossing step, and the hcp
    // adiabat grazes the melting line inside it (near 73 GPa its slope passes 12.8 K/GPa); T0 sets which side of g's
    // maximum the chord lands on: 3360.9575 -> first iterate < 0, clamped to 0 (max active), then converged (nN = 4);
    // 3360.9550 -> every iterate > 1, clamped to 1 (min active), loop runs to its cap (nN = nb_max = 8)
    cs.push_back(lcase{"integrate_layer core graze clamp in", false, +1, 0, 0, 1e5, 1e-3,
                       {1.2499e26, 1.2501e26}, {1.4099e8, 1.4101e8}, {7.31999e11, 7.32001e11}, {3360.9545, 3360.9585},
                       {4.99e24, 5.01e24}, {10.4, 10.6}, {1.34e26, 1.36e26}, {5.96e27, 5.98e27},
                       {},
                       {P8(1.25e26, 1.41e8, 7.32e11, 3360.9575, 5e24, 10.5, 1.35e26, 5.97e27),
                        P8(1.25e26, 1.41e8, 7.32e11, 3360.9550, 5e24, 10.5, 1.35e26, 5.97e27)}});
    return cs;
}

aad::verify::io_spec<NA> make_spec(const lcase& c) {
    const aad::verify::range cgs[NA] = {c.m0, c.r, c.P, c.T, c.h0, c.rho, c.m_end, c.Mtot, {0, 1}, {0, 1}, {0, 1}, {0, 1}};
    aad::verify::io_spec<NA> sp{c.name, {}, {}, {}, {}};
    for (int i = 0; i < NA; ++i) {
        sp.io[i] = (i >= 8);
        sp.domain[i] = (i >= 8) ? cgs[i] : aad::verify::range{cgs[i].lo / U[i], cgs[i].hi / U[i]};
    }
    auto scale = [](pt p) { for (int i = 0; i < 8; ++i) p[i] /= U[i]; return p; };
    for (const auto& p : c.v1) sp.v1_points.push_back(scale(p));
    for (const auto& p : c.v23) sp.v23_points.push_back(scale(p));
    return sp;
}

// Forward on double / long double / dual: unscale the inputs, call, rescale the outputs.
auto forward_at(const lcase& c) {
    return [dir = c.dir, layer = c.layer, ph = c.phase0, Pst = c.P_stop, tol = c.ode_tol](
               auto& m0, auto& r, auto& P, auto& T, auto& h0, auto& rho, auto& m_end, auto& Mtot, auto& om, auto& orr,
               auto& oP, auto& oT) {
        using S = std::remove_reference_t<decltype(m0)>;
        const S y0[3] = {S(U[1]) * r, S(U[2]) * P, S(U[3]) * T};
        S out[4];
        aad::scalar_t<S> ctl[4];
        integrate_layer(S(U[0]) * m0, y0, S(U[4]) * h0, S(U[5]) * rho, S(U[6]) * m_end, S(U[7]) * Mtot, S(Pst), S(tol), dir,
                        layer, ph, out, ctl);
        om = S(1.0 / U[8]) * out[0];
        orr = S(1.0 / U[9]) * out[1];
        oP = S(1.0 / U[10]) * out[2];
        oT = S(1.0 / U[11]) * out[3];
    };
}

// Adjoint: the same unit changes on ad<double> (test code only): input values times U, output seeds times 1/U;
// input adjoints accumulate times U, output values reported times 1/U, output adjoints (0 on exit) copied back.
auto adjoint_at(const lcase& c) {
    return [dir = c.dir, layer = c.layer, ph = c.phase0, Pst = c.P_stop, tol = c.ode_tol](auto&... a) {
        aad::ad<double>* s[NA] = {&a...};
        aad::ad<double> m0(U[0] * s[0]->v), h0(U[4] * s[4]->v), rho(U[5] * s[5]->v), m_end(U[6] * s[6]->v),
            Mtot(U[7] * s[7]->v);
        aad::ad<double> y0[3], out[4];
        for (int i = 0; i < 3; ++i) y0[i].v = U[1 + i] * s[1 + i]->v;
        for (int i = 0; i < 4; ++i) out[i].a = s[8 + i]->a / U[8 + i];
        double ctl[4];
        integrate_layer_adj(m0, y0, h0, rho, m_end, Mtot, Pst, tol, dir, layer, ph, out, ctl);
        s[0]->a += U[0] * m0.a;
        s[4]->a += U[4] * h0.a;
        s[5]->a += U[5] * rho.a;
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
        if (c.with_v1) ::aad::verify::v1_io(make_spec(c), forward_at(c), adjoint_at(c));
}
TEST_CASE("V2 dot-product: integrate_layer") {
    for (const auto& c : make_cases()) ::aad::verify::v2_io(make_spec(c), forward_at(c), adjoint_at(c));
}
TEST_CASE("V3 contract: integrate_layer") {
    for (const auto& c : make_cases()) ::aad::verify::v3_io(make_spec(c), forward_at(c), adjoint_at(c));
}
