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

// integrate_layer(m0, y0[3], h0, rho0, m_end, Mtot, P_stop, ode_tol, dir, layer, phase0, out[4], ctl[4]).
// Differentiated: m0, y0 = (r cm, P microbar, T K), h0, rho0 (g/cm^3), m_end, Mtot (g). P_stop, ode_tol, dir, layer and
// phase0 are R7 and fixed per case in the wrapper lambdas; ctl is the non-differentiated output (DESIGN §4, R7), not
// checked. Flat `_io` argument list: 0 m0, 1-3 y0, 4 h0, 5 rho0, 6 m_end, 7 Mtot (pure inputs), 8-11 out = (m, r, P, T)
// (output slots, io mask true; written once, never read: pre-state ignored, domain [0, 1] arbitrary, adjoint 0 on exit).
// Units: every argument and output in a power-of-two unit U (exact rescaling, test_evolve_step.cpp precedent):
// masses 2^90 (Mtot 2^92), h0 2^80, r 2^28, P 2^40, T 2^10, rho 1.
// V1 and the step control. The forward's derivative is taken at the executed step sequence (step lengths after the first
// are constants, the halvings and grid decisions run on values), so V1 compares with a difference quotient that also
// sees the control's response to the state, of the order of ode_tol (DESIGN §9: count flips below V1's resolution).
// Random points end at m_end (P_stop never reached); ode_tol = 1e-10 without and 1e-11 with a phase change measured
// V1 at <= 7e-8 (1e-10 with a phase change: 4e-7). The cases "Newton", "direct" and "loose" run at a loose tolerance
// (hmax = ME * ode_tol large) and their random points are one clipped step (m_end - m0 < h0: no control response).
// Phase changes. The mantle cases cross PPv -> Brg (q = 6 arm, at ~130 GPa) and Brg -> Rwd -> Wds (-> Fo at some
// points: q = 5, 4, 3 arms) inside-out and Rwd -> Brg outside-in at every random point (do-loop halvings, restores,
// grid points, crossing step, chord, switch on the boundary) and are checked by V1. The core melting line is crossed
// at the V2/V3 points only (hcp -> liquid
// inside-out at ~140 GPa, line1 false, and ~96 GPa, line1 true; liquid -> hcp outside-in): there the adiabat nearly
// parallels the melting line, the switch position is strongly amplified, and the executed-sequence derivative agreed
// with the difference quotient only to ~1.3e-6 at every tolerance tried (1e-10: 1.3e-6; 1e-11: 4.5e-6; 1e-12: 1e-4,
// the chord's (g0 - g1) over a crossing step hc <= hmax losing digits to rounding as ode_tol shrinks) while V2 held at
// 5e-15, so the core random domains stay inside one phase. Further V2/V3 points: a first step that drives P < 0
// ("Fo": non-finite right-hand side, halved and retried three times, loop ends at P <= P_stop); a crossing with the
// Newton iterations running ("Newton": hmax = 6e23 g, do-loop, 1 iteration per crossing; "direct": hmax above every
// step, crossing without the do-loop, 2 iterations); "Fe liquid loose out" (ode_tol 5e-2): a liquid -> hcp crossing
// whose ends do not bracket the boundary (the switch stays at the end of the step): its grid point (104.6 GPa) lies
// below the melting lines' intersection at 106.67 GPa, where line1 binds (g0 = +42 K), the step ends in hcp at
// 114.6 GPa, where line2 binds, and line1 still reads g1 = +6.6 K; and a crossing near 200 GPa (do-loop, hmax =
// 3e26 g) whose Newton fraction is clamped at 1; "Fe hcp loose in" (ode_tol 5e-2): an hcp -> liquid crossing whose
// Newton fraction is clamped at 0 (the min/max kink of partials.md: V2/V3 only).
// Not reached, and why:
// - a do-loop fixed step rejected by the control: the do-loop restarts from the grid point the accepted adaptive step
//   (length dm, control ratio rmax <= 1.1) started from and halves h at every pass, so each fixed step lies inside
//   that step's interval with length <= dm/2; RKF45's error estimate scales as h^5, so a fixed step has rmax of about
//   1.1/32 or less and rkf45_hnew never shrinks it. A search over ~2e4 inputs (core and mantle, both directions,
//   ode_tol 1e-11 to 5e-2, h0 up to 1e27 g) found no fixed step with rmax above 0.12.
// - a do-loop fixed step with a non-finite right-hand side or result: it is non-finite only where eos_density fails
//   (P < 0 or > 1e16 microbar, no convergence from the previous density), and the fixed steps evaluate the old phase
//   at stage points inside the accepted step's interval, whose own stages (same phase, longer extrapolations) were
//   finite; the same search reached neither arm. The same holds for the crossing step's start (xfin false): the old
//   phase's right-hand side at that grid point was finite in the step that crossed.
// - the do-loop's unhalved-step arm and its too-small-step failure: h > hmax at every pass entry (dm > hmax on entry,
//   the loop continues only while h > hmax), so h is always halved and h / 2 > hmax / 10.
// - the failure exits: their NaN outputs cannot be compared by V1-V3.
namespace {

constexpr int NA = 12;
using pt = std::array<double, NA>;

constexpr double U[NA] = {0x1p90, 0x1p28, 0x1p40, 0x1p10, 0x1p80, 1.0, 0x1p90, 0x1p92,
                          0x1p90, 0x1p28, 0x1p40, 0x1p10};

struct lcase {
    const char* name;
    int dir;
    int layer;
    int phase0;
    double P_stop;
    double ode_tol;
    aad::verify::range m0, r, P, T, h0, rho0, m_end, Mtot;
    std::vector<pt> v1;    // cgs, outputs 0
    std::vector<pt> v23;   // cgs, outputs 0
};

// A cgs point: (m0, r, P, T, h0, rho0, m_end, Mtot); output slots 0.
pt P8(double m0, double r, double P, double T, double h0, double rho0, double m_end, double Mtot) {
    return pt{m0, r, P, T, h0, rho0, m_end, Mtot, 0, 0, 0, 0};
}

std::vector<lcase> make_cases() {
    std::vector<lcase> cs;
    // no phase change, inside-out (mantle) and outside-in (core)
    cs.push_back(lcase{"integrate_layer 5 Brg in", +1, 1, 5, 0.0, 1e-10, {1.9e27, 2.0e27}, {3.4e8, 3.6e8},
                       {6e11, 7e11}, {2000.0, 2400.0}, {5e23, 1e24}, {4.0, 5.0}, {2.2e27, 2.3e27}, {5.5e27, 6.5e27},
                       {},
                       {}});
    cs.push_back(lcase{"integrate_layer 0 Fe hcp out", -1, 0, 0, 1e15, 1e-10, {4.9e27, 5.0e27}, {2.6e8, 2.8e8},
                       {2.0e12, 2.5e12}, {4000.0, 4500.0}, {5e23, 1e24}, {11.0, 13.0}, {5.2e27, 5.3e27},
                       {5.9e27, 6.1e27},
                       {},
                       {}});
    // phase boundaries crossed at every random point: Brg -> Rwd (q = 5) -> Wds (q = 4) [-> Fo (q = 3, else arm)]
    // inside-out, Rwd -> Brg outside-in; do-loop, crossing step, chord, switch on the boundary
    // Si PPv -> Brg inside-out (q = 6: P = 112.5 + 7e-3 T GPa, ~130 GPa at 2500 K) at every random point
    cs.push_back(lcase{"integrate_layer 6 PPv to Brg in", +1, 1, 6, 0.0, 1e-11, {1.98e27, 2.02e27}, {3.4e8, 3.6e8},
                       {1.31e12, 1.33e12}, {2450.0, 2550.0}, {5e23, 1e24}, {5.3, 5.7}, {2.08e27, 2.12e27},
                       {5.9e27, 6.1e27},
                       {},
                       {P8(2.0e27, 3.5e8, 1.32e12, 2500.0, 7e23, 5.5, 2.1e27, 6e27)}});
    cs.push_back(lcase{"integrate_layer 5 Brg to Rwd to Wds in", +1, 1, 5, 0.0, 1e-11, {4.9e27, 5.0e27}, {5.4e8, 5.6e8},
                       {2.55e11, 2.65e11}, {1900.0, 2000.0}, {5e23, 1e24}, {4.0, 5.0}, {5.3e27, 5.35e27},
                       {5.9e27, 6.1e27},
                       {},
                       {}});
    cs.push_back(lcase{"integrate_layer 4 Rwd to Brg out", -1, 1, 4, 1e15, 1e-11, {0.95e27, 1.05e27}, {5.4e8, 5.6e8},
                       {2.13e11, 2.2e11}, {1950.0, 2050.0}, {5e23, 1e24}, {3.5, 4.0}, {1.2e27, 1.25e27},
                       {5.9e27, 6.1e27},
                       {},
                       {}});
    // core: random points stay in their phase; V2/V3 points cross the melting line (layer 0 coefficients),
    // hcp -> liquid inside-out at ~140 GPa (line1 false) and ~95 GPa (line1 true), liquid -> hcp outside-in
    cs.push_back(lcase{"integrate_layer 0 Fe hcp in", +1, 0, 0, 0.0, 1e-10, {1.0e27, 1.01e27}, {2.4e8, 2.6e8},
                       {1.55e12, 1.58e12}, {4355.0, 4385.0}, {5e23, 1e24}, {11.0, 13.0}, {1.03e27, 1.04e27},
                       {5.9e27, 6.1e27},
                       {},
                       {P8(1.02e27, 2.5e8, 1.565e12, 4365.0, 7e23, 12.0, 1.35e27, 6e27),
                        P8(1.5e27, 3.0e8, 1.05e12, 3750.0, 7e23, 11.0, 1.66e27, 6e27)}});
    cs.push_back(lcase{"integrate_layer 1 Fe liquid out", -1, 0, 1, 1e15, 1e-10, {4.9e27, 4.91e27}, {2.9e8, 3.0e8},
                       {1.1e12, 1.15e12}, {4000.0, 4050.0}, {5e23, 1e24}, {10.0, 12.0}, {4.93e27, 4.94e27},
                       {5.9e27, 6.1e27},
                       {},
                       {P8(4.92e27, 2.95e8, 1.136e12, 4029.0, 7e23, 11.0, 5.35e27, 6e27)}});
    // near the surface: random points reach m_end; the V2/V3 point starts with a step that drives P < 0 (non-finite
    // right-hand side): halved and retried (badfunc path), and the loop stops at P <= P_stop
    cs.push_back(lcase{"integrate_layer 2 Fo in", +1, 1, 2, 5e9, 1e-10, {5.7e27, 5.75e27}, {6.0e8, 6.2e8},
                       {4e10, 5e10}, {1500.0, 1600.0}, {5e23, 1e24}, {3.2, 3.4}, {5.78e27, 5.8e27}, {5.97e27, 6.0e27},
                       {},
                       {P8(5.7e27, 6.1e8, 3e10, 1550.0, 5e26, 3.3, 5.97e27, 6.0e27)}});
    // loose tolerance, hmax = ME * 1e-4: random points are one clipped step (m_end - m0 < h0, no control response);
    // the V2/V3 point crosses Brg -> Rwd with a crossing step long enough for the Newton iterations to run
    cs.push_back(lcase{"integrate_layer 5 Brg Newton in", +1, 1, 5, 0.0, 1e-4, {4.995e27, 5.0e27}, {5.4e8, 5.6e8},
                       {2.5e11, 2.6e11}, {1900.0, 2000.0}, {1e25, 2e25}, {4.0, 5.0}, {5.001e27, 5.002e27},
                       {5.9e27, 6.1e27},
                       {},
                       {P8(4.95e27, 5.5e8, 2.55e11, 1950.0, 1e25, 4.5, 5.3e27, 6e27)}});
    // hmax = ME * 5e-2 above every step: the V2/V3 point crosses without the do-loop (dm <= hmax), the crossing step
    // being the full adaptive step; random points as in the case above
    cs.push_back(lcase{"integrate_layer 5 Brg direct in", +1, 1, 5, 0.0, 5e-2, {4.995e27, 5.0e27}, {5.4e8, 5.6e8},
                       {2.5e11, 2.6e11}, {1900.0, 2000.0}, {1e25, 2e25}, {4.0, 5.0}, {5.001e27, 5.002e27},
                       {5.9e27, 6.1e27},
                       {},
                       {P8(4.95e27, 5.5e8, 2.55e11, 1950.0, 1e25, 4.5, 5.3e27, 6e27)}});
    // core at ode_tol = 5e-2 (hmax = 3e26 g): random points one clipped step in their phase; V2/V3 points: a liquid ->
    // hcp crossing step whose ends do not bracket line1 (grid point below, step end above 106.67 GPa), a liquid -> hcp
    // crossing near 200 GPa with the Newton fraction clamped at 1, an hcp -> liquid crossing with it clamped at 0
    cs.push_back(lcase{"integrate_layer 1 Fe liquid loose out", -1, 0, 1, 1e15, 5e-2, {4.9e27, 4.91e27}, {2.9e8, 3.0e8},
                       {1.1e12, 1.15e12}, {4000.0, 4050.0}, {5e25, 1e26}, {10.0, 12.0}, {4.93e27, 4.94e27},
                       {5.9e27, 6.1e27},
                       {},
                       {P8(4.4312878e27, 2.8512049e8, 1.0457162e12, 3804.3089, 7.3016001e25, 11.288446, 5.5721703e27,
                           6.0995645e27),
                        P8(4.69e27, 2.59e8, 3.52e11, 4200.0, 6.56e25, 10.8, 5.4e27, 5.95e27)}});
    cs.push_back(lcase{"integrate_layer 0 Fe hcp loose in", +1, 0, 0, 0.0, 5e-2, {1.0e27, 1.01e27}, {2.4e8, 2.6e8},
                       {1.55e12, 1.58e12}, {4355.0, 4385.0}, {5e25, 1e26}, {11.0, 13.0}, {1.03e27, 1.04e27},
                       {5.9e27, 6.1e27},
                       {},
                       {P8(1.1455e27, 2.3617e8, 9.7303e11, 3647.8, 8.19e25, 12.48, 1.3088e27, 6.013e27)}});
    return cs;
}

aad::verify::io_spec<NA> make_spec(const lcase& c) {
    const aad::verify::range cgs[NA] = {c.m0, c.r, c.P, c.T, c.h0, c.rho0, c.m_end, c.Mtot,
                                        {0, 1}, {0, 1}, {0, 1}, {0, 1}};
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

auto forward_at(const lcase& c) {
    return [dir = c.dir, layer = c.layer, ph = c.phase0, Ps = c.P_stop, tol = c.ode_tol](
               auto& m0, auto& r, auto& P, auto& T, auto& h0, auto& rho0, auto& m_end, auto& Mtot, auto& om,
               auto& orr, auto& oP, auto& oT) {
        using S = std::remove_reference_t<decltype(m0)>;
        const S y0[3] = {S(U[1]) * r, S(U[2]) * P, S(U[3]) * T};
        S o[4];
        aad::scalar_t<S> ctl[4];
        integrate_layer(S(U[0]) * m0, y0, S(U[4]) * h0, S(U[5]) * rho0, S(U[6]) * m_end, S(U[7]) * Mtot, S(Ps),
                        S(tol), dir, layer, ph, o, ctl);
        om = S(1.0 / U[8]) * o[0];
        orr = S(1.0 / U[9]) * o[1];
        oP = S(1.0 / U[10]) * o[2];
        oT = S(1.0 / U[11]) * o[3];
    };
}

auto adjoint_at(const lcase& c) {
    return [dir = c.dir, layer = c.layer, ph = c.phase0, Ps = c.P_stop, tol = c.ode_tol](auto&... a) {
        aad::ad<double>* s[NA] = {&a...};
        aad::ad<double> m0(U[0] * s[0]->v), h0(U[4] * s[4]->v), rho0(U[5] * s[5]->v), m_end(U[6] * s[6]->v),
            Mtot(U[7] * s[7]->v);
        aad::ad<double> y0[3], o[4];
        for (int i = 0; i < 3; ++i) y0[i].v = U[1 + i] * s[1 + i]->v;
        for (int k = 0; k < 4; ++k) o[k].a = s[8 + k]->a / U[8 + k];
        double ctl[4];
        integrate_layer_adj(m0, y0, h0, rho0, m_end, Mtot, Ps, tol, dir, layer, ph, o, ctl);
        s[0]->a += U[0] * m0.a;
        s[4]->a += U[4] * h0.a;
        s[5]->a += U[5] * rho0.a;
        s[6]->a += U[6] * m_end.a;
        s[7]->a += U[7] * Mtot.a;
        for (int i = 0; i < 3; ++i) s[1 + i]->a += U[1 + i] * y0[i].a;
        for (int k = 0; k < 4; ++k) {
            s[8 + k]->v = o[k].v / U[8 + k];
            s[8 + k]->a = o[k].a;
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
