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
// m0, y0 = (r cm, P microbar, T K), h0, rho0 (g/cm^3), m_end, Mtot (g). P_stop, ode_tol, dir, layer and phase0 are R7
// and fixed per case in the wrapper lambdas; ctl is the non-differentiated output (DESIGN §4, R7), not checked. Flat
// `_io` argument list: 0 m0, 1-3 y0, 4 h0, 5 rho0, 6 m_end, 7 Mtot (pure inputs), 8-11 out = (m, r, P, T) (output slots,
// io mask true; written once, never read: pre-state ignored, domain [0, 1] arbitrary, adjoint 0 on exit).
// Units (exact power-of-two rescaling, as in test_evolve_step.cpp): m0, m_end, out m 2^90, r 2^28, P 2^40, T 2^10,
// h0 2^80, Mtot 2^92, rho0 1, so V2's random tangent weights every argument alike and V1's scale is not set by units.
// Paths. The step control is not differentiated (forward documentation): the derivative is taken at the executed step
// sequence, so V1 compares it with a finite difference of the whole integration, which also sees the steps' response.
// Measured on the crossing cases below (FD of out r, T w.r.t. T0 at steps 1e-3 to 1 K against the f<dual> tangent,
// which V2 shows the adjoint reproduces): at ode_tol >= 1e-9 the difference quotient jumps with the step (x ± h_i
// select other step sequences: up to 1e-3 relative); at ode_tol <= 1e-11 it is smooth, long double and double agree,
// and it sits a steady offset from the tangent that grows as the tolerance tightens (1e-12: 7e-6 to 1e-5 at the mantle
// crossings, 8e-5 to 2e-4 at the core crossings); at ode_tol = 1e-10 both stay below ~1e-6 except at the inside-out
// core crossings ((c) below). The V1 cases therefore run at ode_tol = 1e-10. There, the pass count, the halving and
// restore pattern at a phase boundary and the grid move
// with x ± h_i, and each such change moves the result below V1 resolution: count flips, not kinks (DESIGN §9). The
// phase switch itself is cut at the boundary (the crossing mass is differentiated), so the result is smooth across it.
// Phase paths (checked at every seeded point of each case with an instrumented copy of the forward): single phase PPv
// inside-out and Fe hcp outside-in (neighbourhoods of the primal golden layers); mantle crossings Brg -> Rwd
// inside-out (boundary q = 5, cTT != 0), PPv -> Brg inside-out (q = 6), Fo -> Wds -> Rwd outside-in from the surface
// (q = 3, then q = 4); core crossings Fe hcp -> liquid inside-out on the upper melting line (grid P 179-184 GPa > 106.67,
// line1 false) and on the lower one (grid P 98-102 GPa, line1 true), Fe liquid -> hcp outside-in (grid P 186-190 GPa,
// line1 false). Every point of these cases runs the phase-boundary halving loop (restored and accepted fixed steps)
// and one crossing step with its chord; among each case's points the crossing happens both in the halving pass and,
// from a grid point closer than M_earth ode_tol, in the pass after it (dm <= hmax). Domains keep the start inside
// phase0 and the boundary inside [m0, m_end] with margins of >= 0.4 GPa / 40 K. Core domains avoid trajectories
// nearly parallel to a melting line (the Fe liquid adiabat runs along the lower line at 50-80 GPa): there the forward
// flips phase every few passes and does not terminate in practice.
// V2/V3 only: (a) the boundary Newton iterations. At ode_tol <= 1e-6 the chord already meets the 1e-13 test (the
// crossing step is <= M_earth ode_tol), so the Newton loop body runs only at ode_tol = 1e-4, where V1 cannot resolve
// the result (300 ode_tol >> 1e-6); (b) the retry of a step whose right-hand side is not finite (P < 0 near the
// surface, inside-out) with the stop at P <= P_stop: where that stop falls depends on the step grid, so V1 does not
// apply (primal test, excluded layers); (c) the Fe hcp -> liquid crossings inside-out, on both melting lines: the
// tangent-vs-FD difference described above reached 1.2e-6 (upper line) and 2.4e-6 (lower line, where the hcp adiabat
// meets the line at a shallow angle and the crossing moves ~1e23 g per K of T0) at ode_tol 1e-10 in the V1 run, and
// is larger at every other tolerance (lower line: 1e-5 at 1e-11, 1e-4 at 1e-12 steady; 1e-5 at 1e-9 in jumps), so V1
// cannot resolve it there; their branches (cP, c0 of both lines, inside-out) are covered by V2/V3, and V1 checks the
// core crossing arithmetic on the Fe liquid -> hcp crossing outside-in (max 8.9e-7 relative at 1e-10).
// Hand points: V1 m_end < m0 (no pass: outputs are the inputs); V2/V3 m_end == m0
// exactly (the while test's tie). Failure exits (NaN outputs) and the fixed-step rejection / bad-function arms of the
// halving loop (not reached from physical states) have no V1-V3 comparison.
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
    bool v1;   // V1 applies (ode_tol 1e-10, stop at m_end)
    aad::verify::range m0, r, P, T, h0, rho0, m_end, Mtot;
    std::vector<pt> v1_pts;    // cgs, outputs 0
    std::vector<pt> v23_pts;   // cgs, outputs 0
};

// A cgs point: (m0, r, P, T, h0, rho0, m_end, Mtot); output slots 0.
pt P8(double m0, double r, double P, double T, double h0, double rho0, double m_end, double M) {
    return pt{m0, r, P, T, h0, rho0, m_end, M, 0, 0, 0, 0};
}

std::vector<lcase> make_cases() {
    std::vector<lcase> cs;
    // single phase, inside-out mantle PPv (golden layer neighbourhood); hand points: no pass (m_end < m0, V1) and the
    // while test's tie m_end == m0 (V2/V3)
    cs.push_back(lcase{"integrate_layer PPv in", 1, 1, 6, 1e5, 1e-10, true,
                       {1.120e27, 1.123e27}, {2.75e8, 2.77e8}, {1.59e12, 1.60e12}, {450.0, 465.0}, {1.2e23, 1.3e23},
                       {5.7, 5.8}, {1.13e27, 1.14e27}, {5.5e27, 5.7e27},
                       {P8(1.1227736e27, 2.7564e8, 1.5979e12, 457.25, 1.231e23, 5.76, 1.1127736e27, 5.6138e27)},
                       {P8(1.1227736e27, 2.7564e8, 1.5979e12, 457.25, 1.231e23, 5.76, 1.1227736e27, 5.6138e27)}});
    // single phase, outside-in core Fe hcp (golden layer neighbourhood, shortened)
    cs.push_back(lcase{"integrate_layer Fe hcp out", -1, 0, 0, 1e15, 1e-10, true,
                       {4.0e27, 4.05e27}, {3.2e8, 3.35e8}, {1.50e12, 1.56e12}, {445.0, 460.0}, {1.2e23, 1.5e23},
                       {11.8, 11.9}, {4.1e27, 4.15e27}, {5.95e27, 6.0e27}, {}, {}});
    // mantle Brg -> Rwd inside-out: boundary P = 24.3 - 2.12e-4 T - 3.49e-7 T^2 GPa ~ 22.6 (start >= 23.4), end ~ 21.3
    // (Rwd down to ~ 20.1)
    cs.push_back(lcase{"integrate_layer Brg-Rwd in", 1, 1, 5, 1e5, 1e-10, true,
                       {4.49e27, 4.51e27}, {5.65e8, 5.75e8}, {23.4e10, 23.6e10}, {1880.0, 1920.0}, {6e22, 1e23},
                       {4.0, 4.4}, {4.595e27, 4.605e27}, {5.95e27, 6.0e27}, {}, {}});
    // mantle PPv -> Brg inside-out: boundary P = 112.5 + 7e-3 T GPa ~ 130 (start >= 131.2, end <= 129.4)
    cs.push_back(lcase{"integrate_layer PPv-Brg in", 1, 1, 6, 1e5, 1e-10, true,
                       {2.49e27, 2.51e27}, {3.48e8, 3.52e8}, {131.2e10, 131.6e10}, {2480.0, 2520.0}, {4e23, 6e23},
                       {5.4, 6.0}, {2.535e27, 2.545e27}, {5.95e27, 6.0e27}, {}, {}});
    // mantle outside-in from the surface: Fo -> Wds (~ 10.3 GPa) -> Rwd (~ 10.6 GPa), end ~ 10.8 GPa
    cs.push_back(lcase{"integrate_layer Fo-Wds-Rwd out", -1, 1, 2, 1e15, 1e-10, true,
                       {0.0, 1e22}, {6.25e8, 6.3e8}, {1e5, 1.2e5}, {295.0, 305.0}, {3.5e16, 4.5e16},
                       {3.2, 3.25}, {4.9e26, 5.1e26}, {5.9e27, 6.0e27}, {}, {}});
    // core Fe hcp -> liquid inside-out on the upper melting line T = 13.7 P + 2328 (start >= 110 K below it; V2/V3
    // only, see above)
    cs.push_back(lcase{"integrate_layer Fe hcp-liquid in line2", 1, 0, 0, 1e5, 1e-10, false,
                       {0.99e27, 1.01e27}, {2.48e8, 2.52e8}, {204e10, 206e10}, {4990.0, 5010.0}, {4e23, 6e23},
                       {12.0, 13.5}, {1.24e27, 1.26e27}, {5.95e27, 6.0e27}, {}, {}});
    // core Fe hcp -> liquid inside-out, crossing below 106.67 GPa on the lower melting line T = 12.8 P + 2424 (V2/V3
    // only, see above)
    cs.push_back(lcase{"integrate_layer Fe hcp-liquid in line1", 1, 0, 0, 1e5, 1e-10, false,
                       {4.95e26, 5.05e26}, {1.99e8, 2.01e8}, {114.9e10, 115.1e10}, {3857.0, 3863.0}, {2e23, 4e23},
                       {10.0, 11.5}, {6.9e26, 7.0e26}, {5.95e27, 6.0e27}, {}, {}});
    // core Fe liquid -> hcp outside-in (start >= 39 K above the upper melting line)
    cs.push_back(lcase{"integrate_layer Fe liquid-hcp out", -1, 0, 1, 1e15, 1e-10, true,
                       {4.99e27, 5.01e27}, {2.48e8, 2.52e8}, {179.5e10, 180.5e10}, {4840.0, 4860.0}, {4e23, 6e23},
                       {11.5, 13.0}, {5.19e27, 5.21e27}, {5.95e27, 6.0e27}, {}, {}});
    // V2/V3 only: boundary Newton iterations (ode_tol 1e-4), both directions
    cs.push_back(lcase{"integrate_layer PPv-Brg in Newton", 1, 1, 6, 1e5, 1e-4, false,
                       {2.49e27, 2.51e27}, {3.48e8, 3.52e8}, {131.2e10, 131.6e10}, {2480.0, 2520.0}, {4e23, 6e23},
                       {5.4, 6.0}, {2.535e27, 2.545e27}, {5.95e27, 6.0e27}, {}, {}});
    cs.push_back(lcase{"integrate_layer Fe liquid-hcp out Newton", -1, 0, 1, 1e15, 1e-4, false,
                       {4.99e27, 5.01e27}, {2.48e8, 2.52e8}, {179.5e10, 180.5e10}, {4840.0, 4860.0}, {4e23, 6e23},
                       {11.5, 13.0}, {5.19e27, 5.21e27}, {5.95e27, 6.0e27}, {}, {}});
    // V2/V3 only: inside-out to the surface, retried steps (P < 0 in a stage) and the stop at P <= P_stop
    cs.push_back(lcase{"integrate_layer Fo surface retry", 1, 1, 2, 1e5, 1e-10, false,
                       {5.79e27, 5.81e27}, {6.28e8, 6.32e8}, {1.9e10, 2.1e10}, {390.0, 410.0}, {8e23, 1.2e24},
                       {3.2, 3.4}, {5.97e27, 5.9722e27}, {5.9722e27, 5.98e27}, {}, {}});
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
    for (const auto& p : c.v1_pts) sp.v1_points.push_back(scale(p));
    for (const auto& p : c.v23_pts) sp.v23_points.push_back(scale(p));
    return sp;
}

// Forward on double / long double / dual: unscale the inputs, call, rescale the outputs.
auto forward_at(const lcase& c) {
    return [dir = c.dir, layer = c.layer, ph = c.phase0, Ps = c.P_stop, tol = c.ode_tol](
               auto& m0, auto& r, auto& P, auto& T, auto& h0, auto& rho0, auto& me, auto& Mtot, auto& o0, auto& o1,
               auto& o2, auto& o3) {
        using S = std::remove_reference_t<decltype(m0)>;
        const S y0[3] = {S(U[1]) * r, S(U[2]) * P, S(U[3]) * T};
        S out[4];
        aad::scalar_t<S> ctl[4];
        integrate_layer(S(U[0]) * m0, y0, S(U[4]) * h0, S(U[5]) * rho0, S(U[6]) * me, S(U[7]) * Mtot, S(Ps), S(tol), dir,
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
    return [dir = c.dir, layer = c.layer, ph = c.phase0, Ps = c.P_stop, tol = c.ode_tol](auto&... a) {
        aad::ad<double>* s[NA] = {&a...};
        aad::ad<double> m0(U[0] * s[0]->v), h0(U[4] * s[4]->v), rho0(U[5] * s[5]->v), me(U[6] * s[6]->v),
            Mtot(U[7] * s[7]->v);
        aad::ad<double> y0[3], out[4];
        for (int i = 0; i < 3; ++i) y0[i].v = U[1 + i] * s[1 + i]->v;
        for (int j = 0; j < 4; ++j) out[j].a = s[8 + j]->a / U[8 + j];
        double ctl[4];
        integrate_layer_adj(m0, y0, h0, rho0, me, Mtot, Ps, tol, dir, layer, ph, out, ctl);
        s[0]->a += U[0] * m0.a;
        for (int i = 0; i < 3; ++i) s[1 + i]->a += U[1 + i] * y0[i].a;
        s[4]->a += U[4] * h0.a;
        s[5]->a += U[5] * rho0.a;
        s[6]->a += U[6] * me.a;
        s[7]->a += U[7] * Mtot.a;
        for (int j = 0; j < 4; ++j) {
            s[8 + j]->v = out[j].v / U[8 + j];
            s[8 + j]->a = out[j].a;
        }
    };
}

}  // namespace

TEST_CASE("V1 finite difference: integrate_layer") {
    for (const auto& c : make_cases())
        if (c.v1) ::aad::verify::v1_io(make_spec(c), forward_at(c), adjoint_at(c));
}
TEST_CASE("V2 dot-product: integrate_layer") {
    for (const auto& c : make_cases()) ::aad::verify::v2_io(make_spec(c), forward_at(c), adjoint_at(c));
}
TEST_CASE("V3 contract: integrate_layer") {
    for (const auto& c : make_cases()) ::aad::verify::v3_io(make_spec(c), forward_at(c), adjoint_at(c));
}
