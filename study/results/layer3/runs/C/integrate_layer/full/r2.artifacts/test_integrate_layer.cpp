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

// integrate_layer(m0, y0[3], h0, rho0, m_end, Mtot, P_stop, ode_tol, dir, layer, phase0, out[4], ctl[4]): m0, y0 =
// (r cm, P microbar, T K), h0, rho0 (g/cm^3), m_end and Mtot (g) differentiated; P_stop, ode_tol (R7), dir, layer and
// phase0 are fixed per case in the wrapper lambdas; ctl is the non-differentiated output (DESIGN §4, R7), not checked.
// Four differentiated outputs, so the `_io` drivers run on a flat argument list: 0 m0, 1-3 y0, 4 h0, 5 rho0, 6 m_end,
// 7 Mtot (pure inputs), 8-11 out = (m, r, P, T) (output slots, io mask true; written once, never read by the caller:
// pre-state ignored, domain [0, 1] arbitrary, adjoint 0 on exit).
// Units: every argument and output in a power-of-two unit 2^e (exact rescaling), e per case and slot (the 8 inputs,
// then the 4 outputs), chosen so the scaled values are O(1). Domains and hand points are declared in cgs and divided by
// the unit in make_spec.
// Cases (the golden start points are MAGRATHEA layers from tests/primal/test_integrate_layer.cpp):
// - "core out", "core in": the golden core layers outside-in and inside-out (phase 0, no phase change).
// - "core out melt": the golden Earth-like core outside-in started in liquid Fe (phase 1) 105-237 K above the melting
//   line (liquid if T > 12.8 P + 2424 and T > 13.7 P + 2328, P in GPa; the binding line switches at P = 96 / 0.9 =
//   106.7 GPa, selected by `line1` at the grid point before the crossing); it freezes (1 -> 0) at a grid-point P of
//   173-190 GPa: line 2 binds. V2/V3 hand points: see "Arms" below.
// - "core in freeze" (line 1, V1): a Mercury-like outer core inside-out from 1e26 g enclosed at 8 GPa in liquid Fe,
//   5.0-16.2 K above the melting line over the domain (>> 10 h_T = 0.15 K), so it always freezes (1 -> 0), at 1.008-
//   1.03e26 g and a grid-point P of 7.4-7.8 GPa (line 1, far from the switch); m0 <= 1.01e26 < 1.06e26 <= m_end.
//   Mtot is not read inside-out (derivative 0). ode_tol 3e-12 (why: "V1 on core crossings" below). The V1 hand point is
//   the domain centre (8.6 K above the line); closer to the line the T0 derivative degrades (0.88 of the bound at 6.1 K,
//   (a) below), which is why the domain starts at 5 K. V2/V3 hand point 0 runs the layer to the surface (see "Arms").
// - "core out melt Mars" (line 1, V2/V3 only): a Mars-like core outside-in from the core-mantle boundary at 13.3-13.8
//   GPa in solid Fe 24-81 K below the melting line; it melts (0 -> 1) at a grid-point P of 15-20 GPa. ode_tol 5e-12.
// - "core out melt coarse" (V2/V3 only): "core out melt" at ode_tol 1e-5, where the boundary Newton iteration runs.
// - "mantle out": the golden mantle outside-in from the surface (phases 2 -> 3 -> 4 -> 5 -> 6, every boundary crossed
//   with the halving loop and the chord); ode_tol 1e-12 (at 1e-10 the steps' response exceeded V1's bound on weakly
//   coupled arguments; the 1e-10 golden layer run at 1e-12 has a step-sequence change within the Mtot step, so it sits in
//   V2/V3 and the V1 hand point is a layer MAGRATHEA ran at 1e-12).
// - "mantle in PPv": a short PPv layer inside-out (golden); m0 <= 1.123e27 < 1.1236e27 <= m_end, so the loop runs at
//   least once at every point, 6e23 g (>> 10 h_m0 = 7e22 g) from the change of loop count at m0 = m_end.
// - "mantle in PPv-Brg": inside-out from PPv across the Ono & Oganov boundary (6 -> 5).
// V1 on core crossings. The derivative is taken at the executed step sequence (the forward's contract), and on a
// crossing path two properties of the forward, not of the adjoint (V2: f_adj == f<dual>), limit how well it matches a
// difference quotient: (a) the chord s = g0 / (g0 - g1) divides by g0 - g1 = g'·hc with hc <= M_earth·ode_tol, a
// difference of terms of ~5000 K; the rounding of g0 and g1 (eps·5000 K) enters the tangent's coefficient as a fixed
// relative error eps·5000 K / |g0 - g1| (measured at Mars random point 0 at 5e-12: |g0 - g1| = 3.9e-8 K, tangent of r and
// P after the crossing off by 1.4e-5), which the harness's split test does not see (r ~ 1e-15) and which grows as
// 1/ode_tol; (b) the step after the switch reuses the old phase's derivative, so the value carries ~c1·h'·(jump of the
// right-hand side) with h' from the step control (not differentiated); h' changes whenever the halving loop's dyadic
// grid shifts against the boundary, which happens densely in every input (the boundary moves by far more than hmax
// within x ± h), so the value has jumps that scale with ode_tol. Estimated per unit derivative, the product of (a) and
// (b) does not depend on ode_tol or dP/dm and scales as (dT/dP_adiabat - 12.8 K/GPa)^-2. The Mars layer (solid
// adiabat at 14-20 GPa, 12 K/GPa steeper than line 1) meets V1 at no ode_tol (measured: up to 2.6x the bound at 5e-12
// from (a); 20x, 37x, 57x at 2e-10, 3e-10, 5e-10 from (b); in between, at its point 0, difference quotient and tangent
// differ by 1.3e-6 ... 5.8e-5 relative at 1e-11 ... 1e-10), so it runs V2/V3 only. The line 1 V1 case is "core in
// freeze" (liquid adiabat at 7.5 GPa, 27 K/GPa steeper, and a layer short enough that P at its end is not small against
// the pressure change across it), which meets V1 at 3e-12 with the step-sequence changes inside x ± h moving the value
// below V1's resolution (DESIGN §9; worst V1 ratio during derivation: 0.47 on its 8 random points and 0.74 on 32 further
// random points of its domain at 3e-12, 0.91 on those 32 at 4e-12); line 2 is "core out melt" (1e-10).
// Arms (counted over every point below with an instrumented copy of the forward during derivation):
// - loop exit at m_end: every case; exit at P_stop: "core in freeze" V2/V3 hand point 0 (the layer reaches the surface).
// - evolve_step's bad-function retry (!eo && rt: a right-hand side not finite, the step halved on values): the same
//   point, 23 retries as P approaches 0. KNOWN FAILURE (V2/V3 at this point): x̄ is NaN while f<dual>'s tangent is
//   finite. Cause, in the dependency: on its bad-function exit evolve_step returns a finite density (tangent finite, y =
//   y0), but evolve_step_adj still runs rkf45_step_adj over the failed attempt, whose stage values are not finite; its
//   reverse statements push 0·NaN into every input (reproduced on evolve_step_adj alone at the first retry state, seed
//   on the returned density only: every input adjoint NaN). integrate_layer_adj mirrors that composite call (R3) and
//   inherits it; the fix belongs to evolve_step / rkf45_step or to the library's propagation of a zero adjoint.
// - phase change with the halving loop (dw), kept and restored fixed steps (rs): every crossing case; a crossing without
//   halving (dm <= hmax, the halving loop's last fixed step ended in the old phase): about half the crossing points.
// - bracketed crossing (br) on line 1: "core in freeze" (V1), "core out melt Mars"; on line 2: "core out melt" (V1); the
//   mantle boundaries q = 6, 5, 4, 3: "mantle out", "mantle in PPv-Brg" (V1).
// - Newton iterations of the boundary solve (KN >= 1): "core out melt coarse" (KN = 1 at all 9 points). At ode_tol <=
//   1e-7 the crossing step (<= M_earth·ode_tol) is so short that g is linear on it and the chord alone meets the test.
// - crossing whose step ends do not bracket the boundary (cx && !br, the switch stays at the end of the step): "core out
//   melt" V2/V3 hand points 0 and 1 (the crossing step straddles the 106.7 GPa line switch: the grid point below it
//   selects line 1, the step ends between the two lines in solid Fe; g0 = 1.2e-7 K, g1 = 4.7e-9 / 1.1e-9 K) and 2
//   (phase0 = 1 at a state 4 K below the melting line: g0 = g1 = -4 K).
// Not reached, and why:
// - !f1 (right-hand side at the start of a fixed step not finite) and !fb (at the crossing's grid point): the start
//   state is a point where the same phase's right-hand side was already found finite with a converged density (the
//   restored grid point with its density, or the end of the previous accepted fixed step with the density rkf45_step
//   found there); eos_density from a converged guess returns it again, so r and k1 are finite.
// - !f2 (a fixed step's stages or end derivative not finite) and sk (the control would shrink a fixed step): every
//   fixed step lies inside the interval the old phase has just integrated in one accepted evolve_step with finite
//   stages and is at most half of it, so its error estimate is ~2^-5 of an accepted one; reaching either needs the old
//   phase's EOS to fail strictly inside that interval. Not observed in any configuration tried (the cases here, near-
//   surface layers of both layers, ode_tol 1e-14 ... 1e-5).
// - the failure exits (no phase, a step that cannot meet the tolerance, a halving below hmax/10, a right-hand side not
//   finite at the smallest step): every output is NaN there, no V1-V3 comparison is possible (test_evolve_step.cpp
//   precedent).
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
    bool v1;                                    // V1 runs on this case (V2/V3 run on every case)
    std::array<int, NA> e2;                     // unit 2^e2 per slot: m0, r, P, T, h0, rho0, m_end, Mtot, out m, r, P, T
    aad::verify::range dom[8];                  // cgs domains of m0, r, P, T, h0, rho0, m_end, Mtot
    std::vector<pt> v1pts;                      // cgs, outputs 0
    std::vector<pt> v23;                        // cgs, outputs 0
};

// A cgs point: (m0, r, P, T, h0, rho0, m_end, Mtot); output slots 0.
pt P8(double m0, double r, double P, double T, double h0, double rho0, double m_end, double Mtot) {
    return pt{m0, r, P, T, h0, rho0, m_end, Mtot, 0, 0, 0, 0};
}

constexpr double rho_lsw = 10.094756000561908;   // eos_density(1e12, 3729, 10, 1): liquid Fe at 100 GPa
constexpr double rho_frz = 7.2163694591570238;   // eos_density(8e10, 2537, 7, 1): liquid Fe at 8 GPa

std::vector<lcase> make_cases() {
    std::vector<lcase> cs;
    cs.push_back(lcase{"integrate_layer core out", -1, 0, 0, 1e15, 1e-10, true, {90, 28, 40, 9, 77, 3, 90, 92, 90, 28, 40, 9},
                       {{3.9e27, 4.1e27}, {3.2e8, 3.4e8}, {1.45e12, 1.6e12}, {440.0, 470.0}, {1.2e23, 1.5e23},
                        {11.7, 12.0}, {4.6e27, 4.9e27}, {5.8e27, 6.1e27}},
                       {P8(4.031235e27, 328512700.08320326, 1528503236004.8301, 453.83399337307327, 1.3742999250651413e+23,
                           11.854083614096316, 4.77776e27, 5.9722e27)},
                       {}});
    cs.push_back(lcase{"integrate_layer core in", 1, 0, 0, 1e5, 1e-10, true, {90, 28, 40, 9, 44, 3, 90, 92, 90, 28, 40, 9},
                       {{0.9e14, 1.1e14}, {11500.0, 12000.0}, {4.2e12, 4.5e12}, {590.0, 630.0}, {2.2e13, 2.8e13},
                        {14.6, 15.0}, {1.1e27, 1.3e27}, {5.8e27, 6.1e27}},
                       {P8(1e14, 11729.838251060526, 4376366458390.6777, 608.93215879066963, 2.5e13, 14.792286858998841,
                           1.19444e27, 5.9722e27)},
                       {}});
    cs.push_back(lcase{"integrate_layer core out melt", -1, 0, 1, 1e15, 1e-10, true, {90, 28, 40, 9, 77, 3, 90, 92, 90, 28, 40, 9},
                       {{3.95e27, 4.1e27}, {3.2e8, 3.4e8}, {1.5e12, 1.56e12}, {4570.0, 4620.0}, {1.2e23, 1.5e23},
                        {10.9, 11.05}, {4.72e27, 4.85e27}, {5.8e27, 6.1e27}},
                       {P8(4.031235e27, 328512700.08320326, 1528503236004.8301, 4600.0, 1.3742999250651413e+23,
                           10.97045797, 4.77776e27, 5.9722e27)},
                       {P8(2.7e27, 3.0e8, 1.0e12, 3725.4180785239937, 1e23, rho_lsw, 3.1e27, 4.0e27),
                        P8(2.7e27, 3.0e8, 1.0e12, 3725.4180785459935, 1e23, rho_lsw, 3.1e27, 4.0e27),
                        P8(2.7e27, 3.0e8, 1.0e12, 3700.0, 1e23, rho_lsw, 3.1e27, 4.0e27)}});
    cs.push_back(lcase{"integrate_layer core in freeze", 1, 0, 1, 1e5, 3e-12, true, {86, 27, 36, 11, 76, 3, 87, 89, 87, 27, 36, 11},
                       {{0.99e26, 1.01e26}, {1.19e8, 1.21e8}, {7.95e10, 8.05e10}, {2532.0, 2542.0}, {0.9e23, 1.1e23},
                        {7.15, 7.25}, {1.06e26, 1.07e26}, {3.2e26, 3.4e26}},
                       {P8(1.0e26, 1.2e8, 8.0e10, 2535.0, 1e23, rho_frz, 1.065e26, 3.3e26)},
                       {P8(1.0e26, 1.2e8, 8.0e10, 2537.0, 1e23, rho_frz, 1.4e26, 3.3e26)}});
    cs.push_back(lcase{"integrate_layer core out melt Mars", -1, 0, 0, 1e15, 5e-12, false, {90, 28, 40, 9, 73, 3, 90, 92, 90, 28, 40, 9},
                       {{4.8e26, 5.0e26}, {1.60e8, 1.63e8}, {1.33e11, 1.38e11}, {2520.0, 2570.0}, {0.9e22, 1.1e22},
                        {8.18, 8.28}, {5.8e26, 5.9e26}, {6.3e26, 6.5e26}},
                       {},
                       {P8(4.9e26, 1.6147e8, 1.356e11, 2550.0, 1e22, 8.227493867, 5.85e26, 6.4e26)}});
    cs.push_back(lcase{"integrate_layer core out melt coarse", -1, 0, 1, 1e15, 1e-5, false, {90, 28, 40, 9, 77, 3, 90, 92, 90, 28, 40, 9},
                       {{3.95e27, 4.1e27}, {3.2e8, 3.4e8}, {1.5e12, 1.56e12}, {4570.0, 4620.0}, {1.2e23, 1.5e23},
                        {10.9, 11.05}, {4.72e27, 4.85e27}, {5.8e27, 6.1e27}},
                       {},
                       {P8(4.031235e27, 328512700.08320326, 1528503236004.8301, 4600.0, 1.3742999250651413e+23,
                           10.97045797, 4.77776e27, 5.9722e27)}});
    cs.push_back(lcase{"integrate_layer mantle out", -1, 1, 2, 1e15, 1e-12, true, {90, 28, 40, 9, 55, 3, 90, 92, 90, 28, 40, 9},
                       {{0.0, 1e22}, {6.2e8, 6.4e8}, {0.9e5, 1.1e5}, {290.0, 310.0}, {3.5e16, 4.3e16},
                        {3.2, 3.25}, {3.9e27, 4.1e27}, {5.8e27, 6.1e27}},
                       {P8(0.0, 622930565.93590641, 1e5, 300.0, 37778823720914800.0, 3.2216970699172753, 3.852069e27,
                           5.9722e27)},
                       {P8(0.0, 627786569.47848773, 1e5, 300.0, 38970676770223760.0, 3.2216970699172753, 4.031235e27,
                           5.9722e27)}});
    cs.push_back(lcase{"integrate_layer mantle in PPv", 1, 1, 6, 1e5, 1e-10, true, {90, 28, 40, 9, 77, 3, 90, 92, 90, 28, 40, 9},
                       {{1.12e27, 1.123e27}, {2.75e8, 2.77e8}, {1.58e12, 1.61e12}, {450.0, 465.0}, {1.2e23, 1.25e23},
                        {5.7, 5.8}, {1.1236e27, 1.1242e27}, {5.55e27, 5.65e27}},
                       {P8(1.1227736e27, 275642000.75224197, 1597890242263.7283, 457.25394462927494, 1.2310070383013952e+23,
                           5.7601749411686614, 1.1238963736e27, 5.613868e27)},
                       {}});
    cs.push_back(lcase{"integrate_layer mantle in PPv-Brg", 1, 1, 6, 1e5, 1e-10, true, {90, 28, 40, 9, 77, 3, 90, 92, 90, 28, 40, 9},
                       {{1.9e27, 2.0e27}, {3.2e8, 3.4e8}, {1.5e12, 1.55e12}, {440.0, 470.0}, {0.9e23, 1.1e23},
                        {5.8, 6.0}, {2.5e27, 2.7e27}, {5.8e27, 6.1e27}},
                       {},
                       {}});
    return cs;
}

double unit(const lcase& c, int i) { return std::ldexp(1.0, c.e2[i]); }

aad::verify::io_spec<NA> make_spec(const lcase& c) {
    aad::verify::io_spec<NA> sp{c.name, {}, {}, {}, {}};
    for (int i = 0; i < NA; ++i) {
        sp.io[i] = (i >= 8);
        sp.domain[i] = (i >= 8) ? aad::verify::range{0, 1}
                                : aad::verify::range{c.dom[i].lo / unit(c, i), c.dom[i].hi / unit(c, i)};
    }
    auto scale = [&](pt p) { for (int i = 0; i < 8; ++i) p[i] /= unit(c, i); return p; };
    for (const auto& p : c.v1pts) sp.v1_points.push_back(scale(p));
    for (const auto& p : c.v23) sp.v23_points.push_back(scale(p));
    return sp;
}

auto forward_at(const lcase& c) {
    std::array<double, NA> U;
    for (int i = 0; i < NA; ++i) U[i] = unit(c, i);
    return [dir = c.dir, layer = c.layer, ph = c.phase0, Ps = c.P_stop, tol = c.ode_tol, U](auto& m0, auto& r, auto& P,
                                                                                            auto& T, auto& h0, auto& rho0,
                                                                                            auto& m_end, auto& Mtot,
                                                                                            auto& om, auto& orr, auto& oP,
                                                                                            auto& oT) {
        using S = std::remove_reference_t<decltype(m0)>;
        const S y0[3] = {S(U[1]) * r, S(U[2]) * P, S(U[3]) * T};
        S o[4];
        aad::scalar_t<S> ctl[4];
        integrate_layer(S(U[0]) * m0, y0, S(U[4]) * h0, S(U[5]) * rho0, S(U[6]) * m_end, S(U[7]) * Mtot, S(Ps), S(tol),
                        dir, layer, ph, o, ctl);
        om = S(1.0 / U[8]) * o[0];
        orr = S(1.0 / U[9]) * o[1];
        oP = S(1.0 / U[10]) * o[2];
        oT = S(1.0 / U[11]) * o[3];
    };
}

auto adjoint_at(const lcase& c) {
    std::array<double, NA> U;
    for (int i = 0; i < NA; ++i) U[i] = unit(c, i);
    return [dir = c.dir, layer = c.layer, ph = c.phase0, Ps = c.P_stop, tol = c.ode_tol, U](auto&... a) {
        aad::ad<double>* s[NA] = {&a...};
        aad::ad<double> m0(U[0] * s[0]->v), h0(U[4] * s[4]->v), rho0(U[5] * s[5]->v), m_end(U[6] * s[6]->v),
            Mtot(U[7] * s[7]->v);
        aad::ad<double> y0[3], o[4];
        for (int k = 0; k < 3; ++k) y0[k].v = U[1 + k] * s[1 + k]->v;
        for (int k = 0; k < 4; ++k) o[k].a = s[8 + k]->a / U[8 + k];
        double ctl[4];
        integrate_layer_adj(m0, y0, h0, rho0, m_end, Mtot, Ps, tol, dir, layer, ph, o, ctl);
        s[0]->a += U[0] * m0.a;
        s[4]->a += U[4] * h0.a;
        s[5]->a += U[5] * rho0.a;
        s[6]->a += U[6] * m_end.a;
        s[7]->a += U[7] * Mtot.a;
        for (int k = 0; k < 3; ++k) s[1 + k]->a += U[1 + k] * y0[k].a;
        for (int k = 0; k < 4; ++k) {
            s[8 + k]->v = o[k].v / U[8 + k];
            s[8 + k]->a = o[k].a;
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
