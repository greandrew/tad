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
// P microbar, T K), h0 (g), rho0 (g/cm^3), m_end (g) and Mtot (g) differentiated; P_stop, ode_tol, dir, layer and phase0
// are R7, fixed per case in the wrapper lambdas; ctl is the non-differentiated output (DESIGN §4, R7), not checked. Four
// differentiated outputs, so the `_io` drivers run on a flat argument list: 0 m0, 1-3 y0, 4 h0, 5 rho0, 6 m_end, 7 Mtot
// (pure inputs), 8-11 out = (m, r, P, T) at the end (output slots, io mask true; written once, never read by the caller:
// pre-state ignored, domain [0, 1] arbitrary, adjoint 0 on exit).
// Units: every argument and output in a power-of-two unit U (exact rescaling): masses and m_end 2^90, Mtot 2^92, h0 2^83,
// r 2^28, P 2^40, T 2^10, rho 1 (same unit for y0 and out). Domains and hand points are declared in cgs and divided by U.
// Paths. Cases A-G end at m_end (P_stop = 1 bar inside-out, 10^15 microbar outside-in, never reached), so out[0] = m_end
// and the state there is insensitive to the step sequence up to the tolerance. The start phase phase0 is fixed per case
// and every random start stays >= 0.5 GPa or >= 6 K (>> 10 h) inside it. Cases A-G each cross phase boundaries on the
// way with steps longer than hmax (the halving loop, the crossing step from the last grid point, the boundary solve),
// except D:
//   A mantle, outside-in, Rwd -> Brg (cut curve q = 5, the only one with cTT != 0);
//   B core, inside-out, Fe hcp -> Fe liquid at ~320 GPa (layer 0, binding line 13.7 P + 2328: line1 false);
//   G core, inside-out, Fe liquid -> Fe hcp at ~24 GPa (layer 0, binding line 12.8 P + 2424: line1 true);
//   C mantle, inside-out, Si PPv -> Brg (q = 6);
//   E mantle, outside-in, Ol -> Wds -> Rwd (q = 3, the else arm, then q = 4);
//   F core, outside-in, Fe liquid -> Fe hcp (layer 0, line1 false);
//   D mantle, outside-in, Brg only (no phase change: adaptive steps, final clip).
// V1 hand points: the centre of each domain. V2/V3 hand points: a start 0.05 GPa (or 1-5 K) from the first boundary, so
// the first step already crosses it, and h0 = 2e25 g, which the step control rejects and retries inside evolve_step.
// Cases H-K and B's third V2/V3 point cover the remaining arms:
//   B, third point: m_end - m0 = 5e17 g < hmax = 6e17 g (ode_tol 1e-10), T 1e-7 K below the line: the first, clipped
//     step crosses with dm <= hmax, so there is no halving and the crossing step's length hc = m_end - m0 carries
//     d(m_end) - d(m0) into the cut. The start is far closer to the boundary than V1's step, so V2/V3 only.
//   H core, inside-out, Fe hcp -> Fe liquid at ~86 GPa, ode_tol 2e-3 (hmax 1.2e25 g >= m_end - m0): the same arm (no
//     halving, differentiated hc) at every random point, with g0 in [-1.5, -0.7] K and g1 >= 0.3 K, >= 10 h from both
//     ends of the step; one clipped step to the cut, one to m_end, no control decision near its threshold, so V1 runs.
//     V2/V3 points at the tangency of the hcp adiabat with the melting line (adiabat slope 12.8 K/GPa near 73 GPa, so g
//     has a maximum inside the step and the chord lands near it): the Newton update is -0.14 (clamped by max(., 0), then
//     back inside [0, 1]) at (74.25 GPa, line - 0.066 K), and 1.03-1.31 (clamped by min(., 1) in all 8 iterations: s
//     stays 1 and the loop ends at the cap nb_max) at (73.75 GPa, line - 0.010 K).
//   I core, outside-in, Fe liquid -> Fe hcp across the corner of the two melting lines (106.67 GPa, 3789 K), ode_tol
//     2e-3: the grid point lies below the corner (line1 true, g = T - 12.8 P - 2424), the step ends above it, below the
//     other line, and g1 > 0 like g0: the ends do not bracket the boundary and the switch stays at the step end. Every
//     random point and the V1 hand point take this arm with g0 in [7.52, 7.72] K, >= 10 h from the window's edges
//     [7.1, 8.0] K (one clipped step), so V1 runs.
//   J mantle, inside-out, Ol at 1 GPa near the surface, h0 ~ 1e26 g: the RK stages reach P < 0, eos_density is NaN,
//     evolve_step returns badfunc and the outer loop retries with h/2 (about 20 retries per point) until it ends on the
//     pressure stop (P <= P_stop = 1 bar). The retried steps' evolve_step_adj runs on a non-finite right-hand side with
//     zero seeds on it; V2 checks that no NaN reaches the input adjoints. V2/V3 only (pressure stop, see below).
//   K mantle, outside-in, Brg as D, P_stop = 42 GPa: ends on the pressure stop before m_end. V2/V3 only.
// The pressure stop is V2/V3 only: the last step's end depends on the step sequence at order one, and the step sequence
// is not differentiated by contract, so a difference quotient does not measure the same derivative; V2 and V3 compare on
// the same execution path, where the stop is an ordinary branch.
// Tolerances (ode_tol, R7, per case). Two effects of the forward bound V1's resolution from both sides, independently of
// the adjoint (V2 holds to ~1e-15 in every case): (1) step-sequence noise — the steps are not differentiated (the forward's
// contract), and a change of the step or halving sequence between x + h and x - h moves the state by ~ode_tol, which the
// difference quotient divides by 2h (a kink for V1, R5): seen as |fd| up to 2e-5 on h0 at 1e-10 in F; (2) cancellation in
// the boundary solve — the crossing step is <= hmax = ME ode_tol long, so g1 - g0 across it is ~|dg/dm| ME ode_tol while
// g is a sum of terms of size ~1e4 (layer 0, K): the chord s = g0 / (g0 - g1) is exact in value but its tangent, and so
// the switch position's derivative, carries a relative error ~ulp(size) / |g1 - g0| (measured at B's centre: f<dual<double>>
// tangent vs f<dual<long double>> and vs central differences in double and long double, which agree with each other:
// -2.2e-5 at 1e-11, -1.6e-4 at 1e-12, ~1e-6 at 1e-10). So B runs at 1e-10 and the rest at 1e-11. G (an adiabat nearly
// parallel to the melting line, |dg/dm| small) and F sit at or above V1's resolution at every tolerance tried (G: 1e-5 at
// 1e-10 and 2e-4 at 1e-9, at ~55 and ~24 GPa; F: 4.5e-6 at 1e-10, 1.4e-6 at 1e-11, 1.05e-6 at 3e-11), so they run V2/V3
// only (v1 = false): V2 checks the adjoint against the forward's own tangent on the same path, where neither effect enters.
// rho0 is a density guess (eos_density converges from it), so its derivative is below V1's resolution
// (test_eos_density.cpp precedent) and V1 compares it against a difference of rounding.
// Not covered:
// - the failure exits (every output NaN: no phase, a step that cannot meet the tolerance, a halving below hmax / 10, a
//   right-hand side still not finite at the smallest step): no V1-V3 comparison is possible on NaN
//   (test_evolve_step.cpp precedent);
// - the badfunc arms of the halving loop's fixed step (right-hand side at the start not finite, `!fk`; step result not
//   finite, `!fy`) and a non-finite g1 in the bracket test: no point could be constructed. A fixed step starts at the
//   last grid point or at the end of an accepted fixed step and stays inside the span of the evolve_step step just
//   accepted from that grid point with the same phase, whose right-hand sides were all finite (so is the crossing step,
//   which repeats a step of that span). The right-hand side is non-finite only for P outside [0, 1e16] microbar, a
//   non-finite T or a density inversion that does not converge, and no phase boundary of either diagram lies near
//   those limits (at the core's P -> 0 end the phase is the unported Anderson liquid, a failure exit).
namespace {

constexpr int NA = 12;
using pt = std::array<double, NA>;
using aad::verify::range;

constexpr double U[NA] = {0x1p90, 0x1p28, 0x1p40, 0x1p10, 0x1p83, 1.0, 0x1p90, 0x1p92, 0x1p90, 0x1p28, 0x1p40, 0x1p10};
constexpr double ME = 5.9722E27;

struct lcase {
    const char* name;
    int dir;
    int layer;
    int phase0;
    double tol;            // ode_tol (R7), see "Tolerances" above
    double ps;             // P_stop (R7), microbar
    bool v1;               // false: V2/V3 only (cases G, F, J, K, see "Tolerances" and "Paths" above)
    range d[8];            // cgs domains of the 8 inputs
    std::vector<pt> v23;   // cgs, extra V2/V3 points (outputs 0)
    std::vector<pt> v1x{}; // cgs, extra V1 points besides the domain centre (outputs 0)
};

constexpr double PS_IN = 1e6;    // 1 bar: inside-out surface pressure (cases A-I never reach it)
constexpr double PS_OUT = 1e15;  // MAGRATHEA's outside-in stop (never reached)

// A cgs point (m0, r, P, T, h0, rho0, m_end, Mtot); output slots 0.
pt P8(double m0, double r, double P, double T, double h0, double rho0, double me, double M) {
    return pt{m0, r, P, T, h0, rho0, me, M, 0, 0, 0, 0};
}
pt centre(const lcase& c) {
    pt p{};
    for (int i = 0; i < 8; ++i) p[i] = 0.5 * (c.d[i].lo + c.d[i].hi);
    return p;
}

std::vector<lcase> make_cases() {
    std::vector<lcase> cs;
    cs.push_back(lcase{"integrate_layer A mantle out Rwd-Brg", -1, 1, 4, 1e-11, PS_OUT, true,
                       {{5.9e26, 6.1e26}, {5.65e8, 5.75e8}, {2.08e11, 2.12e11}, {1880, 1920}, {5e23, 2e24}, {3.7, 3.9},
                        {7.8e26, 8.2e26}, {5.93e27, 6.03e27}},
                       {P8(6e26, 5.7e8, 2.255e11, 1900, 1e24, 3.8, 8e26, ME), P8(6e26, 5.7e8, 2.1e11, 1900, 2e25, 3.8, 8e26, ME)}});
    cs.push_back(lcase{"integrate_layer B core in hcp-liquid", +1, 0, 0, 1e-10, PS_IN, true,
                       {{0.98e26, 1.02e26}, {1.21e8, 1.23e8}, {3.28e12, 3.32e12}, {6560, 6640}, {5e23, 2e24}, {13.2, 13.6},
                        {3.9e26, 4.1e26}, {5.93e27, 6.03e27}},
                       {P8(1e26, 1.22e8, 3.3e12, 6844, 1e24, 13.4, 4e26, ME), P8(1e26, 1.22e8, 3.3e12, 6600, 2e25, 13.4, 4e26, ME),
                        // crossing with dm <= hmax: 13.7 * 330 + 2328 = 6849 K is the line, m_end - m0 = 5e17 g
                        P8(1e26, 1.22e8, 3.3e12, 6848.9999999, 1e24, 13.4, 1.000000005e26, ME)}});
    cs.push_back(lcase{"integrate_layer G core in liquid-hcp", +1, 0, 1, 1e-10, PS_IN, false,
                       {{5.7e25, 5.9e25}, {1.19e8, 1.21e8}, {2.49e11, 2.51e11}, {2752, 2762}, {5e23, 2e24}, {8.0, 8.6},
                        {9.5e25, 1.05e26}, {6.3e26, 6.5e26}},
                       {P8(5.8e25, 1.2e8, 2.5e11, 2746, 1e24, 8.3, 1e26, 6.4e26), P8(5.8e25, 1.2e8, 2.5e11, 2757, 2e25, 8.3, 1e26, 6.4e26)}});
    cs.push_back(lcase{"integrate_layer C mantle in PPv-Brg", +1, 1, 6, 1e-11, PS_IN, true,
                       {{1.93e27, 1.97e27}, {3.47e8, 3.53e8}, {1.31e12, 1.33e12}, {2480, 2520}, {5e23, 2e24}, {5.3, 5.5},
                        {2.08e27, 2.12e27}, {5.93e27, 6.03e27}},
                       {P8(1.95e27, 3.5e8, 1.3005e12, 2500, 1e24, 5.4, 2.1e27, ME), P8(1.95e27, 3.5e8, 1.32e12, 2500, 2e25, 5.4, 2.1e27, ME)}});
    cs.push_back(lcase{"integrate_layer E mantle out Ol-Wds-Rwd", -1, 1, 2, 1e-11, PS_OUT, true,
                       {{3.45e26, 3.55e26}, {5.85e8, 5.95e8}, {1.28e11, 1.32e11}, {1580, 1620}, {5e23, 2e24}, {3.35, 3.5},
                        {5.9e26, 6.1e26}, {5.93e27, 6.03e27}},
                       {P8(3.5e26, 5.9e8, 1.3816e11, 1600, 1e24, 3.4, 6e26, ME), P8(3.5e26, 5.9e8, 1.3e11, 1600, 2e25, 3.4, 6e26, ME)}});
    cs.push_back(lcase{"integrate_layer F core out liquid-hcp", -1, 0, 1, 1e-11, PS_OUT, false,
                       {{5.78e27, 5.795e27}, {1.49e8, 1.51e8}, {3.18e12, 3.22e12}, {6780, 6820}, {5e23, 2e24}, {12.8, 13.1},
                        {5.9e27, 5.914e27}, {5.965e27, 5.98e27}},
                       {P8(5.787e27, 1.5e8, 3.2e12, 6717, 1e24, 12.95, 5.907e27, 5.9722e27),
                        P8(5.787e27, 1.5e8, 3.2e12, 6800, 2e25, 12.95, 5.907e27, 5.9722e27)}});
    cs.push_back(lcase{"integrate_layer D mantle out Brg", -1, 1, 5, 1e-11, PS_OUT, true,
                       {{0.98e27, 1.02e27}, {5.45e8, 5.55e8}, {3.9e11, 4.1e11}, {1950, 2050}, {5e23, 2e24}, {4.45, 4.65},
                        {1.08e27, 1.12e27}, {5.93e27, 6.03e27}},
                       {P8(1e27, 5.5e8, 4e11, 2000, 2e25, 4.55, 1.1e27, ME)}});
    // H: melting line at 86 GPa is 12.8 * 86 + 2424 = 3524.8 K; clamp points at 74.25 GPa (line 3374.4 K) and
    // 73.75 GPa (line 3368 K)
    cs.push_back(lcase{"integrate_layer H core in hcp-liquid no halving", +1, 0, 0, 2e-3, PS_IN, true,
                       {{0.99e26, 1.01e26}, {1.195e8, 1.205e8}, {8.5995e11, 8.6005e11}, {3523.4, 3524.0}, {1e25, 2e25},
                        {11.8, 12.2}, {1.0765e26, 1.0785e26}, {6.3e26, 6.5e26}},
                       {P8(1e26, 1.2e8, 7.425e11, 3374.334, 1e25, 11.5, 1.078e26, 6.4e26),
                        P8(1e26, 1.2e8, 7.375e11, 3367.99, 1e25, 11.5, 1.078e26, 6.4e26)}});
    // I: at 105.6666667 GPa line1 is 12.8 P + 2424 = 3776.533 K, so g0 = T - 3776.533 K
    cs.push_back(lcase{"integrate_layer I core out liquid-hcp corner no bracket", -1, 0, 1, 2e-3, PS_OUT, true,
                       {{5.399e26, 5.401e26}, {1.199e8, 1.201e8}, {1.05666e12, 1.056674e12}, {3784.05, 3784.25}, {1e25, 2e25},
                        {11.8, 12.2}, {5.4779e26, 5.4781e26}, {6.399e26, 6.401e26}},
                       {},
                       {P8(5.4e26, 1.2e8, 1.0566667e12, 3784.158, 1e25, 12.0, 5.478e26, 6.4e26)}});
    cs.push_back(lcase{"integrate_layer J mantle in Ol surface retry P stop", +1, 1, 2, 1e-11, PS_IN, false,
                       {{5.79e27, 5.81e27}, {6.25e8, 6.35e8}, {0.95e10, 1.05e10}, {1580, 1620}, {0.8e26, 1.2e26}, {3.2, 3.4},
                        {5.96e27, 5.98e27}, {5.93e27, 6.03e27}},
                       {P8(5.8e27, 6.3e8, 1e10, 1600, 1e26, 3.3, 5.97e27, ME)}});
    cs.push_back(lcase{"integrate_layer K mantle out Brg P stop", -1, 1, 5, 1e-11, 4.2e11, false,
                       {{0.98e27, 1.02e27}, {5.45e8, 5.55e8}, {3.9e11, 4.1e11}, {1950, 2050}, {5e23, 2e24}, {4.45, 4.65},
                        {1.15e27, 1.17e27}, {5.93e27, 6.03e27}},
                       {P8(1e27, 5.5e8, 4e11, 2000, 1e24, 4.55, 1.1e27, ME)}});
    return cs;
}

aad::verify::io_spec<NA> make_spec(const lcase& c) {
    aad::verify::io_spec<NA> sp{c.name, {}, {}, {}, {}};
    for (int i = 0; i < NA; ++i) {
        sp.io[i] = (i >= 8);
        sp.domain[i] = (i >= 8) ? range{0, 1} : range{c.d[i].lo / U[i], c.d[i].hi / U[i]};
    }
    auto scale = [](pt p) { for (int i = 0; i < 8; ++i) p[i] /= U[i]; return p; };
    sp.v1_points.push_back(scale(centre(c)));
    for (const auto& p : c.v1x) sp.v1_points.push_back(scale(p));
    for (const auto& p : c.v23) sp.v23_points.push_back(scale(p));
    return sp;
}

auto forward_at(const lcase& c) {
    return [dir = c.dir, layer = c.layer, ph = c.phase0, ps = c.ps, tol = c.tol](
               auto& m0, auto& r, auto& P, auto& T, auto& h0, auto& rho0, auto& me, auto& Mtot, auto& om, auto& orr,
               auto& oP, auto& oT) {
        using S = std::remove_reference_t<decltype(m0)>;
        const S y0[3] = {S(U[1]) * r, S(U[2]) * P, S(U[3]) * T};
        S o[4];
        aad::scalar_t<S> ctl[4];
        integrate_layer(S(U[0]) * m0, y0, S(U[4]) * h0, S(U[5]) * rho0, S(U[6]) * me, S(U[7]) * Mtot, S(ps), S(tol), dir,
                        layer, ph, o, ctl);
        om = S(1.0 / U[8]) * o[0];
        orr = S(1.0 / U[9]) * o[1];
        oP = S(1.0 / U[10]) * o[2];
        oT = S(1.0 / U[11]) * o[3];
    };
}

auto adjoint_at(const lcase& c) {
    return [dir = c.dir, layer = c.layer, ph = c.phase0, ps = c.ps, tol = c.tol](auto&... a) {
        aad::ad<double>* s[NA] = {&a...};
        aad::ad<double> m0(U[0] * s[0]->v), h0(U[4] * s[4]->v), rho0(U[5] * s[5]->v), me(U[6] * s[6]->v),
            Mtot(U[7] * s[7]->v);
        aad::ad<double> y0[3], o[4];
        for (int k = 0; k < 3; ++k) y0[k].v = U[1 + k] * s[1 + k]->v;
        for (int k = 0; k < 4; ++k) o[k].a = s[8 + k]->a / U[8 + k];
        double ctl[4];
        integrate_layer_adj(m0, y0, h0, rho0, me, Mtot, ps, tol, dir, layer, ph, o, ctl);
        s[0]->a += U[0] * m0.a;
        for (int k = 0; k < 3; ++k) s[1 + k]->a += U[1 + k] * y0[k].a;
        s[4]->a += U[4] * h0.a;
        s[5]->a += U[5] * rho0.a;
        s[6]->a += U[6] * me.a;
        s[7]->a += U[7] * Mtot.a;
        for (int k = 0; k < 4; ++k) {
            s[8 + k]->v = o[k].v / U[8 + k];
            s[8 + k]->a = o[k].a;
        }
    };
}

}  // namespace

TEST_CASE("V1 finite difference: integrate_layer") {
    for (const auto& c : make_cases()) {
        if (c.v1) ::aad::verify::v1_io(make_spec(c), forward_at(c), adjoint_at(c));
    }
}
TEST_CASE("V2 dot-product: integrate_layer") {
    for (const auto& c : make_cases()) ::aad::verify::v2_io(make_spec(c), forward_at(c), adjoint_at(c));
}
TEST_CASE("V3 contract: integrate_layer") {
    for (const auto& c : make_cases()) ::aad::verify::v3_io(make_spec(c), forward_at(c), adjoint_at(c));
}
