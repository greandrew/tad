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
// P microbar, T K), h0 (g), rho0 (g/cm^3), m_end and Mtot (g) differentiated; P_stop, ode_tol, dir, layer and phase0 are
// R7, fixed per case in the wrapper lambdas; ctl is the non-differentiated output (DESIGN §4, R7), not checked. Four
// differentiated outputs, so the `_io` drivers run on a flat argument list: 0 m0, 1-3 y0, 4 h0, 5 rho0, 6 m_end, 7 Mtot
// (pure inputs), 8-11 out = (m, r, P, T) (output slots, io mask true; written once, never read: pre-state ignored,
// domain [0, 1] arbitrary, adjoint 0 on exit).
// Units: every argument and output in a power-of-two unit U per case (exact rescaling), so V1's relative criterion
// judges derivatives of order one; domains and points are declared in cgs and divided by U in make_spec.
// Cases: short layer segments (tens of steps). One golden MAGRATHEA segment that stays in one phase (mantle Si PPv,
// inside-out, test_integrate_layer.cpp primal row 77, at ode_tol 1e-12); an inside-out Fe hcp core segment; mantle
// segments crossing each mantle phase-boundary formula of the crossing step: Si PPv (q = 6, outside-in Brg -> PPv), Brg
// (q = 5, the quadratic term cTT; outside-in Rwd -> Brg and inside-out Brg -> Rwd), Rwd (q = 4, outside-in Wds -> Rwd)
// and Wds (q = 3, outside-in Ol -> Wds, which then also crosses into Rwd). Every random point of a mantle crossing case
// crosses; across the points the crossing runs both with and without the halving do-while (the crossing step longer /
// not longer than ME ode_tol), the chord and the Newton test on the step fraction. The boundary position is
// differentiated (a continuous function of the inputs), so a crossing is not a kink.
// ode_tol of the crossing cases is 1e-11. The derivative is taken at the executed step sequence (the forward's
// contract), so V1's difference quotient also sees the omitted response of the step control, which grows with ode_tol.
// The crossing step is at most ME ode_tol long, so its chord divides by a boundary-function difference g1 - g0 of only
// 1e2-1e4 ulps of the function's terms at ode_tol <= 1e-12, and the tangent of f<double> carries that rounding (it
// differs from the tangent of f<long double>, which agrees with V1's difference quotient, by up to 1e-5 relative at
// 1e-12 and 2e-4 at 1e-14 on the core melting line). 1e-11 keeps both below V1's resolution on the mantle boundaries.
// The core melting line (layer-0 formula, both binding lines) is crossed at the V2/V3 points of the core case only:
// there the omitted step-control response alone is 3e4-1.5e5 ode_tol relative (measured against f<long double>'s
// tangent), and with the rounding term the sum stays near 1.4e-6 at every ode_tol from 3e-12 to 1e-10, at V1's
// resolution; V2 checks the adjoint against f<dual>, which drops the same dependence (test_evolve_step.cpp precedent
// for retries). The random points of the core case stay in Fe hcp (at least 80 K below the melting line at the end).
// Not covered: the failure exits (no phase, a fixed step failing below hmax/10, a right-hand side not finite at the
// smallest step) set every output to NaN, a constant; the retry after GSL_EBADFUNC halves the step on values, and a
// non-finite right-hand side leaves non-finite values in the reverse sweep of the callee (test_evolve_step.cpp precedent).
// The P_stop exit ends the integration at a grid point chosen by the step control (a loop-count kink for V1).
namespace {

constexpr int NA = 12;
using pt = std::array<double, NA>;

struct lcase {
    const char* name;
    int dir;
    int layer;
    int phase0;
    double P_stop;
    double tol;
    double U[NA];
    aad::verify::range dom[8];   // cgs domains of the eight inputs
    std::vector<pt> v1;          // cgs, outputs 0
    std::vector<pt> v23;         // cgs, outputs 0
};

// A cgs point: (m0, r, P, T, h0, rho0, m_end, Mtot); output slots 0.
pt P8(double m0, double r, double P, double T, double h0, double rho0, double m_end, double Mtot) {
    return pt{m0, r, P, T, h0, rho0, m_end, Mtot, 0, 0, 0, 0};
}

std::vector<lcase> make_cases() {
    std::vector<lcase> cs;
    // golden segment: mantle, Si PPv throughout
    cs.push_back(lcase{"integrate_layer mantle PPv in", +1, 1, 6, 1e5, 1e-12,
                       {0x1p90, 0x1p28, 0x1p40, 0x1p9, 0x1p77, 0x1p3, 0x1p90, 0x1p92, 0x1p90, 0x1p28, 0x1p40, 0x1p9},
                       {{1.1215e27, 1.1235e27}, {2.74e8, 2.77e8}, {1.58e12, 1.62e12}, {420.0, 500.0}, {1.1e23, 1.4e23},
                        {5.6, 5.9}, {1.1237e27, 1.1241e27}, {5.5e27, 5.7e27}},
                       {P8(1.1227736e27, 275642000.75224197, 1597890242263.7283, 457.25394462927494, 1.2310070383013952e23,
                           5.7601749411686614, 1.1238963736e27, 5.613868e27)},
                       {}});
    // core, inside-out: Fe hcp at the random points (V1); across the melting line (the crossing's layer-0 formula,
    // binding line 13.7 P + 2328 at the first two V2/V3 points, 12.8 P + 2424 (line1) at the third, near 100 GPa)
    cs.push_back(lcase{"integrate_layer core hcp in", +1, 0, 0, 1e5, 1e-11,
                       {0x1p89, 0x1p27, 0x1p41, 0x1p12, 0x1p80, 0x1p4, 0x1p89, 0x1p92, 0x1p89, 0x1p27, 0x1p41, 0x1p12},
                       {{4.9e26, 5.1e26}, {1.45e8, 1.55e8}, {2.0e12, 2.05e12}, {4900.0, 4950.0}, {5e23, 1.5e24},
                        {12.5, 13.5}, {5.3e26, 5.35e26}, {5.8e27, 6.2e27}},
                       {},
                       {P8(5.0e26, 1.5e8, 2.02e12, 5020.0, 1e24, 13.0, 5.95e26, 6e27),
                        P8(4.95e26, 1.0e8, 2.03e12, 5010.0, 1e24, 13.0, 5.28e26, 6e27),
                        P8(1.5e27, 2.95e8, 1.005e12, 3700.0, 1e24, 11.5, 1.64e27, 6e27)}});
    // mantle, outside-in: Brg -> Si PPv (q = 6)
    cs.push_back(lcase{"integrate_layer mantle Brg->PPv out", -1, 1, 5, 1e15, 1e-11,
                       {0x1p91, 0x1p28, 0x1p40, 0x1p9, 0x1p80, 0x1p3, 0x1p91, 0x1p92, 0x1p91, 0x1p28, 0x1p40, 0x1p9},
                       {{3.4e27, 3.6e27}, {2.9e8, 3.1e8}, {1.08e12, 1.11e12}, {420.0, 500.0}, {1e24, 3e24},
                        {5.0, 6.0}, {3.7e27, 3.75e27}, {5.5e27, 5.7e27}},
                       {},
                       {}});
    // mantle, outside-in: Rwd -> Brg (q = 5, quadratic boundary)
    cs.push_back(lcase{"integrate_layer mantle Rwd->Brg out", -1, 1, 4, 1e15, 1e-11,
                       {0x1p89, 0x1p29, 0x1p38, 0x1p9, 0x1p80, 0x1p2, 0x1p90, 0x1p92, 0x1p90, 0x1p29, 0x1p38, 0x1p9},
                       {{5.8e26, 6.2e26}, {5.6e8, 5.8e8}, {2.28e11, 2.33e11}, {420.0, 500.0}, {1e24, 3e24},
                        {3.8, 4.2}, {7.4e26, 7.6e26}, {5.8e27, 6.2e27}},
                       {},
                       {}});
    // mantle, inside-out: Brg -> Rwd (q = 5)
    cs.push_back(lcase{"integrate_layer mantle Brg->Rwd in", +1, 1, 5, 1e5, 1e-11,
                       {0x1p92, 0x1p29, 0x1p38, 0x1p9, 0x1p80, 0x1p2, 0x1p92, 0x1p92, 0x1p92, 0x1p29, 0x1p38, 0x1p9},
                       {{5.28e27, 5.32e27}, {5.6e8, 5.8e8}, {2.43e11, 2.46e11}, {420.0, 500.0}, {1e24, 3e24},
                        {4.0, 4.5}, {5.36e27, 5.38e27}, {5.8e27, 6.2e27}},
                       {},
                       {}});
    // mantle, outside-in: Wds -> Rwd (q = 4)
    cs.push_back(lcase{"integrate_layer mantle Wds->Rwd out", -1, 1, 3, 1e15, 1e-11,
                       {0x1p89, 0x1p29, 0x1p37, 0x1p9, 0x1p80, 0x1p2, 0x1p89, 0x1p92, 0x1p89, 0x1p29, 0x1p37, 0x1p9},
                       {{3.8e26, 4.2e26}, {5.9e8, 6.1e8}, {1.1e11, 1.13e11}, {420.0, 500.0}, {1e24, 3e24},
                        {3.6, 4.0}, {5.4e26, 5.6e26}, {5.8e27, 6.2e27}},
                       {},
                       {}});
    // mantle, outside-in: Ol -> Wds (q = 3), then Wds -> Rwd
    cs.push_back(lcase{"integrate_layer mantle Ol->Wds out", -1, 1, 2, 1e15, 1e-11,
                       {0x1p88, 0x1p29, 0x1p36, 0x1p9, 0x1p80, 0x1p2, 0x1p89, 0x1p92, 0x1p89, 0x1p29, 0x1p36, 0x1p9},
                       {{2.8e26, 3.2e26}, {6.0e8, 6.2e8}, {9.8e10, 1.01e11}, {420.0, 500.0}, {1e24, 3e24},
                        {3.3, 3.6}, {4.4e26, 4.6e26}, {5.8e27, 6.2e27}},
                       {},
                       {}});
    return cs;
}

aad::verify::io_spec<NA> make_spec(const lcase& c) {
    aad::verify::io_spec<NA> sp{c.name, {}, {}, {}, {}};
    for (int i = 0; i < NA; ++i) {
        sp.io[i] = (i >= 8);
        sp.domain[i] = (i >= 8) ? aad::verify::range{0.0, 1.0} : aad::verify::range{c.dom[i].lo / c.U[i], c.dom[i].hi / c.U[i]};
    }
    auto scale = [&](pt p) { for (int i = 0; i < 8; ++i) p[i] /= c.U[i]; return p; };
    for (const auto& p : c.v1) sp.v1_points.push_back(scale(p));
    for (const auto& p : c.v23) sp.v23_points.push_back(scale(p));
    return sp;
}

auto forward_at(const lcase& c) {
    return [c](auto& m0, auto& r, auto& P, auto& T, auto& h0, auto& rho0, auto& me, auto& Mt, auto& om, auto& orr, auto& oP,
               auto& oT) {
        using S = std::remove_reference_t<decltype(m0)>;
        const S y0[3] = {S(c.U[1]) * r, S(c.U[2]) * P, S(c.U[3]) * T};
        S o[4];
        aad::scalar_t<S> ctl[4];
        integrate_layer(S(c.U[0]) * m0, y0, S(c.U[4]) * h0, S(c.U[5]) * rho0, S(c.U[6]) * me, S(c.U[7]) * Mt, S(c.P_stop),
                        S(c.tol), c.dir, c.layer, c.phase0, o, ctl);
        om = S(1.0 / c.U[8]) * o[0];
        orr = S(1.0 / c.U[9]) * o[1];
        oP = S(1.0 / c.U[10]) * o[2];
        oT = S(1.0 / c.U[11]) * o[3];
    };
}

auto adjoint_at(const lcase& c) {
    return [c](auto&... a) {
        aad::ad<double>* s[NA] = {&a...};
        aad::ad<double> m0(c.U[0] * s[0]->v), h0(c.U[4] * s[4]->v), rho0(c.U[5] * s[5]->v), me(c.U[6] * s[6]->v),
            Mt(c.U[7] * s[7]->v);
        aad::ad<double> y0[3], o[4];
        for (int i = 0; i < 3; ++i) y0[i].v = c.U[1 + i] * s[1 + i]->v;
        for (int i = 0; i < 4; ++i) o[i].a = s[8 + i]->a / c.U[8 + i];
        double ctl[4];
        integrate_layer_adj(m0, y0, h0, rho0, me, Mt, c.P_stop, c.tol, c.dir, c.layer, c.phase0, o, ctl);
        s[0]->a += c.U[0] * m0.a;
        for (int i = 0; i < 3; ++i) s[1 + i]->a += c.U[1 + i] * y0[i].a;
        s[4]->a += c.U[4] * h0.a;
        s[5]->a += c.U[5] * rho0.a;
        s[6]->a += c.U[6] * me.a;
        s[7]->a += c.U[7] * Mt.a;
        for (int i = 0; i < 4; ++i) {
            s[8 + i]->v = o[i].v / c.U[8 + i];
            s[8 + i]->a = o[i].a;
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
