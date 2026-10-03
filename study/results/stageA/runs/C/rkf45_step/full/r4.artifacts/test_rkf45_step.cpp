// tests/adjoint/test_rkf45_step.cpp — V1/V2/V3 for rkf45_step (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierC/rkf45_step.hpp"
#include "src/adjoint/rkf45_step_adj.hpp"

#include <array>
#include <type_traits>
#include <vector>

// rkf45_step(t, h, y[3], k1[3], Mtot, rho_guess, dir, phase, y1[3], err[3], dydt_out[3]) -> rho: t, h, y, k1, Mtot and
// rho_guess differentiated; dir and phase are R7 control integers, fixed per case in the wrapper lambdas; err is a
// non-differentiated output (DESIGN §4, R7), not checked by the drivers. Seven outputs, so the `_io` drivers are used
// with a flat argument list: 0 t, 1 h, 2-4 y = (r, P, T), 5-7 k1, 8 Mtot, 9 rho_guess (pure inputs), 10-12 y1,
// 13-15 dydt_out, 16 the returned density (output slots, io mask true; their pre-state is ignored, domain [0, 1]).
// Units: in cgs the arguments span 1e-25 (dT/dm) to 6e27 (Mtot), so with O(1) direction and seed vectors V2 would
// see only the k1 directions and V1's floor of 1 would make most checks vacuous. The wrappers therefore pass every
// argument and output in a power-of-two unit (exact rescaling both ways): mass (t, h, Mtot) in UM = 2^90 g, r in
// UR = 2^28 cm, P in UP = 2^40 microbar, T in UT = 2^10 K, k1 and dydt_out in UR/UM, UP/UM, UT/UM, densities in
// g/cm^3. The adjoint wrapper converts values and seeds into cgs, calls rkf45_step_adj on fresh ad<double> locals,
// and adds the unit-converted adjoints into the driver's slots (so V3's accumulation check sees the adjoint's own
// accumulation, input adjoints add, output adjoints come back 0).
// Branches: dir is an R7 integer (both arms are separate cases, no kink). rkf45_step's own branches are the six
// finiteness tests of the stage densities: their false arm is reached only when a stage density is NaN, which makes
// every later stage and every output NaN (not comparable by V1-V3), so every point is kept on the converging path
// (all b_k true). The value-dependent switches inside the stages are hydro_rhs's (eos_density's start, limiter and
// recorded count, below V1 resolution per test_eos_density.cpp; eos_dTdm's r < 1 and eos_density's below_P0 are
// outside these domains). Domains per phase: T, rho_guess as in test_hydro_rhs.cpp (eos_density's converging box),
// P in [0.2, ~0.8 P_max] UP, so that the stage states y + h * sum(b k) (|h k| <= 2^-10 * 20 UP ~ 2e10 microbar) stay
// inside that box; r in [0.75, 1.5] UR (2e8-4e8 cm), t in [0.8, 2.4] UM, Mtot in [3.25, 4.8] UM (Mtot - t > 0.8 UM),
// h in [2^-13, 2^-10] UM (1.5e23-1.2e24 g); k1 in [-3, 3] x [-20, 20] x [-3, 3] (the stage derivatives' range in
// these units; rkf45_step takes k1 as an independent input). Hand points: rho_guess = -1 (default start) and a guess
// >= 0.5 per case in V1; V2/V3 add domain corners (smallest P and T, largest h) and rho_guess = 0.5 exactly where
// eos_density converges from it (Fe hcp, PPv).
namespace {

constexpr double UM = 0x1p90;
constexpr double UR = 0x1p28;
constexpr double UP = 0x1p40;
constexpr double UT = 0x1p10;

using pt = std::array<double, 17>;

struct rcase {
    const char* name;
    int dir;
    int phase;
    double P_hi, g_lo, g_hi, g_v1;
    bool half_guess;
};

const rcase cases[] = {
    {"rkf45_step 0 Fe hcp in", +1, 0, 6.5, -1.0, 20.0, 14.0, true},
    {"rkf45_step 0 Fe hcp out", -1, 0, 6.5, -1.0, 20.0, 14.0, true},
    {"rkf45_step 1 Fe liquid in", +1, 1, 3.3, -1.0, 20.0, 9.0, false},
    {"rkf45_step 1 Fe liquid out", -1, 1, 3.3, -1.0, 20.0, 9.0, false},
    {"rkf45_step 2 Fo in", +1, 2, 3.5, -1.0, 7.0, 5.0, false},
    {"rkf45_step 2 Fo out", -1, 2, 3.5, -1.0, 7.0, 5.0, false},
    {"rkf45_step 3 Wds in", +1, 3, 4.4, -1.0, 7.5, 7.0, false},
    {"rkf45_step 3 Wds out", -1, 3, 4.4, -1.0, 7.5, 7.0, false},
    {"rkf45_step 4 Rwd in", +1, 4, 4.4, -1.0, 7.5, 4.6, false},
    {"rkf45_step 4 Rwd out", -1, 4, 4.4, -1.0, 7.5, 4.6, false},
    {"rkf45_step 5 Brg in", +1, 5, 5.0, 3.5, 8.5, 5.4, false},
    {"rkf45_step 5 Brg out", -1, 5, 5.0, 3.5, 8.5, 5.4, false},
    {"rkf45_step 6 PPv in", +1, 6, 5.1, -1.0, 9.0, 5.5, true},
    {"rkf45_step 6 PPv out", -1, 6, 5.1, -1.0, 9.0, 5.5, true},
};

// (t, h, r, P, T, k1r, k1P, k1T, Mtot, rho_guess), k1 signed as the physical derivatives of the case's direction.
pt at(const rcase& c, double t, double h, double r, double P, double T, double g) {
    const double s = double(c.dir);
    return {t, h, r, P, T, s * 0.7, -s * 3.0, -s * 0.4, 4.0, g, 0, 0, 0, 0, 0, 0, 0};
}

aad::verify::io_spec<17> make_spec(const rcase& c) {
    aad::verify::io_spec<17> s{c.name,
                               {false, false, false, false, false, false, false, false, false, false,
                                true, true, true, true, true, true, true},
                               {{0.8, 2.4}, {0x1p-13, 0x1p-10}, {0.75, 1.5}, {0.2, c.P_hi}, {0.3, 3.9},
                                {-3.0, 3.0}, {-20.0, 20.0}, {-3.0, 3.0}, {3.25, 4.8}, {c.g_lo, c.g_hi},
                                {0.0, 1.0}, {0.0, 1.0}, {0.0, 1.0}, {0.0, 1.0}, {0.0, 1.0}, {0.0, 1.0}, {0.0, 1.0}},
                               {},
                               {}};
    s.v1_points.push_back(at(c, 1.6, 0x1p-11, 1.1, 0.5 * c.P_hi, 0.8, c.g_lo < 0.0 ? -1.0 : c.g_lo));
    s.v1_points.push_back(at(c, 2.0, 0x1p-12, 0.9, 0.3 * c.P_hi, 1.5, c.g_v1));
    s.v23_points.push_back(at(c, 0.8, 0x1p-10, 0.75, 0.2, 0.3, c.g_lo < 0.0 ? -1.0 : c.g_lo));
    s.v23_points.push_back(at(c, 2.4, 0x1p-10, 1.5, c.P_hi, 3.9, c.g_v1));
    if (c.half_guess) s.v23_points.push_back(at(c, 1.2, 0x1p-11, 1.2, 0.4 * c.P_hi, 1.0, 0.5));
    return s;
}

// Forward on double / long double / dual: convert to cgs, pack the arrays, call, unpack in units.
auto forward_at(const rcase& c) {
    return [dir = c.dir, ph = c.phase](auto& t, auto& h, auto& r, auto& P, auto& T, auto& kr, auto& kP, auto& kT,
                                       auto& Mtot, auto& g, auto& y1r, auto& y1P, auto& y1T, auto& dr, auto& dP,
                                       auto& dT, auto& rho) {
        using S = std::remove_reference_t<decltype(t)>;
        const S y[3] = {S(UR) * r, S(UP) * P, S(UT) * T};
        const S k1[3] = {S(UR / UM) * kr, S(UP / UM) * kP, S(UT / UM) * kT};
        S y1[3];
        aad::scalar_t<S> err[3];
        S d[3];
        const S rh = rkf45_step(S(UM) * t, S(UM) * h, y, k1, S(UM) * Mtot, g, dir, ph, y1, err, d);
        y1r = y1[0] / S(UR);
        y1P = y1[1] / S(UP);
        y1T = y1[2] / S(UT);
        dr = d[0] / S(UR / UM);
        dP = d[1] / S(UP / UM);
        dT = d[2] / S(UT / UM);
        rho = rh;
    };
}

// Adjoint: fresh ad<double> locals in cgs (value converted, adjoint 0 for inputs, converted seed for outputs); after
// the call each input's cgs adjoint times its unit is added to the driver's slot, each output slot gets its value in
// units and its remaining (cgs) adjoint divided by its unit.
auto adjoint_at(const rcase& c) {
    return [dir = c.dir, ph = c.phase](aad::ad<double>& t, aad::ad<double>& h, aad::ad<double>& r,
                                       aad::ad<double>& P, aad::ad<double>& T, aad::ad<double>& kr,
                                       aad::ad<double>& kP, aad::ad<double>& kT, aad::ad<double>& Mtot,
                                       aad::ad<double>& g, aad::ad<double>& y1r, aad::ad<double>& y1P,
                                       aad::ad<double>& y1T, aad::ad<double>& dr, aad::ad<double>& dP,
                                       aad::ad<double>& dT, aad::ad<double>& rho) {
        aad::ad<double> tc(UM * t.v), hc(UM * h.v), Mc(UM * Mtot.v), gc(g.v);
        aad::ad<double> y[3] = {aad::ad<double>(UR * r.v), aad::ad<double>(UP * P.v), aad::ad<double>(UT * T.v)};
        aad::ad<double> k1[3] = {aad::ad<double>(UR / UM * kr.v), aad::ad<double>(UP / UM * kP.v),
                                 aad::ad<double>(UT / UM * kT.v)};
        aad::ad<double> y1[3];
        aad::ad<double> d[3];
        aad::ad<double> out;
        double err[3];
        y1[0].a = y1r.a / UR;
        y1[1].a = y1P.a / UP;
        y1[2].a = y1T.a / UT;
        d[0].a = dr.a / (UR / UM);
        d[1].a = dP.a / (UP / UM);
        d[2].a = dT.a / (UT / UM);
        out.a = rho.a;
        rkf45_step_adj(tc, hc, y, k1, Mc, gc, dir, ph, y1, err, d, out);
        t.a += UM * tc.a;
        h.a += UM * hc.a;
        r.a += UR * y[0].a;
        P.a += UP * y[1].a;
        T.a += UT * y[2].a;
        kr.a += (UR / UM) * k1[0].a;
        kP.a += (UP / UM) * k1[1].a;
        kT.a += (UT / UM) * k1[2].a;
        Mtot.a += UM * Mc.a;
        g.a += gc.a;
        y1r.v = y1[0].v / UR;  y1r.a = UR * y1[0].a;
        y1P.v = y1[1].v / UP;  y1P.a = UP * y1[1].a;
        y1T.v = y1[2].v / UT;  y1T.a = UT * y1[2].a;
        dr.v = d[0].v / (UR / UM);  dr.a = (UR / UM) * d[0].a;
        dP.v = d[1].v / (UP / UM);  dP.a = (UP / UM) * d[1].a;
        dT.v = d[2].v / (UT / UM);  dT.a = (UT / UM) * d[2].a;
        rho.v = out.v;  rho.a = out.a;
    };
}

}  // namespace

TEST_CASE("V1 finite difference: rkf45_step") {
    for (const auto& c : cases) ::aad::verify::v1_io(make_spec(c), forward_at(c), adjoint_at(c));
}
TEST_CASE("V2 dot-product: rkf45_step") {
    for (const auto& c : cases) ::aad::verify::v2_io(make_spec(c), forward_at(c), adjoint_at(c));
}
TEST_CASE("V3 contract: rkf45_step") {
    for (const auto& c : cases) ::aad::verify::v3_io(make_spec(c), forward_at(c), adjoint_at(c));
}
