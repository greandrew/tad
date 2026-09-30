// tests/adjoint/test_evolve_step.cpp — V1/V2/V3 for evolve_step (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierC/evolve_step.hpp"
#include "src/adjoint/evolve_step_adj.hpp"

#include <array>
#include <type_traits>
#include <vector>

// evolve_step(t0, y0[3], h, t1, dydt_in[3], reuse, rho_guess, Mtot, eps_rel, dir, phase, y[3], dydt_out[3], t, h_next,
// status) -> rho: t0, y0 = (r cm, P microbar, T K), h, t1 (g), dydt_in = dy/dm, rho_guess (g/cm^3), Mtot (g)
// differentiated; reuse, dir, phase (control integers) and eps_rel (R7 constant) are fixed per case in the wrapper
// lambdas; h_next and status are non-differentiated outputs (DESIGN §4, R7), not checked.
// Flat argument list for the `_io` drivers: 0 t0, 1-3 y0, 4 h, 5 t1, 6-8 dydt_in, 9 rho_guess, 10 Mtot (pure inputs),
// 11-13 y, 14-16 dydt_out, 17 t, 18 the returned density (output slots, io mask true; written once, never read by the
// caller: pre-state ignored, domain [0, 1] arbitrary, adjoint 0 on exit). Cases on the in-loop GSL_EBADFUNC path leave
// the failed attempt's derivative (NaN) in dydt_out, so there slots 14-16 are not exposed (io false, left untouched by
// both wrappers, derivative 0 both ways) and y, t and the density are checked.
// Units as test_rkf45_step.cpp: every argument and output in a power-of-two unit U (exact rescaling, the forward's
// arithmetic unchanged): t0, t1, t 2^90, h 2^83, r 2^28, P 2^40, T 2^10, dr/dm 2^-63, dP/dm 2^-50, dT/dm 2^-80, Mtot
// 2^92, rho 1. Domains and hand points are declared in cgs and divided by U in make_spec.
// Paths and branches. Random points of each case stay on one path with every predicate far (>> 10h) from flipping:
// start derivative computed (reuse 0) or reused (reuse 1); the final-step clip taken (t1 - t0 in [2e24, 4e24] < h in
// [6e24, 2e25]) or not (t1 >= 3.5e27 > t0 + h); the first attempt accepted; the start derivative not finite (P0 < 0: the
// density is NaN, the step returns y0, dydt_in, t0 and the guess); the first attempt not finite (a stage pressure below
// 0). First-attempt acceptance: with the start derivative computed (reuse 0), h <= 4e24 at MAGRATHEA's eps_rel = 1e-12
// gives an error ratio orders of magnitude below GSL's 1.1. A reused dydt_in drawn at random is not the state's
// derivative, so the embedded error is about h |dydt_in - f| / 360 and GSL retries down to ~1e-8 of the step: the reuse 1
// cases therefore run at eps_rel = 1e-2 (error ratio <= ~1e-2 at h <= 4e24), or at 1e-12 with h in [1e14, 5e14]
// (ratio <= ~2e-2) where their hand points are golden reuse 1 retries. A retry's step length is the control's value, not
// differentiated (DESIGN §4): the long-double difference quotient would include d(h_retry)/dx, so retried steps are
// V2/V3 points only — golden MAGRATHEA states (tests/primal/test_evolve_step.cpp) that retry (rows with accepted step
// < h: L79, L83, L88 by line in that file; also run with the start derivative recomputed in the reuse 0 cases) or
// clip (L68, L72) or do neither (L29, L35). The GSL_FAILURE exit (a retry that no longer moves t) differs from acceptance only in h_next and
// status, which carry no derivative. Switches inside the callees (eos_density's start test and Newton count) move the
// result below V1's resolution (test_eos_density.cpp, test_rkf45_step.cpp). V1 hand points: the default start
// rho_guess = -1. V2/V3 hand points: the golden states, and on the start-failure case r0 = 0, where the density is
// finite and k1 is not (the other operand of the finiteness guard).
namespace {

constexpr int NA = 19;
using pt = std::array<double, NA>;

constexpr double U[NA] = {0x1p90,  0x1p28,  0x1p40, 0x1p10, 0x1p83,  0x1p90, 0x1p-63, 0x1p-50, 0x1p-80, 1.0,
                          0x1p92,  0x1p28,  0x1p40, 0x1p10, 0x1p-63, 0x1p-50, 0x1p-80, 0x1p90, 1.0};

constexpr double tight = 1e-12;   // MAGRATHEA's tightened ODE tolerance
constexpr double loose = 1e-2;    // accepts a random (inconsistent) reused start derivative at h <= 4e24

struct ecase {
    const char* name;
    int dir;
    int phase;
    int reuse;
    double eps_rel;
    bool expose_d;                     // dydt_out slots checked (false on the in-loop GSL_EBADFUNC path)
    aad::verify::range dom[11];         // cgs domains of the 11 inputs
    std::vector<pt> v1;                 // cgs, outputs 0
    std::vector<pt> v23;                // cgs, outputs 0
};

// A cgs point: (t0, r, P, T, h, t1, dr, dP, dT, rho_guess, Mtot); output slots 0.
pt P11(double t0, double r, double P, double T, double h, double t1, double kr, double kP, double kT, double g, double M) {
    return pt{t0, r, P, T, h, t1, kr, kP, kT, g, M, 0, 0, 0, 0, 0, 0, 0, 0};
}
// A golden row of tests/primal/test_evolve_step.cpp (dir, phase, t0, h, y0[3], t1, dydt_in[3], reuse, rho_guess, Mtot).
pt G(double, double, double t0, double h, double r, double P, double T, double t1, double kr, double kP, double kT,
     double, double g, double M) {
    return P11(t0, r, P, T, h, t1, kr, kP, kT, g, M);
}

using R = aad::verify::range;
// k1 domains carrying the sign of the physical derivative (dir = +1: dr/dm > 0, dP/dm < 0, dT/dm < 0; -1 the opposite)
R kr(int dir) { return dir > 0 ? R{3e-20, 6e-19} : R{-6e-19, -3e-20}; }
R kP(int dir) { return dir > 0 ? R{-1.7e-14, -2e-16} : R{2e-16, 1.7e-14}; }
R kT(int dir) { return dir > 0 ? R{-4e-24, -1e-25} : R{1e-25, 4e-24}; }

std::vector<ecase> make_cases() {
    // golden MAGRATHEA states, by line in tests/primal/test_evolve_step.cpp
    const pt L29 = G(-1, 6, 4.0420735151161345e+27, 1.7775608629044053e+25, 339993716.82941842, 1426902234306.2112,
                     446.75690871664864, 4.2104009999999996e+27, 0, 0, 0, 0, 5.635582294265296, 5.9722e+27);
    const pt L35 = G(-1, 6, 3.9400013370080401e+27, 2.8130409945922008e+25, 404820102.85405755, 1179381898499.3149,
                     428.43572052582078, 4.7562212606999992e+27, 0, 0, 0, 0, 5.4364266077845329, 6.5153715899999997e+27);
    const pt L68 = G(1, 0, 3.5730021631274732e+26, 8.7278759671730451e+24, 182206655.00858736, 3198112045368.2109,
                     559.70134844679626, 3.6253694189305118e+26, 0, 0, 0, 0, 13.761898658278769, 5.6735900000000001e+27);
    const pt L72 = G(-1, 5, 3.3106170112420926e+27, 3.2096546880245221e+25, 415998201.28183621, 1068383250748.4167,
                     419.8164197178981, 3.3298749393702395e+27, 0, 0, 0, 0, 5.3097255373858179, 6.2708099999999999e+27);
    const pt L79 = G(1, 0, 2.693382134897313e+25, 5.420278345276144e+24, 76416716.946329683, 3847283145865.8237,
                     588.14779620516492, 1.134718e+27, 9.4956986485328355e-19, -4.194791701725082e-15,
                     -1.8446132287640558e-25, 1, 14.351141999461531, 5.6735900000000001e+27);
    const pt L83 = G(-1, 5, 1.7242038253797393e+27, 4.0913176532654876e+26, 541311055.77118766, 409515981262.56738,
                     360.12647353495777, 4.4209210499999997e+27, -5.7973123476167334e-20, 2.8123260846107295e-16,
                     3.0098943490875156e-26, 1, 4.6845690154279591, 6.2708099999999999e+27);
    const pt L88 = G(1, 0, 4.5527928847814368e+26, 8.8367981319587013e+25, 196892480.82544759, 3284256539416.6787,
                     558.68180930994242, 1.3030743179999999e+27, 1.4827621496099042e-19, -1.6088934963051668e-15,
                     -7.8621008023279015e-26, 1, 13.843961489882188, 6.5153715899999997e+27);
    std::vector<ecase> cs;
    // accepted, no clip, start derivative computed; golden: a final-step clip (L68), retries (L79, L88; k1 recomputed)
    cs.push_back(ecase{"evolve_step accept reuse0 Fe hcp in", +1, 0, 0, tight, true,
                       {{1e27, 3e27}, {2e8, 4e8}, {1e12, 8e12}, {300, 3500}, {1e24, 4e24}, {3.5e27, 3.9e27},
                        kr(+1), kP(+1), kT(+1), {-1, 20}, {4e27, 6e27}},
                       {P11(2e27, 3e8, 4.4e12, 1500, 3e24, 3.7e27, 1e-19, -3e-15, -1e-24, -1.0, 5e27)},
                       {L68, L79, L88}});
    // accepted, no clip, start derivative computed; golden: a final-step clip (L72), retries (L83; k1 recomputed)
    cs.push_back(ecase{"evolve_step accept reuse0 Brg out", -1, 5, 0, tight, true,
                       {{1e27, 3e27}, {2e8, 4e8}, {1e12, 6.3e12}, {300, 4000}, {1e24, 4e24}, {3.5e27, 3.9e27},
                        kr(-1), kP(-1), kT(-1), {3.5, 8.5}, {4e27, 6e27}},
                       {P11(2e27, 3e8, 1.2e12, 427, 3e24, 3.7e27, -2e-19, 3e-15, 1e-24, -1.0, 5e27)},
                       {L72, L83}});
    // final-step clip, start derivative computed; golden: no clip (L29, L35)
    cs.push_back(ecase{"evolve_step clip reuse0 PPv out", -1, 6, 0, tight, true,
                       {{2e27, 2.001e27}, {2e8, 4e8}, {1e12, 6.5e12}, {300, 4000}, {6e24, 2e25}, {2.004e27, 2.005e27},
                        kr(-1), kP(-1), kT(-1), {-1, 9}, {4e27, 6e27}},
                       {P11(2.0005e27, 3e8, 3.5e12, 1500, 1e25, 2.0045e27, -1e-19, 3e-15, 1e-24, -1.0, 5e27)},
                       {L29, L35}});
    // accepted, no clip, start derivative reused (loose tolerance: a random dydt_in is accepted)
    cs.push_back(ecase{"evolve_step accept reuse1 Brg out", -1, 5, 1, loose, true,
                       {{1e27, 3e27}, {2e8, 4e8}, {1e12, 6.3e12}, {300, 4000}, {1e24, 4e24}, {3.5e27, 3.9e27},
                        kr(-1), kP(-1), kT(-1), {3.5, 8.5}, {4e27, 6e27}},
                       {P11(2e27, 3e8, 1.2e12, 427, 3e24, 3.7e27, -2e-19, 3e-15, 1e-24, -1.0, 5e27)},
                       {}});
    // final-step clip, start derivative reused (loose tolerance)
    cs.push_back(ecase{"evolve_step clip reuse1 Fe hcp in", +1, 0, 1, loose, true,
                       {{2e27, 2.001e27}, {2e8, 4e8}, {1e12, 8e12}, {300, 3500}, {6e24, 2e25}, {2.004e27, 2.005e27},
                        kr(+1), kP(+1), kT(+1), {-1, 20}, {4e27, 6e27}},
                       {P11(2.0005e27, 3e8, 4.4e12, 1500, 1e25, 2.0045e27, 1e-19, -3e-15, -1e-24, -1.0, 5e27)},
                       {}});
    // start derivative reused at MAGRATHEA's tolerance: random points take short steps (accepted); golden: retries
    cs.push_back(ecase{"evolve_step retry reuse1 Fe hcp in", +1, 0, 1, tight, true,
                       {{1e27, 3e27}, {2e8, 4e8}, {1e12, 8e12}, {300, 3500}, {1e14, 5e14}, {3.5e27, 3.9e27},
                        kr(+1), kP(+1), kT(+1), {-1, 20}, {4e27, 6e27}},
                       {P11(2e27, 3e8, 4.4e12, 1500, 3e14, 3.7e27, 1e-19, -3e-15, -1e-24, -1.0, 5e27)},
                       {L79, L88}});
    cs.push_back(ecase{"evolve_step retry reuse1 Brg out", -1, 5, 1, tight, true,
                       {{1e27, 3e27}, {2e8, 4e8}, {1e12, 6.3e12}, {300, 4000}, {1e14, 5e14}, {3.5e27, 3.9e27},
                        kr(-1), kP(-1), kT(-1), {3.5, 8.5}, {4e27, 6e27}},
                       {P11(2e27, 3e8, 1.2e12, 427, 3e14, 3.7e27, -2e-19, 3e-15, 1e-24, -1.0, 5e27)},
                       {L83}});
    // start derivative not finite (P0 < 0: density NaN): y = y0, dydt_out = dydt_in, t = t0, density = guess;
    // V2/V3 also at r0 = 0 (density finite, dr/dm infinite: the guard's other operand, density returned)
    cs.push_back(ecase{"evolve_step start badfunc Fe hcp in", +1, 0, 0, tight, true,
                       {{1e27, 3e27}, {2e8, 4e8}, {-8e12, -1e12}, {300, 3500}, {1e24, 4e24}, {3.5e27, 3.9e27},
                        kr(+1), kP(+1), kT(+1), {1, 20}, {4e27, 6e27}},
                       {},
                       {P11(2e27, 0, 4.4e12, 1500, 3e24, 3.7e27, 1e-19, -3e-15, -1e-24, 14.0, 5e27)}});
    // first attempt not finite, start derivative reused: dP/dm so steep that stage 2's pressure is below 0
    cs.push_back(ecase{"evolve_step attempt badfunc reuse1 Fe hcp in", +1, 0, 1, tight, false,
                       {{1e27, 3e27}, {2e8, 4e8}, {1e12, 2e12}, {300, 3500}, {1e25, 2e25}, {3.5e27, 3.9e27},
                        kr(+1), {-2e-12, -1e-12}, kT(+1), {-1, 20}, {4e27, 6e27}},
                       {},
                       {}});
    // first attempt not finite, start derivative computed (finite): a step long enough to drive stage 2's P below 0
    cs.push_back(ecase{"evolve_step attempt badfunc reuse0 Fe hcp in", +1, 0, 0, tight, false,
                       {{1e27, 3e27}, {1e8, 2e8}, {1e12, 2e12}, {300, 3500}, {1e28, 2e28}, {3.5e28, 3.9e28},
                        kr(+1), kP(+1), kT(+1), {-1, 20}, {4e27, 6e27}},
                       {},
                       {}});
    return cs;
}

aad::verify::io_spec<NA> make_spec(const ecase& c) {
    aad::verify::io_spec<NA> sp{c.name, {}, {}, {}, {}};
    for (int i = 0; i < NA; ++i) {
        sp.io[i] = (i >= 11) && (c.expose_d || i < 14 || i > 16);
        sp.domain[i] = (i >= 11) ? R{0, 1} : R{c.dom[i].lo / U[i], c.dom[i].hi / U[i]};
    }
    auto scale = [](pt p) { for (int i = 0; i < 11; ++i) p[i] /= U[i]; return p; };
    for (const auto& p : c.v1) sp.v1_points.push_back(scale(p));
    for (const auto& p : c.v23) sp.v23_points.push_back(scale(p));
    return sp;
}

// Forward on double / long double / dual: unscale the inputs, call, rescale the outputs.
auto forward_at(const ecase& c) {
    return [dir = c.dir, ph = c.phase, reuse = c.reuse, eps_rel = c.eps_rel, xd = c.expose_d](
               auto& t0, auto& r, auto& P, auto& T, auto& h, auto& t1, auto& kr, auto& kP, auto& kT, auto& g,
               auto& Mtot, auto& o0, auto& o1, auto& o2, auto& d0, auto& d1, auto& d2, auto& tt, auto& rho) {
        using S = std::remove_reference_t<decltype(t0)>;
        const S y0[3] = {S(U[1]) * r, S(U[2]) * P, S(U[3]) * T};
        const S din[3] = {S(U[6]) * kr, S(U[7]) * kP, S(U[8]) * kT};
        S y[3];
        S d[3];
        S t;
        aad::scalar_t<S> hn;
        int status = -1;
        const S rh = evolve_step(S(U[0]) * t0, y0, S(U[4]) * h, S(U[5]) * t1, din, reuse, S(U[9]) * g, S(U[10]) * Mtot,
                                 S(eps_rel), dir, ph, y, d, t, hn, status);
        o0 = S(1.0 / U[11]) * y[0];
        o1 = S(1.0 / U[12]) * y[1];
        o2 = S(1.0 / U[13]) * y[2];
        if (xd) {
            d0 = S(1.0 / U[14]) * d[0];
            d1 = S(1.0 / U[15]) * d[1];
            d2 = S(1.0 / U[16]) * d[2];
        }
        tt = S(1.0 / U[17]) * t;
        rho = S(1.0 / U[18]) * rh;
    };
}

// Adjoint: the same unit changes on ad<double> (test code only): input values times U, output seeds times 1/U;
// input adjoints accumulate times U, output values reported times 1/U, output adjoints (0 on exit) copied back.
auto adjoint_at(const ecase& c) {
    return [dir = c.dir, ph = c.phase, reuse = c.reuse, eps_rel = c.eps_rel, xd = c.expose_d](auto&... a) {
        aad::ad<double>* s[NA] = {&a...};
        aad::ad<double> t0(U[0] * s[0]->v), h(U[4] * s[4]->v), t1(U[5] * s[5]->v), g(U[9] * s[9]->v),
            Mtot(U[10] * s[10]->v);
        aad::ad<double> y0[3], din[3], y[3], d[3], t, out;
        for (int i = 0; i < 3; ++i) {
            y0[i].v = U[1 + i] * s[1 + i]->v;
            din[i].v = U[6 + i] * s[6 + i]->v;
            y[i].a = s[11 + i]->a / U[11 + i];
            d[i].a = xd ? s[14 + i]->a / U[14 + i] : 0.0;
        }
        t.a = s[17]->a / U[17];
        out.a = s[18]->a / U[18];
        double hn = 0.0;
        int status = -1;
        evolve_step_adj(t0, y0, h, t1, din, reuse, g, Mtot, eps_rel, dir, ph, y, d, t, hn, status, out);
        s[0]->a += U[0] * t0.a;
        s[4]->a += U[4] * h.a;
        s[5]->a += U[5] * t1.a;
        s[9]->a += U[9] * g.a;
        s[10]->a += U[10] * Mtot.a;
        for (int i = 0; i < 3; ++i) {
            s[1 + i]->a += U[1 + i] * y0[i].a;
            s[6 + i]->a += U[6 + i] * din[i].a;
            s[11 + i]->v = y[i].v / U[11 + i];
            s[11 + i]->a = y[i].a;
            if (xd) {
                s[14 + i]->v = d[i].v / U[14 + i];
                s[14 + i]->a = d[i].a;
            }
        }
        s[17]->v = t.v / U[17];
        s[17]->a = t.a;
        s[18]->v = out.v / U[18];
        s[18]->a = out.a;
    };
}

}  // namespace

TEST_CASE("V1 finite difference: evolve_step") {
    for (const auto& c : make_cases()) ::aad::verify::v1_io(make_spec(c), forward_at(c), adjoint_at(c));
}
TEST_CASE("V2 dot-product: evolve_step") {
    for (const auto& c : make_cases()) ::aad::verify::v2_io(make_spec(c), forward_at(c), adjoint_at(c));
}
TEST_CASE("V3 contract: evolve_step") {
    for (const auto& c : make_cases()) ::aad::verify::v3_io(make_spec(c), forward_at(c), adjoint_at(c));
}
