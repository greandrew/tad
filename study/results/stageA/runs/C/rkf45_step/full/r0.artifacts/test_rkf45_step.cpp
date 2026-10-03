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

// rkf45_step(t, h, y[3], k1[3], Mtot, rho_guess, dir, phase, y1[3], err[3], dydt_out[3]) -> rho: t, h (g), y = (r cm,
// P microbar, T K), k1 = dy/dm at t, Mtot (g) and rho_guess (g/cm^3) differentiated; dir and phase are R7 control
// integers fixed per case in the wrapper lambdas; err is the non-differentiated output (DESIGN §4, R7), not checked.
// Seven differentiated outputs, so the `_io` drivers run on a flat argument list: 0 t, 1 h, 2-4 y, 5-7 k1, 8 Mtot,
// 9 rho_guess (pure inputs), 10-12 y1, 13-15 dydt_out, 16 the returned density (output slots, io mask true; written
// once, never read by the caller: pre-state ignored, domain [0, 1] arbitrary, adjoint 0 on exit).
// Units: in cgs the arguments span 1e-25 (dT/dm) to 6e27 (Mtot), so the wrappers express every argument and output in
// a power-of-two unit U (exact rescaling, the forward's arithmetic is unchanged): t 2^90, h 2^83, r 2^28, P 2^40,
// T 2^10, dr/dm 2^-63, dP/dm 2^-50, dT/dm 2^-80, Mtot 2^92, rho 1 — the same unit for y and y1 and for k1 and
// dydt_out. Scaled values are O(0.1-10), so V2's random tangent weights every argument alike (unscaled, <x̄,ẋ> would
// see only k1) and V1's scale max(1, |fd|, |f|/D_i) is not dominated by units. Domains and hand points below are
// declared in cgs and divided by U in make_spec; the adjoint wrapper multiplies input values by U, output seeds by
// 1/U, and reports input adjoints times U and output values times 1/U.
// Branches: the forward's only source-level switches are the six `magrathea_finite(rho_k)` guess updates; their
// else arms are taken only on a failed density, where every output is NaN (no V1-V3 comparison is possible; the
// primal tests cover them), so every point keeps all densities finite. Value-dependent switches inside the callees
// (eos_density's start rho_guess < 0.5, limiter and recorded Newton count; debye3) move the result by less than V1
// resolves (test_eos_density.cpp), so they are count flips, not kinks (DESIGN §9); eos_dTdm's r < 1 switch is far away
// (r >= 2e8 cm). Geometry: t in [1e27, 3e27], Mtot in [4e27, 6e27], h in [5e24, 2e25], so every stage time
// t + a h < Mtot (outside-in needs Mtot - x > 0); r in [2e8, 4e8]. The state change over the step, |k| h <= 2e-14 * 2e25
// = 4e11 microbar in P, stays inside each phase's converging P range (random P >= 1e12). k1 carries the sign of the
// physical derivative of each direction (dir = +1: dr/dm > 0, dP/dm < 0, dT/dm < 0; dir = -1 the opposite), with
// magnitudes spanning the geometry's range. P, T and rho_guess ranges follow test_eos_density.cpp per phase (Brg
// guesses from 3.5, its default start -1 as a hand point). Hand points: V1 the default start rho_guess = -1 (>= 10h
// from 0.5 and counting as a start flip only), k1 = 0 (Euler-free start), the smallest step; V2/V3 add rho_guess = 0.5
// exactly (on eos_density's start test) where the forward converges from it (Fe hcp, PPv).
namespace {

constexpr int NA = 17;
using pt = std::array<double, NA>;

constexpr double U[NA] = {0x1p90,  0x1p83,  0x1p28,  0x1p40, 0x1p10, 0x1p-63, 0x1p-50, 0x1p-80, 0x1p92,
                          1.0,     0x1p28,  0x1p40,  0x1p10, 0x1p-63, 0x1p-50, 0x1p-80, 1.0};

struct rcase {
    const char* name;
    int dir;
    int phase;
    double P_lo, P_hi, T_lo, T_hi, g_lo, g_hi;
    std::vector<pt> v1;    // cgs, outputs 0
    std::vector<pt> v23;   // cgs, outputs 0
};

// A cgs point: (t, h, r, P, T, k1r, k1P, k1T, Mtot, rho_guess); output slots 0.
pt P10(double t, double h, double r, double P, double T, double kr, double kP, double kT, double M, double g) {
    return pt{t, h, r, P, T, kr, kP, kT, M, g, 0, 0, 0, 0, 0, 0, 0};
}

// Both directions per phase; s = +1 inside-out, -1 outside-in sets the sign of the hand points' k1.
std::vector<rcase> make_cases() {
    std::vector<rcase> cs;
    for (int dir : {+1, -1}) {
        const double s = double(dir);
        cs.push_back(rcase{dir > 0 ? "rkf45_step 0 Fe hcp in" : "rkf45_step 0 Fe hcp out", dir, 0, 1e12, 8e12, 300.0,
                           3500.0, -1.0, 20.0,
                           {P10(2e27, 1e25, 3e8, 4.4e12, 1500.0, s * 1e-19, -s * 3e-15, -s * 1e-24, 5e27, -1.0),
                            P10(1.5e27, 5e24, 2.5e8, 2e12, 700.0, 0.0, 0.0, 0.0, 4.5e27, 14.8)},
                           {P10(2e27, 1e25, 3e8, 4.4e12, 609.0, s * 1e-19, -s * 3e-15, -s * 1e-24, 5e27, 0.5)}});
        cs.push_back(rcase{dir > 0 ? "rkf45_step 1 Fe liquid in" : "rkf45_step 1 Fe liquid out", dir, 1, 1e12, 4e12,
                           300.0, 5000.0, -1.0, 20.0,
                           {P10(2e27, 1e25, 3e8, 1.9e12, 650.0, s * 1e-19, -s * 3e-15, -s * 1e-24, 5e27, -1.0)},
                           {}});
        cs.push_back(rcase{dir > 0 ? "rkf45_step 2 Fo in" : "rkf45_step 2 Fo out", dir, 2, 1e12, 4.3e12, 300.0, 4000.0,
                           -1.0, 7.0,
                           {P10(2e27, 1e25, 3e8, 2.2e12, 1500.0, s * 2e-19, -s * 3e-15, -s * 1e-24, 5e27, -1.0)},
                           {}});
        cs.push_back(rcase{dir > 0 ? "rkf45_step 5 Brg in" : "rkf45_step 5 Brg out", dir, 5, 1e12, 6.3e12, 300.0,
                           4000.0, 3.5, 8.5,
                           {P10(2e27, 1e25, 3e8, 1.2e12, 427.0, s * 2e-19, -s * 3e-15, -s * 1e-24, 5e27, -1.0)},
                           {}});
        cs.push_back(rcase{dir > 0 ? "rkf45_step 6 PPv in" : "rkf45_step 6 PPv out", dir, 6, 1e12, 6.5e12, 300.0,
                           4000.0, -1.0, 9.0,
                           {P10(2e27, 1e25, 3e8, 3.5e12, 1500.0, s * 1e-19, -s * 3e-15, -s * 1e-24, 5e27, -1.0)},
                           {P10(2e27, 1e25, 3e8, 7e12, 300.0, s * 1e-19, -s * 3e-15, -s * 1e-24, 5e27, 0.5)}});
    }
    return cs;
}

aad::verify::io_spec<NA> make_spec(const rcase& c) {
    const double s = double(c.dir);
    auto sgn = [&](double lo, double hi) { return s > 0 ? aad::verify::range{lo, hi} : aad::verify::range{-hi, -lo}; };
    const aad::verify::range cgs[NA] = {{1e27, 3e27}, {5e24, 2e25}, {2e8, 4e8}, {c.P_lo, c.P_hi}, {c.T_lo, c.T_hi},
                                        sgn(3e-20, 6e-19), sgn(-1.7e-14, -2e-16), sgn(-4e-24, -1e-25),
                                        {4e27, 6e27}, {c.g_lo, c.g_hi},
                                        {0, 1}, {0, 1}, {0, 1}, {0, 1}, {0, 1}, {0, 1}, {0, 1}};
    aad::verify::io_spec<NA> sp{c.name, {}, {}, {}, {}};
    for (int i = 0; i < NA; ++i) {
        sp.io[i] = (i >= 10);
        sp.domain[i] = (i >= 10) ? cgs[i] : aad::verify::range{cgs[i].lo / U[i], cgs[i].hi / U[i]};
    }
    auto scale = [](pt p) { for (int i = 0; i < 10; ++i) p[i] /= U[i]; return p; };
    for (const auto& p : c.v1) sp.v1_points.push_back(scale(p));
    for (const auto& p : c.v23) sp.v23_points.push_back(scale(p));
    return sp;
}

// Forward on double / long double / dual: unscale the inputs, call, rescale the outputs.
auto forward_at(const rcase& c) {
    return [dir = c.dir, ph = c.phase](auto& t, auto& h, auto& r, auto& P, auto& T, auto& kr, auto& kP, auto& kT,
                                       auto& Mtot, auto& g, auto& o0, auto& o1, auto& o2, auto& d0, auto& d1, auto& d2,
                                       auto& rho) {
        using S = std::remove_reference_t<decltype(t)>;
        const S y[3] = {S(U[2]) * r, S(U[3]) * P, S(U[4]) * T};
        const S k1[3] = {S(U[5]) * kr, S(U[6]) * kP, S(U[7]) * kT};
        S y1[3];
        aad::scalar_t<S> err[3];
        S d[3];
        const S rh = rkf45_step(S(U[0]) * t, S(U[1]) * h, y, k1, S(U[8]) * Mtot, S(U[9]) * g, dir, ph, y1, err, d);
        o0 = S(1.0 / U[10]) * y1[0];
        o1 = S(1.0 / U[11]) * y1[1];
        o2 = S(1.0 / U[12]) * y1[2];
        d0 = S(1.0 / U[13]) * d[0];
        d1 = S(1.0 / U[14]) * d[1];
        d2 = S(1.0 / U[15]) * d[2];
        rho = S(1.0 / U[16]) * rh;
    };
}

// Adjoint: the same unit changes on ad<double> (test code only): input values times U, output seeds times 1/U;
// input adjoints accumulate times U, output values reported times 1/U, output adjoints (0 on exit) copied back.
auto adjoint_at(const rcase& c) {
    return [dir = c.dir, ph = c.phase](auto&... a) {
        aad::ad<double>* s[NA] = {&a...};
        aad::ad<double> t(U[0] * s[0]->v), h(U[1] * s[1]->v), Mtot(U[8] * s[8]->v), g(U[9] * s[9]->v);
        aad::ad<double> y[3], k1[3], y1[3], d[3], out;
        for (int i = 0; i < 3; ++i) {
            y[i].v = U[2 + i] * s[2 + i]->v;
            k1[i].v = U[5 + i] * s[5 + i]->v;
            y1[i].a = s[10 + i]->a / U[10 + i];
            d[i].a = s[13 + i]->a / U[13 + i];
        }
        out.a = s[16]->a / U[16];
        double err[3];
        rkf45_step_adj(t, h, y, k1, Mtot, g, dir, ph, y1, err, d, out);
        s[0]->a += U[0] * t.a;
        s[1]->a += U[1] * h.a;
        s[8]->a += U[8] * Mtot.a;
        s[9]->a += U[9] * g.a;
        for (int i = 0; i < 3; ++i) {
            s[2 + i]->a += U[2 + i] * y[i].a;
            s[5 + i]->a += U[5 + i] * k1[i].a;
            s[10 + i]->v = y1[i].v / U[10 + i];
            s[10 + i]->a = y1[i].a;
            s[13 + i]->v = d[i].v / U[13 + i];
            s[13 + i]->a = d[i].a;
        }
        s[16]->v = out.v / U[16];
        s[16]->a = out.a;
    };
}

}  // namespace

TEST_CASE("V1 finite difference: rkf45_step") {
    for (const auto& c : make_cases()) ::aad::verify::v1_io(make_spec(c), forward_at(c), adjoint_at(c));
}
TEST_CASE("V2 dot-product: rkf45_step") {
    for (const auto& c : make_cases()) ::aad::verify::v2_io(make_spec(c), forward_at(c), adjoint_at(c));
}
TEST_CASE("V3 contract: rkf45_step") {
    for (const auto& c : make_cases()) ::aad::verify::v3_io(make_spec(c), forward_at(c), adjoint_at(c));
}
