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

// rkf45_step(t, h, y[3], k1[3], Mtot, rho_guess, dir, phase, y1[3], err[3], dydt_out[3]) -> g: t, h, y, k1, Mtot and
// rho_guess differentiated; dir and phase are R7 control integers, fixed per case in the wrapper lambdas; err is a
// non-differentiated output (DESIGN §4, R7), not checked by V1-V3 (the wrappers discard it).
// Seven outputs, so the `_io` drivers are used with a flat argument list: 0 t, 1 h, 2-4 y = (r, P, T), 5-7 k1,
// 8 Mtot, 9 rho_guess (pure inputs), 10-12 y1, 13-15 dydt_out, 16 the returned density (output slots, io mask true).
// The output slots are written once and never read: pre-state ignored (domain [0, 1] arbitrary), adjoint 0 on exit.
// Units: in cgs the arguments span 1e-25 (dT/dm) to 1e27 (g), so the harness's floor of 1 would make most checks
// vacuous and V2's dot product would see only the largest partials. Every argument and output is therefore passed in
// a power-of-two unit (exact rescaling): t, Mtot in 2^90 / 2^92 g, h in 2^83 g, r in 2^28 or 2^29 cm, P in 2^41 or
// 2^39 microbar, T in 2^11 K, k1 and dydt_out in the matching derivative units (2^-64 cm/g, 2^-50 or 2^-52
// microbar/g, 2^-82 K/g); y1 in y's units; rho_guess and the density in g/cm^3. The wrappers multiply each argument
// by its unit on entry and divide outputs by theirs; the adjoint wrapper converts seeds and adjoints the same way.
// Branches: dir is an R7 integer (both arms are separate cases). rkf45_step's own branches are the six
// magrathea_finite(rho_k) tests; their not-finite arm is reached only when a stage's density inversion fails, which
// leaves NaN in y1 / dydt_out (the forward's documented failure signal), so it has no finite output to check: every
// point here is on the finite arm. The value-dependent switches of the callees (hydro_rhs -> eos_density's start at
// rho_guess < 0.5, its limiter and recorded Newton count, below V1 resolution; eos_dTdm's r < 1, never reached at
// planetary radii; debye3's switches, continuous to rounding) are covered by their own tests; here rho_guess = -1
// (default start) is a V1 and V2/V3 point and rho_guess = 0.5 (on eos_density's switch) a V2/V3 point.
// Domains: planetary interior (inside-out core phases 0/1 at r ~ 3e8 cm, outside-in mantle phases 2/5 at r ~ 5.5e8
// cm), P and T inside each phase's eos_density domain (test_hydro_rhs.cpp), k1 around the true right-hand side,
// h ~ 1e25 g (a 0.2 % change of r and P per step), so all seven stage evaluations converge at every point. Hand
// points use the exact k1 = hydro_rhs(t, y) of the point.
namespace {

using pt = std::array<double, 17>;
using aad::verify::range;

struct rcase {
    const char* name;
    int dir;
    int phase;
    double U[10];       // units of the ten inputs (the outputs use U[2..7] and 1 for the density)
    range dom[10];      // input domains in those units
    std::vector<std::array<double, 5>> hand;   // (t, h, r, P, T) in units; k1 computed exactly; Mtot mid-domain
    std::vector<double> g_v1;                  // rho_guess values of the V1 hand points
    std::vector<double> g_v23;                 // rho_guess values of the V2/V3 hand points
};

const rcase cases[] = {
    {"rkf45_step 0 Fe hcp in", +1, 0,
     {0x1p90, 0x1p83, 0x1p28, 0x1p41, 0x1p11, 0x1p-64, 0x1p-50, 0x1p-82, 0x1p92, 1.0},
     {{0.8, 1.6}, {0.4, 1.0}, {0.95, 1.3}, {0.9, 1.8}, {1.0, 1.9}, {0.75, 2.0}, {-2.2, -0.45}, {-3.0, -0.5},
      {0.9, 1.2}, {-1.0, 20.0}},
     {{1.2, 0.8, 1.1, 1.4, 1.5}, {0.9, 0.5, 1.0, 1.7, 1.2}},
     {13.0, -1.0},
     {13.0, -1.0, 0.5}},
    {"rkf45_step 1 Fe liquid in", +1, 1,
     {0x1p90, 0x1p83, 0x1p28, 0x1p41, 0x1p11, 0x1p-64, 0x1p-50, 0x1p-82, 0x1p92, 1.0},
     {{0.8, 1.6}, {0.4, 1.0}, {0.95, 1.3}, {0.9, 1.8}, {1.5, 2.4}, {0.75, 2.2}, {-2.2, -0.45}, {-4.0, -0.5},
      {0.9, 1.2}, {-1.0, 20.0}},
     {{1.2, 0.8, 1.1, 1.4, 2.0}, {1.5, 0.6, 1.25, 1.0, 1.6}},
     {11.0, -1.0},
     {11.0, -1.0, 0.5}},
    {"rkf45_step 2 Fo out", -1, 2,
     {0x1p90, 0x1p83, 0x1p29, 0x1p39, 0x1p11, 0x1p-64, 0x1p-52, 0x1p-82, 0x1p92, 1.0},
     {{0.8, 1.6}, {0.4, 1.0}, {0.95, 1.1}, {0.6, 1.8}, {0.75, 1.2}, {-2.2, -0.6}, {0.4, 2.2}, {0.3, 4.0},
      {1.02, 1.2}, {-1.0, 7.0}},
     {{1.2, 0.8, 1.0, 1.1, 1.0}, {0.9, 0.5, 1.05, 1.6, 0.8}},
     {3.5, -1.0},
     {3.5, -1.0, 0.5}},
    {"rkf45_step 5 Brg out", -1, 5,
     {0x1p90, 0x1p83, 0x1p29, 0x1p41, 0x1p11, 0x1p-64, 0x1p-52, 0x1p-82, 0x1p92, 1.0},
     {{0.8, 1.6}, {0.4, 1.0}, {0.9, 1.05}, {0.45, 0.9}, {1.0, 1.5}, {-2.0, -0.5}, {0.4, 2.2}, {0.2, 4.0},
      {1.02, 1.2}, {3.5, 8.5}},
     {{1.2, 0.8, 1.0, 0.6, 1.2}, {1.0, 0.5, 0.95, 0.8, 1.4}},
     {5.0, 8.0},
     {5.0, 3.5}},
};

// A hand point: (t, h, r, P, T) and Mtot mid-domain in units, k1 = hydro_rhs at (t, y) in cgs, then in units.
pt at(const rcase& c, const std::array<double, 5>& q, double g) {
    const double M = 0.5 * (c.dom[8].lo + c.dom[8].hi);
    const double y[3] = {q[2] * c.U[2], q[3] * c.U[3], q[4] * c.U[4]};
    double k[3];
    hydro_rhs(q[0] * c.U[0], y, M * c.U[8], g, c.dir, c.phase, k);
    return pt{q[0], q[1], q[2], q[3], q[4], k[0] / c.U[5], k[1] / c.U[6], k[2] / c.U[7], M, g,
              0, 0, 0, 0, 0, 0, 0};
}

aad::verify::io_spec<17> make_spec(const rcase& c) {
    aad::verify::io_spec<17> s{c.name,
                               {false, false, false, false, false, false, false, false, false, false,
                                true, true, true, true, true, true, true},
                               {},
                               {},
                               {}};
    for (int i = 0; i < 10; ++i) s.domain[i] = c.dom[i];
    for (int i = 10; i < 17; ++i) s.domain[i] = {0.0, 1.0};
    for (const auto& q : c.hand) {
        for (double g : c.g_v1) s.v1_points.push_back(at(c, q, g));
        for (double g : c.g_v23) s.v23_points.push_back(at(c, q, g));
    }
    return s;
}

// Forward on double / long double / dual: scale the arguments, pack y and k1, call, unpack the scaled outputs.
auto forward_at(const rcase& c) {
    return [&c](auto& t, auto& h, auto& r, auto& P, auto& T, auto& kr, auto& kP, auto& kT, auto& Mtot, auto& g,
                auto& o0, auto& o1, auto& o2, auto& d0, auto& d1, auto& d2, auto& rho) {
        using S = std::remove_reference_t<decltype(t)>;
        const S y[3] = {S(c.U[2]) * r, S(c.U[3]) * P, S(c.U[4]) * T};
        const S k1[3] = {S(c.U[5]) * kr, S(c.U[6]) * kP, S(c.U[7]) * kT};
        S y1[3];
        aad::scalar_t<S> err[3];
        S d[3];
        const S rh = rkf45_step(S(c.U[0]) * t, S(c.U[1]) * h, y, k1, S(c.U[8]) * Mtot, S(c.U[9]) * g, c.dir, c.phase,
                                y1, err, d);
        o0 = y1[0] / S(c.U[2]);
        o1 = y1[1] / S(c.U[3]);
        o2 = y1[2] / S(c.U[4]);
        d0 = d[0] / S(c.U[5]);
        d1 = d[1] / S(c.U[6]);
        d2 = d[2] / S(c.U[7]);
        rho = rh;
    };
}

// Adjoint: the same scaling on ad<double> (plain member writes; test code only). Input adjoints are accumulated
// in units (x̄_units += U · x̄_cgs); output seeds are converted (ȳ_cgs = ȳ_units / U), output values reported in units.
auto adjoint_at(const rcase& c) {
    return [&c](aad::ad<double>& t, aad::ad<double>& h, aad::ad<double>& r, aad::ad<double>& P, aad::ad<double>& T,
                aad::ad<double>& kr, aad::ad<double>& kP, aad::ad<double>& kT, aad::ad<double>& Mtot,
                aad::ad<double>& g, aad::ad<double>& o0, aad::ad<double>& o1, aad::ad<double>& o2,
                aad::ad<double>& d0, aad::ad<double>& d1, aad::ad<double>& d2, aad::ad<double>& rho) {
        aad::ad<double>* in[10] = {&t, &h, &r, &P, &T, &kr, &kP, &kT, &Mtot, &g};
        aad::ad<double> x[10];
        for (int i = 0; i < 10; ++i) x[i].v = c.U[i] * in[i]->v;
        aad::ad<double> y[3], k1[3], y1[3], d[3], out;
        for (int i = 0; i < 3; ++i) { y[i].v = x[2 + i].v; k1[i].v = x[5 + i].v; }
        aad::ad<double>* oy[3] = {&o0, &o1, &o2};
        aad::ad<double>* od[3] = {&d0, &d1, &d2};
        for (int i = 0; i < 3; ++i) { y1[i].a = oy[i]->a / c.U[2 + i]; d[i].a = od[i]->a / c.U[5 + i]; }
        out.a = rho.a;
        double err[3];
        rkf45_step_adj(x[0], x[1], y, k1, x[8], x[9], c.dir, c.phase, y1, err, d, out);
        for (int i = 0; i < 3; ++i) { x[2 + i].a = y[i].a; x[5 + i].a = k1[i].a; }
        for (int i = 0; i < 10; ++i) in[i]->a += c.U[i] * x[i].a;
        for (int i = 0; i < 3; ++i) {
            oy[i]->v = y1[i].v / c.U[2 + i];  oy[i]->a = y1[i].a * c.U[2 + i];
            od[i]->v = d[i].v / c.U[5 + i];   od[i]->a = d[i].a * c.U[5 + i];
        }
        rho.v = out.v;
        rho.a = out.a;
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
