// tests/adjoint/test_evolve_step.cpp — V1/V2/V3 for evolve_step (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierC/evolve_step.hpp"
#include "src/adjoint/evolve_step_adj.hpp"

#include <array>
#include <deque>
#include <string>
#include <type_traits>
#include <vector>

// evolve_step(t0, y0[3], h, t1, dydt_in[3], reuse, rho_guess, Mtot, eps_rel, dir, phase, y[3], dydt_out[3], t, h_next,
// status) -> rho: t0, y0 = (r cm, P microbar, T K), h, t1 (g), dydt_in = dy/dm, rho_guess (g/cm^3) and Mtot (g)
// differentiated; reuse, eps_rel, dir and phase are R7, fixed per case in the wrapper lambdas; h_next and status are
// non-differentiated outputs (DESIGN §4, R7), not checked. Eight differentiated outputs, so the `_io` drivers run on a
// flat argument list: 0 t0, 1-3 y0, 4 h, 5 t1, 6-8 dydt_in, 9 rho_guess, 10 Mtot (pure inputs), 11-13 y,
// 14-16 dydt_out, 17 t, 18 the returned density (output slots, io mask true; written once, never read by the caller:
// pre-state ignored, domain [0, 1] arbitrary, adjoint 0 on exit).
// Units (test_rkf45_step.cpp): every argument and output in a power-of-two unit U (exact rescaling): t0, t1, t 2^90,
// h 2^83, r 2^28, P 2^40, T 2^10, dr/dm 2^-63, dP/dm 2^-50, dT/dm 2^-80, Mtot 2^92, rho 1 — the same unit for y0 and y
// and for dydt_in and dydt_out. Domains and hand points are declared in cgs and divided by U in make_spec; the adjoint
// wrapper multiplies input values by U, output seeds by 1/U, and reports input adjoints times U, output values / U.
// Control paths. The step-size control runs on values and is not differentiated (DESIGN §4): after a rejection the
// retried step is a constant, so the finite difference of a retried step sees the control's response to the inputs
// (d hn / dx through the error estimate) that the derivative omits by design. The cases therefore split into
//   A accept (reuse = 1): dydt_in random, h in [5e20, 2e21], eps_rel 1e-6: the first attempt is accepted (the
//     error, dominated by the dydt_in mismatch, is ~1e-2 of the tolerance), no clip (t1 - t0 >= 5e26);
//   B accept (reuse = 0): start derivative from hydro_rhs, h in [5e23, 2e24], eps_rel 1e-8: first attempt accepted;
//   C clip (reuse = 0): t0 in [2e27, 2.0005e27], t1 in [2.0015e27, 2.0025e27], h in [5e24, 2e25]: the step is clipped
//     to t1 - t0 (final step, t = t1) and accepted;
//   D retry (reuse = 1): dydt_in random, h in [5e24, 2e25], eps_rel 1e-8: the first attempt is rejected (hn = 0.2 h)
//     and retried one or more times with constant steps;
//   E clip + retry (reuse = 1): C's interval with D's derivative: clipped first attempt rejected, unclipped retries.
// A, B, C run V1, V2, V3 (every predicate far from its threshold at the random points: the error ratio is <= 0.1 or
// so against the 1.1 rejection threshold, and |h - (t1 - t0)| >= 5e23 >> 10 FD steps of t0, t1, h, <= 1.3e23);
// D and E run V2 and V3 only (same execution path by construction; V1 would measure the omitted control response).
// Hand points: C's V1 list has one point each side of the clip threshold, |h - (t1 - t0)| = 2e23 (>= 10 FD steps);
// its V2/V3 list has the tie h == t1 - t0 exactly (powers of two: t0 = 2^91, t1 = 2^91 + 2^81, h = 2^81; the forward
// does not clip at the tie). A, B and C each have a V1 point at rho_guess = -1 (MAGRATHEA's default start; a start
// flip only, test_eos_density.cpp). Fe liquid's random guesses start at 3.5, as Brg's do in test_eos_density.cpp:
// a guess of 0.77 at P = 3.5e12 does not converge (eos_density returns NaN, the badfunc exit). Not covered: the badfunc exits (a non-finite right-hand side; the callees' reverse
// statements then evaluate non-finite partials times a zero seed, so no V2/V3 comparison is possible — the primal
// tests cover them) and the failure exit (a step shrunk below one ulp of t; its differentiated statements are the
// accept path's, only h_next and status differ). Geometry and per-phase P, T, rho_guess ranges as in
// test_rkf45_step.cpp: every stage time stays below Mtot (outside-in needs Mtot - x > 0), r in [2e8, 4e8].
namespace {

constexpr int NA = 19;
using pt = std::array<double, NA>;

constexpr double U[NA] = {0x1p90, 0x1p28, 0x1p40, 0x1p10, 0x1p83, 0x1p90, 0x1p-63, 0x1p-50, 0x1p-80, 1.0,
                          0x1p92, 0x1p28, 0x1p40, 0x1p10, 0x1p-63, 0x1p-50, 0x1p-80, 0x1p90, 1.0};

struct ecase {
    const char* name;
    int dir;
    int phase;
    int reuse;
    double eps_rel;
    bool run_v1;
    double t0_lo, t0_hi, h_lo, h_hi, t1_lo, t1_hi, P_lo, P_hi, T_lo, T_hi, g_lo, g_hi;
    std::vector<pt> v1;    // cgs, outputs 0
    std::vector<pt> v23;   // cgs, outputs 0
};

// A cgs point: (t0, r, P, T, h, t1, kr, kP, kT, rho_guess, Mtot); output slots 0.
pt P11(double t0, double r, double P, double T, double h, double t1, double kr, double kP, double kT, double g,
       double M) {
    return pt{t0, r, P, T, h, t1, kr, kP, kT, g, M, 0, 0, 0, 0, 0, 0, 0, 0};
}

std::vector<ecase> make_cases() {
    static std::deque<std::string> names;   // stable storage for the case names
    struct phs { int id; const char* nm; double P_lo, P_hi, T_lo, T_hi, g_lo, g_hi, P_pt, T_pt; };
    const phs phases[] = {{0, "0 Fe hcp", 1e12, 8e12, 300.0, 3500.0, -1.0, 20.0, 4.4e12, 1500.0},
                          {1, "1 Fe liquid", 1e12, 4e12, 300.0, 5000.0, 3.5, 20.0, 1.9e12, 650.0},
                          {2, "2 Fo", 1e12, 4.3e12, 300.0, 4000.0, -1.0, 7.0, 2.2e12, 1500.0},
                          {5, "5 Brg", 1e12, 6.3e12, 300.0, 4000.0, 3.5, 8.5, 4.2e12, 1500.0},
                          {6, "6 PPv", 1e12, 6.5e12, 300.0, 4000.0, -1.0, 9.0, 3.5e12, 1500.0}};
    auto name = [&](const char* kind, const phs& p, int dir) {
        names.push_back(std::string("evolve_step ") + kind + " " + p.nm + (dir > 0 ? " in" : " out"));
        return names.back().c_str();
    };
    std::vector<ecase> cs;
    for (int dir : {+1, -1}) {
        const double s = double(dir);
        for (const auto& p : phases) {
            cs.push_back(ecase{name("A accept reuse", p, dir), dir, p.id, 1, 1e-6, true, 1e27, 2e27, 5e20, 2e21,
                               2.5e27, 3.5e27, p.P_lo, p.P_hi, p.T_lo, p.T_hi, p.g_lo, p.g_hi,
                               {P11(2e27, 3e8, p.P_pt, p.T_pt, 1e21, 3e27, s * 1e-19, -s * 3e-15, -s * 1e-24, -1.0,
                                    5e27)},
                               {}});
            cs.push_back(ecase{name("B accept start", p, dir), dir, p.id, 0, 1e-8, true, 1e27, 2e27, 5e23, 2e24,
                               2.5e27, 3.5e27, p.P_lo, p.P_hi, p.T_lo, p.T_hi, p.g_lo, p.g_hi,
                               {P11(2e27, 3e8, p.P_pt, p.T_pt, 1e24, 3e27, 0, 0, 0, -1.0, 5e27)}, {}});
            cs.push_back(ecase{name("C clip", p, dir), dir, p.id, 0, 1e-8, true, 2e27, 2.0005e27, 5e24, 2e25,
                               2.0015e27, 2.0025e27, p.P_lo, p.P_hi, p.T_lo, p.T_hi, p.g_lo, p.g_hi,
                               {P11(2e27, 3e8, p.P_pt, p.T_pt, 2.2e24, 2.002e27, 0, 0, 0, -1.0, 5e27),
                                P11(2e27, 3e8, p.P_pt, p.T_pt, 1.8e24, 2.002e27, 0, 0, 0, -1.0, 5e27)},
                               {P11(0x1p91, 3e8, p.P_pt, p.T_pt, 0x1p81, 0x1p91 + 0x1p81, 0, 0, 0, -1.0, 5e27)}});
            cs.push_back(ecase{name("D retry", p, dir), dir, p.id, 1, 1e-8, false, 1e27, 2e27, 5e24, 2e25, 2.5e27,
                               3.5e27, p.P_lo, p.P_hi, p.T_lo, p.T_hi, p.g_lo, p.g_hi, {}, {}});
            cs.push_back(ecase{name("E clip retry", p, dir), dir, p.id, 1, 1e-8, false, 2e27, 2.0005e27, 5e24, 2e25,
                               2.0015e27, 2.0025e27, p.P_lo, p.P_hi, p.T_lo, p.T_hi, p.g_lo, p.g_hi, {}, {}});
        }
    }
    return cs;
}

aad::verify::io_spec<NA> make_spec(const ecase& c) {
    const double s = double(c.dir);
    auto sgn = [&](double lo, double hi) { return s > 0 ? aad::verify::range{lo, hi} : aad::verify::range{-hi, -lo}; };
    const aad::verify::range cgs[NA] = {{c.t0_lo, c.t0_hi}, {2e8, 4e8}, {c.P_lo, c.P_hi}, {c.T_lo, c.T_hi},
                                        {c.h_lo, c.h_hi}, {c.t1_lo, c.t1_hi},
                                        sgn(3e-20, 6e-19), sgn(-1.7e-14, -2e-16), sgn(-4e-24, -1e-25),
                                        {c.g_lo, c.g_hi}, {4e27, 6e27},
                                        {0, 1}, {0, 1}, {0, 1}, {0, 1}, {0, 1}, {0, 1}, {0, 1}, {0, 1}};
    aad::verify::io_spec<NA> sp{c.name, {}, {}, {}, {}};
    for (int i = 0; i < NA; ++i) {
        sp.io[i] = (i >= 11);
        sp.domain[i] = (i >= 11) ? cgs[i] : aad::verify::range{cgs[i].lo / U[i], cgs[i].hi / U[i]};
    }
    auto scale = [](pt p) { for (int i = 0; i < 11; ++i) p[i] /= U[i]; return p; };
    for (const auto& p : c.v1) sp.v1_points.push_back(scale(p));
    for (const auto& p : c.v23) sp.v23_points.push_back(scale(p));
    return sp;
}

// Forward on double / long double / dual: unscale the inputs, call, rescale the outputs.
auto forward_at(const ecase& c) {
    return [dir = c.dir, ph = c.phase, reuse = c.reuse, eps = c.eps_rel](
               auto& t0, auto& r, auto& P, auto& T, auto& h, auto& t1, auto& kr, auto& kP, auto& kT, auto& g,
               auto& Mtot, auto& o0, auto& o1, auto& o2, auto& d0, auto& d1, auto& d2, auto& tt, auto& rho) {
        using S = std::remove_reference_t<decltype(t0)>;
        const S y0[3] = {S(U[1]) * r, S(U[2]) * P, S(U[3]) * T};
        const S din[3] = {S(U[6]) * kr, S(U[7]) * kP, S(U[8]) * kT};
        S y[3];
        S d[3];
        S t;
        aad::scalar_t<S> hn;
        int st;
        const S rh = evolve_step(S(U[0]) * t0, y0, S(U[4]) * h, S(U[5]) * t1, din, reuse, S(U[9]) * g,
                                 S(U[10]) * Mtot, S(eps), dir, ph, y, d, t, hn, st);
        o0 = S(1.0 / U[11]) * y[0];
        o1 = S(1.0 / U[12]) * y[1];
        o2 = S(1.0 / U[13]) * y[2];
        d0 = S(1.0 / U[14]) * d[0];
        d1 = S(1.0 / U[15]) * d[1];
        d2 = S(1.0 / U[16]) * d[2];
        tt = S(1.0 / U[17]) * t;
        rho = S(1.0 / U[18]) * rh;
    };
}

// Adjoint: the same unit changes on ad<double> (test code only): input values times U, output seeds times 1/U;
// input adjoints accumulate times U, output values reported times 1/U, output adjoints (0 on exit) copied back.
auto adjoint_at(const ecase& c) {
    return [dir = c.dir, ph = c.phase, reuse = c.reuse, eps = c.eps_rel](auto&... a) {
        aad::ad<double>* s[NA] = {&a...};
        aad::ad<double> t0(U[0] * s[0]->v), h(U[4] * s[4]->v), t1(U[5] * s[5]->v), g(U[9] * s[9]->v),
            Mtot(U[10] * s[10]->v);
        aad::ad<double> y0[3], din[3], y[3], d[3], t, out;
        for (int i = 0; i < 3; ++i) {
            y0[i].v = U[1 + i] * s[1 + i]->v;
            din[i].v = U[6 + i] * s[6 + i]->v;
            y[i].a = s[11 + i]->a / U[11 + i];
            d[i].a = s[14 + i]->a / U[14 + i];
        }
        t.a = s[17]->a / U[17];
        out.a = s[18]->a / U[18];
        double hn;
        int st;
        evolve_step_adj(t0, y0, h, t1, din, reuse, g, Mtot, eps, dir, ph, y, d, t, hn, st, out);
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
            s[14 + i]->v = d[i].v / U[14 + i];
            s[14 + i]->a = d[i].a;
        }
        s[17]->v = t.v / U[17];
        s[17]->a = t.a;
        s[18]->v = out.v / U[18];
        s[18]->a = out.a;
    };
}

}  // namespace

TEST_CASE("V1 finite difference: evolve_step") {
    for (const auto& c : make_cases())
        if (c.run_v1) ::aad::verify::v1_io(make_spec(c), forward_at(c), adjoint_at(c));
}
TEST_CASE("V2 dot-product: evolve_step") {
    for (const auto& c : make_cases()) ::aad::verify::v2_io(make_spec(c), forward_at(c), adjoint_at(c));
}
TEST_CASE("V3 contract: evolve_step") {
    for (const auto& c : make_cases()) ::aad::verify::v3_io(make_spec(c), forward_at(c), adjoint_at(c));
}
