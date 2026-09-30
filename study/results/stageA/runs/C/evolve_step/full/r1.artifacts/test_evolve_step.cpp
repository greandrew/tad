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
// status) -> rho, host only. Differentiated: t0, h, t1 (g), y0 = (r cm, P microbar, T K), dydt_in = dy/dm, rho_guess
// (g/cm^3), Mtot (g). reuse, eps_rel, dir and phase are R7 (control integers / plain constant) fixed per case in the
// wrapper lambdas; h_next and status are the non-differentiated outputs (DESIGN §4, R7), not checked. Eight output slots,
// so the `_io` drivers run on a flat argument list: 0 t0, 1-3 y0, 4 h, 5 t1, 6-8 dydt_in, 9 rho_guess, 10 Mtot (pure
// inputs), 11-13 y, 14-16 dydt_out, 17 t, 18 the returned density (output slots, io mask true; written once, never read:
// pre-state ignored, domain [0, 1] arbitrary, adjoint 0 on exit).
// Units as in test_rkf45_step.cpp: every argument and output in a power-of-two unit U (exact rescaling): t0, t1, t 2^90,
// h 2^83, r 2^28, P 2^40, T 2^10, dr/dm 2^-63, dP/dm 2^-50, dT/dm 2^-80, Mtot 2^92, rho 1; domains and hand points are
// declared in cgs and divided by U in make_spec.
// Paths. V1 needs the recorded path (b_rhs, b_bad0, the attempt count n, bc, rj/rt) to be the same at x +- h. Every
// random point is accepted at the first attempt (n = 1) with its error ratio far from the control's thresholds (checked
// in development: no path change at any x +- h, the long-double reference included): reuse = 0 cases at eps_rel 1e-10
// with h in [5e24, 2e25]; reuse = 1 cases (dydt_in a free input, so the error estimate sees h (k1 - f)/360) at
// eps_rel 1e-3. A retried attempt runs with the control's step hn, which is not differentiated (DESIGN §4, R7) while
// the finite difference sees d hn / dx, and the GSL_FAILURE exit is decided by tn + hn != tn, which rounds differently
// on long double; so retries and failures are V2/V3 hand points (V2's tangent f<dual> takes hn from values too).
// Final-step clip (bc): "clip" cases put t1 - t0 in [2e24, 4e24] below h in [6e24, 2e25] (>= 1e24 from the kink,
// 10 h ~ 1.2e23 for t0 and t1); the others keep t1 >= t0 + h + 4.8e26. V2/V3 sit exactly on the kink h = t1 - t0 (exact in double).
// Hand points: V1 the start derivative not finite (reuse = 0, P < 0: status 2 before the loop, outputs are y0, dydt_in,
// t0 and rho_guess) and k1 = 0 with the default start rho_guess = -1 (reuse = 1); V2/V3 an 8x step h = 3e26 (reuse = 0,
// rejected and retried until accepted), a wrong start derivative dr/dm = 3e-17 (reuse = 1, retried until accepted), and
// dr/dm = 2e-3 with h at the ulp scale of t0 (reuse = 1): h = 2e11 fails at the first attempt, h = 3.2e11 after one
// retry (status 1). A non-finite attempt inside the loop (status 2 after rkf45_step) leaves NaN in dydt_out, so no
// V1-V3 comparison is possible there (a primal-only test case at the end covers the adjoint's forward sweep on it);
// every point keeps all densities finite. Value-dependent
// switches inside the callees (eos_density's start and Newton count, debye3) move the result below V1's resolution
// (test_eos_density.cpp, test_rkf45_step.cpp).
namespace {

constexpr int NA = 19;
using pt = std::array<double, NA>;

constexpr double U[NA] = {0x1p90, 0x1p28,  0x1p40,  0x1p10,  0x1p83, 0x1p90, 0x1p-63, 0x1p-50, 0x1p-80, 1.0,
                          0x1p92, 0x1p28,  0x1p40,  0x1p10,  0x1p-63, 0x1p-50, 0x1p-80, 0x1p90, 1.0};

struct ecase {
    const char* name;
    int dir;
    int phase;
    int reuse;
    double eps_rel;
    aad::verify::range dom[11];   // cgs
    std::vector<pt> v1;           // cgs, outputs 0
    std::vector<pt> v23;          // cgs, outputs 0
};

pt P11(double t0, double r, double P, double T, double h, double t1, double kr, double kP, double kT, double g, double M) {
    return pt{t0, r, P, T, h, t1, kr, kP, kT, g, M, 0, 0, 0, 0, 0, 0, 0, 0};
}

std::vector<ecase> make_cases() {
    std::vector<ecase> cs;
    for (int dir : {+1, -1}) {
        const double s = double(dir);
        auto sgn = [&](double lo, double hi) { return s > 0 ? aad::verify::range{lo, hi} : aad::verify::range{-hi, -lo}; };
        const aad::verify::range kr = sgn(3e-20, 6e-19), kP = sgn(-1.7e-14, -2e-16), kT = sgn(-4e-24, -1e-25);
        cs.push_back(ecase{dir > 0 ? "evolve_step reuse0 Fe hcp in" : "evolve_step reuse0 Fe hcp out", dir, 0, 0, 1e-10,
                           {{1e27, 3e27}, {2e8, 4e8}, {1e12, 8e12}, {300, 3500}, {5e24, 2e25}, {3.5e27, 3.9e27},
                            kr, kP, kT, {-1, 20}, {4e27, 6e27}},
                           {P11(2e27, 3e8, -1e12, 1500, 1e25, 3.7e27, s * 1e-19, -s * 3e-15, -s * 1e-24, 14.8, 5e27)},
                           {P11(2e27, 3e8, 4.4e12, 1500, 3e26, 3.7e27, s * 1e-19, -s * 3e-15, -s * 1e-24, 14.8, 5e27)}});
        cs.push_back(ecase{dir > 0 ? "evolve_step reuse0 Brg clip in" : "evolve_step reuse0 Brg clip out", dir, 5, 0, 1e-10,
                           {{2.0e27, 2.001e27}, {2e8, 4e8}, {1e12, 6.3e12}, {300, 4000}, {6e24, 2e25},
                            {2.003e27, 2.004e27}, kr, kP, kT, {3.5, 8.5}, {4e27, 6e27}},
                           {},
                           {P11(0x1.8p90, 3e8, 2.2e12, 1500, 0x1p83, 0x1.8p90 + 0x1p83, s * 2e-19, -s * 3e-15, -s * 1e-24,
                                5.0, 5e27)}});
        cs.push_back(ecase{dir > 0 ? "evolve_step reuse1 PPv in" : "evolve_step reuse1 PPv out", dir, 6, 1, 1e-3,
                           {{1e27, 3e27}, {2e8, 4e8}, {1e12, 6.5e12}, {300, 4000}, {5e24, 2e25}, {3.5e27, 3.9e27},
                            kr, kP, kT, {-1, 9}, {4e27, 6e27}},
                           {P11(2e27, 3e8, 3.5e12, 1500, 1e25, 3.7e27, 0.0, 0.0, 0.0, -1.0, 5e27)},
                           {P11(2e27, 3e8, 3.5e12, 1500, 1e25, 3.7e27, 3e-17, -s * 3e-15, -s * 1e-24, 5.0, 5e27),
                            P11(2e27, 3e8, 3.5e12, 1500, 2e11, 3.7e27, 2e-3, -s * 3e-15, -s * 1e-24, 5.0, 5e27),
                            P11(2e27, 3e8, 3.5e12, 1500, 3.2e11, 3.7e27, 2e-3, -s * 3e-15, -s * 1e-24, 5.0, 5e27)}});
        cs.push_back(ecase{dir > 0 ? "evolve_step reuse1 Fo clip in" : "evolve_step reuse1 Fo clip out", dir, 2, 1, 1e-3,
                           {{2.0e27, 2.001e27}, {2e8, 4e8}, {1e12, 4.3e12}, {300, 4000}, {6e24, 2e25},
                            {2.003e27, 2.004e27}, kr, kP, kT, {-1, 7}, {4e27, 6e27}},
                           {},
                           {P11(0x1.8p90, 3e8, 2.2e12, 1500, 0x1p83, 0x1.8p90 + 0x1p83, s * 2e-19, -s * 3e-15, -s * 1e-24,
                                5.0, 5e27)}});
    }
    return cs;
}

aad::verify::io_spec<NA> make_spec(const ecase& c) {
    aad::verify::io_spec<NA> sp{c.name, {}, {}, {}, {}};
    for (int i = 0; i < NA; ++i) {
        sp.io[i] = (i >= 11);
        sp.domain[i] = (i >= 11) ? aad::verify::range{0, 1} : aad::verify::range{c.dom[i].lo / U[i], c.dom[i].hi / U[i]};
    }
    auto scale = [](pt p) { for (int i = 0; i < 11; ++i) p[i] /= U[i]; return p; };
    for (const auto& p : c.v1) sp.v1_points.push_back(scale(p));
    for (const auto& p : c.v23) sp.v23_points.push_back(scale(p));
    return sp;
}

// Forward on double / long double / dual: unscale the inputs, call, rescale the outputs.
auto forward_at(const ecase& c) {
    return [dir = c.dir, ph = c.phase, reuse = c.reuse, eps = c.eps_rel](
               auto& t0, auto& r, auto& P, auto& T, auto& h, auto& t1, auto& kr, auto& kP, auto& kT, auto& g, auto& Mtot,
               auto& o0, auto& o1, auto& o2, auto& d0, auto& d1, auto& d2, auto& tt, auto& rho) {
        using S = std::remove_reference_t<decltype(t0)>;
        const S y0[3] = {S(U[1]) * r, S(U[2]) * P, S(U[3]) * T};
        const S din[3] = {S(U[6]) * kr, S(U[7]) * kP, S(U[8]) * kT};
        S y[3];
        S d[3];
        S tn;
        aad::scalar_t<S> hn;
        int status;
        const S rh = evolve_step(S(U[0]) * t0, y0, S(U[4]) * h, S(U[5]) * t1, din, reuse, S(U[9]) * g, S(U[10]) * Mtot,
                                 S(eps), dir, ph, y, d, tn, hn, status);
        o0 = S(1.0 / U[11]) * y[0];
        o1 = S(1.0 / U[12]) * y[1];
        o2 = S(1.0 / U[13]) * y[2];
        d0 = S(1.0 / U[14]) * d[0];
        d1 = S(1.0 / U[15]) * d[1];
        d2 = S(1.0 / U[16]) * d[2];
        tt = S(1.0 / U[17]) * tn;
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
        aad::ad<double> y0[3], din[3], y[3], d[3], tn, out;
        for (int k = 0; k < 3; ++k) {
            y0[k].v = U[1 + k] * s[1 + k]->v;
            din[k].v = U[6 + k] * s[6 + k]->v;
            y[k].a = s[11 + k]->a / U[11 + k];
            d[k].a = s[14 + k]->a / U[14 + k];
        }
        tn.a = s[17]->a / U[17];
        out.a = s[18]->a / U[18];
        double hn;
        int status;
        evolve_step_adj(t0, y0, h, t1, din, reuse, g, Mtot, eps, dir, ph, y, d, tn, hn, status, out);
        s[0]->a += U[0] * t0.a;
        s[4]->a += U[4] * h.a;
        s[5]->a += U[5] * t1.a;
        s[9]->a += U[9] * g.a;
        s[10]->a += U[10] * Mtot.a;
        for (int k = 0; k < 3; ++k) {
            s[1 + k]->a += U[1 + k] * y0[k].a;
            s[6 + k]->a += U[6 + k] * din[k].a;
            s[11 + k]->v = y[k].v / U[11 + k];
            s[11 + k]->a = y[k].a;
            s[14 + k]->v = d[k].v / U[14 + k];
            s[14 + k]->a = d[k].a;
        }
        s[17]->v = tn.v / U[17];
        s[17]->a = tn.a;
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

// Primal-only coverage of the exit V1-V3 cannot compare (dydt_out is NaN there): an attempt inside the loop is not
// finite (reuse = 1, dP/dm = -1e-10 drives the attempt's pressure negative), status 2 after rkf45_step. The adjoint's
// forward sweep must reproduce the forward on double exactly: y = y0, t = t0, h_next = h, the returned density and
// dydt_out (NaN compared as NaN). No seeds, so the reverse sweep pushes nothing.
TEST_CASE("primal: evolve_step_adj forward sweep on the in-loop non-finite exit") {
    auto same = [](double a, double b) { return (a != a && b != b) || a == b; };
    for (int dir : {+1, -1}) {
        const double s = double(dir);
        const double t0 = 2e27, h = 1e25, t1 = 3.7e27, rg = 5.0, M = 5e27, eps = 1e-3;
        const double y0[3] = {3e8, 3.5e12, 1500};
        const double din[3] = {s * 1e-19, -s * 1e-10, -s * 1e-24};
        double y[3], d[3], tt, hn;
        int st = -1;
        const double rho = evolve_step(t0, y0, h, t1, din, 1, rg, M, eps, dir, 6, y, d, tt, hn, st);
        REQUIRE(st == 2);
        aad::ad<double> at0(t0), ah(h), at1(t1), arg(rg), aM(M), ay0[3], adin[3], ay[3], ad[3], at, aout;
        for (int k = 0; k < 3; ++k) {
            ay0[k].v = y0[k];
            adin[k].v = din[k];
        }
        double ahn = 0;
        int ast = -1;
        evolve_step_adj(at0, ay0, ah, at1, adin, 1, arg, aM, eps, dir, 6, ay, ad, at, ahn, ast, aout);
        CHECK(ast == st);
        CHECK(ahn == hn);
        CHECK(hn == h);
        CHECK(at.v == tt);
        CHECK(tt == t0);
        CHECK(same(aout.v, rho));
        for (int k = 0; k < 3; ++k) {
            CHECK(ay[k].v == y[k]);
            CHECK(y[k] == y0[k]);
            CHECK(same(ad[k].v, d[k]));
        }
    }
}
