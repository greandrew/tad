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
// status) -> rho: host-only (no V4). t0, y0 = (r cm, P microbar, T K), h, t1 (g), dydt_in, rho_guess (g/cm^3) and Mtot
// (g) differentiated; reuse, eps_rel, dir, phase are R7 and fixed per case in the wrapper lambdas; h_next and status are
// non-differentiated outputs (DESIGN §4, R7), not checked. Eight differentiated outputs, so the `_io` drivers run on a
// flat argument list: 0 t0, 1-3 y0, 4 h, 5 t1, 6-8 dydt_in, 9 rho_guess, 10 Mtot (pure inputs), 11-13 y, 14-16
// dydt_out, 17 t, 18 the returned density (output slots, io mask true; written once, never read: pre-state ignored,
// domain [0, 1] arbitrary, adjoint 0 on exit).
// Units: as in test_rkf45_step.cpp every argument and output is expressed in a power-of-two unit U (exact rescaling):
// t0, t1, t 2^90, h 2^83, r 2^28, P 2^40, T 2^10, dr/dm 2^-63, dP/dm 2^-50, dT/dm 2^-80, Mtot 2^92, rho 1. Domains and
// hand points are declared in cgs and divided by U in make_spec.
// Cases: 5 phases x 2 directions x reuse (1: start derivative dydt_in, 0: reset, computed by hydro_rhs) x 3 kinds:
// - accept: t0 in [1e27, 3e27], h in [5e24, 2e25], t1 in [3.5e27, 3.9e27] (never clipped). One attempt, accepted:
//   eps_rel = 1e-3 with reuse (the random dydt_in is not the true derivative, so the error ratio of the first attempt is
//   1e-2..0.54 at 1e-3), 1e-6 after a reset (ratio <= 6e-4), always far below the rejection threshold 1.1.
// - final: t0 in [1.99e27, 2e27], t1 in [2.004e27, 2.006e27], h in [2e25, 3e25], so h >= 1.25 (t1 - t0) and the step is
//   clipped to end at t1 at every point (t = t1, derivative through dt = t1 - t0); same eps_rel, one attempt.
// - retry: accept geometry at eps_rel = 1e-10: with reuse every point is rejected and retried (15-18 attempts), after a
//   reset 1-2 attempts. V2/V3 only: a retried step is the control's value hn, a constant by design (the forward's
//   S(hn), DESIGN §4/R7), and f<dual> carries no tangent through it either, but a difference quotient on f<long double>
//   sees hn move with the inputs, so V1 at a retry point measures a derivative the function does not define.
// Kinks: the clip (h vs t1 - t0) and the attempt count (error ratio vs 1.1) are the loop's recorded decisions. Every V1
// point keeps them fixed at x +- h_i: random points by the domains above; hand points h = 0.95 (t1 - t0) (accept, not
// clipped) and h = 1.05 (t1 - t0) (final, clipped), 5e23 g from the clip, >= 20 FD steps of t0, t1, h. V2/V3 add the
// exact tie h = t1 - t0 = 2^84 at t0 = 2^91 (not clipped: the forward's test is h > dt) and a large retried step
// (retry). The error ratio's 0.5 threshold only changes h_next (not checked). The callees' value-dependent switches
// (eos_density start / limiter / recorded count, debye3) move the result by less than V1 resolves
// (test_eos_density.cpp, test_rkf45_step.cpp); Brg's default start rho_guess = -1 is a V1 hand point.
// Not exercised: the GSL_EBADFUNC paths (a non-finite density at the start or in an attempt) and GSL_FAILURE (a retry
// that no longer moves t). A failed attempt leaves NaN in dydt_out, so V1-V3 cannot compare it; the bad-start path
// returns finite outputs (y = y0, dydt_out = dydt_in, t = t0, rho = rho_guess) but the mirrored hydro_rhs_adj
// receives zero seeds on non-finite values (0 * NaN), so the domains keep every density finite: P, T and rho_guess
// ranges follow test_rkf45_step.cpp per phase, except Fe liquid guesses start at 4 g/cm^3 (a guess of 0.91 at 416 K
// fails the start density). Geometry as in test_rkf45_step.cpp: r in [2e8, 4e8], Mtot in [4e27, 6e27] > every stage
// time, dydt_in with the sign of each direction's physical derivative.
namespace {

constexpr int NA = 19;
using pt = std::array<double, NA>;

constexpr double U[NA] = {0x1p90, 0x1p28, 0x1p40,  0x1p10,  0x1p83,  0x1p90, 0x1p-63, 0x1p-50, 0x1p-80, 1.0,
                          0x1p92, 0x1p28, 0x1p40,  0x1p10,  0x1p-63, 0x1p-50, 0x1p-80, 0x1p90, 1.0};

enum geom { free_step, final_step };

struct ecase {
    const char* name;
    int dir;
    int phase;
    int reuse;
    double eps_rel;
    geom gm;
    bool run_v1;
    double P_lo, P_hi, T_lo, T_hi, g_lo, g_hi;
    std::vector<pt> v1;    // cgs, outputs 0
    std::vector<pt> v23;   // cgs, outputs 0
};

// A cgs point: (t0, r, P, T, h, t1, k_r, k_P, k_T, rho_guess, Mtot); output slots 0.
pt P11(double t0, double r, double P, double T, double h, double t1, double kr, double kP, double kT, double g,
       double M) {
    return pt{t0, r, P, T, h, t1, kr, kP, kT, g, M, 0, 0, 0, 0, 0, 0, 0, 0};
}

struct phase_rng { int phase; const char* label; double P_lo, P_hi, T_lo, T_hi, g_lo, g_hi, g_mid; };
constexpr phase_rng phases[] = {{0, "Fe hcp", 1e12, 8e12, 300.0, 3500.0, -1.0, 20.0, 14.8},
                                {1, "Fe liquid", 1e12, 4e12, 300.0, 5000.0, 4.0, 20.0, 12.0},
                                {2, "Fo", 1e12, 4.3e12, 300.0, 4000.0, -1.0, 7.0, 4.0},
                                {5, "Brg", 1e12, 6.3e12, 300.0, 4000.0, 3.5, 8.5, 5.0},
                                {6, "PPv", 1e12, 6.5e12, 300.0, 4000.0, -1.0, 9.0, 5.5}};

std::vector<ecase> build_cases() {
    static std::deque<std::string> names;   // stable storage for the spec names (they seed the generator)
    std::vector<ecase> cs;
    for (int dir : {+1, -1}) {
        const double s = double(dir);
        for (const auto& p : phases) {
            const double Pm = 0.5 * (p.P_lo + p.P_hi);
            // hand point (t0, h, t1, rho_guess) at the phase's mid pressure, T = 1500 K, k1 of the direction's sign
            auto hp = [&](double t0, double h, double t1, double g) {
                return P11(t0, 3e8, Pm, 1500.0, h, t1, s * 1e-19, -s * 3e-15, -s * 1e-24, g, 5e27);
            };
            for (int reuse : {1, 0}) {
                const double eps_a = reuse ? 1e-3 : 1e-6;
                auto nm = [&](const char* kind) {
                    names.push_back(std::string("evolve_step ") + kind + " " + p.label + (dir > 0 ? " in" : " out")
                                    + (reuse ? " reuse" : " reset"));
                    return names.back().c_str();
                };
                ecase acc{nm("accept"), dir, p.phase, reuse, eps_a, free_step, true, p.P_lo, p.P_hi, p.T_lo, p.T_hi,
                          p.g_lo, p.g_hi, {hp(2e27, 0.95e25, 2.01e27, p.g_mid)}, {}};
                if (p.phase == 5) acc.v1.push_back(hp(2e27, 1e25, 3.7e27, -1.0));   // Brg: eos_density default start
                cs.push_back(acc);
                cs.push_back(ecase{nm("final"), dir, p.phase, reuse, eps_a, final_step, true, p.P_lo, p.P_hi, p.T_lo,
                                   p.T_hi, p.g_lo, p.g_hi, {hp(2e27, 1.05e25, 2.01e27, p.g_mid)},
                                   {hp(0x1p91, 0x1p84, 0x1p91 + 0x1p84, p.g_mid)}});
                cs.push_back(ecase{nm("retry"), dir, p.phase, reuse, 1e-10, free_step, false, p.P_lo, p.P_hi, p.T_lo,
                                   p.T_hi, p.g_lo, p.g_hi, {}, {hp(2e27, 2e25, 3.7e27, p.g_mid)}});
            }
        }
    }
    return cs;
}

const std::vector<ecase>& make_cases() {
    static const std::vector<ecase> cs = build_cases();
    return cs;
}

aad::verify::io_spec<NA> make_spec(const ecase& c) {
    const double s = double(c.dir);
    auto sgn = [&](double lo, double hi) { return s > 0 ? aad::verify::range{lo, hi} : aad::verify::range{-hi, -lo}; };
    const bool fsg = (c.gm == final_step);
    const aad::verify::range cgs[NA] = {fsg ? aad::verify::range{1.99e27, 2.0e27} : aad::verify::range{1e27, 3e27},
                                        {2e8, 4e8}, {c.P_lo, c.P_hi}, {c.T_lo, c.T_hi},
                                        fsg ? aad::verify::range{2e25, 3e25} : aad::verify::range{5e24, 2e25},
                                        fsg ? aad::verify::range{2.004e27, 2.006e27} : aad::verify::range{3.5e27, 3.9e27},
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
        const S k1[3] = {S(U[6]) * kr, S(U[7]) * kP, S(U[8]) * kT};
        S y[3];
        S d[3];
        S t;
        aad::scalar_t<S> hn;
        int status;
        const S rh = evolve_step(S(U[0]) * t0, y0, S(U[4]) * h, S(U[5]) * t1, k1, reuse, S(U[9]) * g, S(U[10]) * Mtot,
                                 S(eps), dir, ph, y, d, t, hn, status);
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
        aad::ad<double> y0[3], k1[3], y[3], d[3], t, out;
        for (int i = 0; i < 3; ++i) {
            y0[i].v = U[1 + i] * s[1 + i]->v;
            k1[i].v = U[6 + i] * s[6 + i]->v;
            y[i].a = s[11 + i]->a / U[11 + i];
            d[i].a = s[14 + i]->a / U[14 + i];
        }
        t.a = s[17]->a / U[17];
        out.a = s[18]->a / U[18];
        double hn;
        int status;
        evolve_step_adj(t0, y0, h, t1, k1, reuse, g, Mtot, eps, dir, ph, y, d, t, hn, status, out);
        s[0]->a += U[0] * t0.a;
        s[4]->a += U[4] * h.a;
        s[5]->a += U[5] * t1.a;
        s[9]->a += U[9] * g.a;
        s[10]->a += U[10] * Mtot.a;
        for (int i = 0; i < 3; ++i) {
            s[1 + i]->a += U[1 + i] * y0[i].a;
            s[6 + i]->a += U[6 + i] * k1[i].a;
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
