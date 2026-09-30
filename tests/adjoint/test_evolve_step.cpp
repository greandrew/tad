// tests/adjoint/test_evolve_step.cpp — V1/V2/V3 for evolve_step (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierC/evolve_step.hpp"
#include "src/adjoint/evolve_step_adj.hpp"

#include <array>
#include <cmath>
#include <string>
#include <type_traits>
#include <vector>

// evolve_step(t0, y0[3], h, t1, dydt_in[3], reuse, rho_guess, Mtot, eps_rel, dir, phase, y[3], dydt_out[3], t, h_next,
// status) -> rho: t0, y0 = (r, P, T), h, t1, dydt_in, rho_guess and Mtot differentiated; reuse, eps_rel, dir and phase are
// R7 controls fixed per case in the wrappers; h_next and status are non-differentiated outputs, not checked by V1-V3
// (the "exit paths" case checks that each case's points take the exit it is meant to cover).
// Flattening (rkf45_step precedent): driver arguments 0-10 are t0, r, P, T, h, t1, din_r, din_P, din_T, rho_guess, Mtot
// (pure inputs); for the io driver 11-13 are the output slots y[0..2], 14-16 dydt_out[0..2], 17 t and 18 the returned
// density (in-out mask true, pre-state ignored by the function, domain [0, 1] arbitrary). As for rkf45_step, V2 and V3
// also run once per output alone ("projection": the scalar driver on one output, the other seeds 0); cases with a
// non-finite output run the projections on their finite outputs only (V1 included).
// Regimes (rkf45_step's domains): toy scale (m ~ 5e20 g, h ~ 0.1 g: t0 + h == t0 in double, so t never moves by an ulp
// and a rejected attempt cannot be retried -> GSL_FAILURE) and planet scale (m ~ 1e27 g, h ~ 1e25 g). With reuse = 0
// the start derivative is hydro_rhs's and the first attempt is accepted with rmax << 1.1 at every eps_rel tried
// (1e-2 ... 1e-12); with reuse = 1, dydt_in is an independent input that brackets hydro_rhs, the error estimate is
// then ~ h |dydt_in - f| / 360 and eps_rel selects the path: 1e-3 / 1e-4 accept (rmax < 0.5), 1e-8 rejects
// (clamped, hn = 0.2 h): toy -> failure exit, planet -> several retries with constant (non-differentiated) steps.
// V1: every predicate stays >> 10h from its threshold at the random points (clip margin >= 1e24 g against steps
// <= 3e22 g; rmax far from 1.1). Retry cases run V2/V3 only: a retried step is not differentiated (forward doc, R7),
// but f<long double> at x +- h retries with a step that moves with h (and, unclamped, with every input through rmax),
// so a central difference measures a different derivative by construction.
// Hand points: V1 at 5e23 g on each side of the final-step clip (h vs t1 - t0); V2/V3 exactly on it (h == t1 - t0),
// Ice VII at T = 300 (eos_density's T0 kink in the start derivative), Fe hcp outside-in with rho_guess = 0.5 exactly.
// Special exits: "start derivative non-finite" (reuse = 0, P < 0: hydro_rhs's density is NaN, bad0, n = 0; every output
// is a copy); "attempt non-finite" (rkf45_step's end-point failure domain, reuse = 1: y1's P < 0, so dydt_out[0], [2]
// are NaN and the exit is GSL_EBADFUNC with y = y0, t = t0).
namespace {

using ad = aad::ad<double>;
using aad::verify::range;
using pt11 = std::array<double, 11>;   // t0, r, P, T, h, t1, din_r, din_P, din_T, rho_guess, Mtot

struct es_case {
    const char* name;
    int phase, dir, reuse;
    double eps_rel;
    range dom[11];
    std::vector<pt11> v1;
    std::vector<pt11> v23;
    bool run_v1;             // false: retry case (see above)
    std::vector<int> outs;   // finite outputs: 0-2 y, 3-5 dydt_out, 6 t, 7 rho
    // exit path the random points must take (-1: not checked)
    int exp_status;
    int exp_retry;
    int exp_final;
    bool exp_start_bad;
};

const std::vector<int> all8 = {0, 1, 2, 3, 4, 5, 6, 7};

// toy-scale domains (rkf45_step's), t1 far beyond the step
#define TOY_FE_IN {2e20, 8e20}, {1.8, 2.5}, {1.5e12, 3e12}, {2500, 4000}, {0.05, 0.2}, {1e22, 2e22}, \
                  {1e-3, 2.5e-3}, {-4e11, -1e11}, {-150, -30}, {-2, 0}, {2e21, 3e21}
#define PT_TOY_FE_IN {5e20, 2, 2e12, 3000, 0.1, 1.5e22, 0.00162746, -1.65965e11, -74.3086, -1, 2.5e21}
// planet-scale Fe hcp inside-out: t1 far beyond the step / final-step pair (t1 - t0 in [3e24, 5e24] < h)
#define PL_FE_IN {1e27, 2e27}, {3e8, 4e8}, {1.5e12, 3e12}, {2500, 4000}, {5e24, 1.5e25}, {3e27, 4e27}, \
                 {4e-20, 7e-20}, {-8e-16, -3e-16}, {-5e-25, -1.5e-25}, {-2, 0}, {5e27, 6e27}
#define PL_FE_IN_FINAL {1.5e27, 1.501e27}, {3e8, 4e8}, {1.5e12, 3e12}, {2500, 4000}, {6e24, 1.5e25}, \
                 {1.504e27, 1.505e27}, {4e-20, 7e-20}, {-8e-16, -3e-16}, {-5e-25, -1.5e-25}, {-2, 0}, {5e27, 6e27}

const std::vector<es_case> cases = {
    // ---- accepted at the first attempt (V1, V2, V3) ----
    {"0 Fe hcp inside-out toy start", 0, 1, 0, 1e-4, {TOY_FE_IN}, {PT_TOY_FE_IN}, {PT_TOY_FE_IN}, true, all8,
     0, -1, 0, false},
    {"0 Fe hcp inside-out toy reuse", 0, 1, 1, 1e-3, {TOY_FE_IN}, {PT_TOY_FE_IN}, {PT_TOY_FE_IN}, true, all8,
     0, -1, 0, false},
    {"0 Fe hcp outside-in guess toy reuse", 0, -1, 1, 1e-3,
     {{2e20, 8e20}, {1.8, 2.5}, {1.5e12, 3e12}, {2500, 4000}, {0.03, 0.1}, {1e22, 2e22}, {-2.5e-3, -1e-3},
      {2e11, 1.5e12}, {100, 500}, {11, 14}, {2e21, 3e21}},
     {{5e20, 2, 2e12, 3000, 0.1, 1.5e22, -0.00162746, 6.63859e11, 297.234, 12, 2.5e21}},
     {{5e20, 2, 2e12, 3000, 0.1, 1.5e22, -0.00162746, 6.63859e11, 297.234, 12, 2.5e21},
      {5e20, 2, 2e12, 3000, 0.1, 1.5e22, -0.00162746, 6.63859e11, 297.234, 0.5, 2.5e21}},
     true, all8, 0, -1, 0, false},
    {"5 Brg inside-out toy start", 5, 1, 0, 1e-4,
     {{2e20, 8e20}, {1.8, 2.5}, {6e11, 1.1e12}, {2000, 3500}, {0.05, 0.2}, {1e22, 2e22}, {2.5e-3, 5e-3},
      {-4e11, -1e11}, {-150, -30}, {-2, 0}, {2e21, 3e21}},
     {{5e20, 2, 8e11, 2500, 0.1, 1.5e22, 0.00402966, -1.65965e11, -95.6613, -1, 2.5e21}},
     {{5e20, 2, 8e11, 2500, 0.1, 1.5e22, 0.00402966, -1.65965e11, -95.6613, -1, 2.5e21}}, true, all8, 0, -1, 0, false},
    {"10 Ice VII hot outside-in toy start", 10, -1, 0, 1e-4,
     {{2e20, 8e20}, {1.8, 2.5}, {1e11, 2.5e11}, {400, 700}, {0.01, 0.03}, {1e22, 2e22}, {-1.2e-2, -6e-3},
      {2e11, 1.5e12}, {300, 1500}, {-2, 0}, {2e21, 3e21}},
     {{5e20, 2, 1.5e11, 500, 0.02, 1.5e22, -0.00983993, 6.63859e11, 826.587, -1, 2.5e21}},
     {{5e20, 2, 1.5e11, 500, 0.02, 1.5e22, -0.00983993, 6.63859e11, 826.587, -1, 2.5e21},
      {5e20, 2, 1.5e11, 300, 0.02, 1.5e22, -0.00983993, 6.63859e11, 0, -1, 2.5e21}},
     true, all8, 0, -1, 0, false},
    {"0 Fe hcp inside-out planet start", 0, 1, 0, 1e-8, {PL_FE_IN},
     {{1.5e27, 3.5e8, 2e12, 4000, 1e25, 1.5e27 + 1.05e25, 5.35989e-20, -5.30866e-16, -3.25465e-25, -1, 5e27}},
     {{1.5e27, 3.5e8, 2e12, 4000, 1e25, 3.5e27, 5.35989e-20, -5.30866e-16, -3.25465e-25, -1, 5e27},
      {1.5e27, 3.5e8, 2e12, 4000, 1.51e27 - 1.5e27, 1.51e27, 5.35989e-20, -5.30866e-16, -3.25465e-25, -1, 5e27}},
     true, all8, 0, 0, 0, false},
    {"0 Fe hcp inside-out planet final", 0, 1, 0, 1e-8,
     {PL_FE_IN_FINAL},
     {{1.5e27, 3.5e8, 2e12, 4000, 5e24, 1.5045e27, 5.35989e-20, -5.30866e-16, -3.25465e-25, -1, 5e27}},
     {{1.5e27, 3.5e8, 2e12, 4000, 5e24, 1.5045e27, 5.35989e-20, -5.30866e-16, -3.25465e-25, -1, 5e27}},
     true, all8, 0, 0, 1, false},
    {"0 Fe hcp outside-in guess planet start", 0, -1, 0, 1e-8,
     {{1e27, 3e27}, {3e8, 4e8}, {1.5e12, 3e12}, {2500, 4000}, {5e24, 1.5e25}, {3.5e27, 4e27}, {-7e-20, -4e-20},
      {5e-16, 2e-15}, {3e-25, 1.2e-24}, {11, 14}, {5e27, 6e27}},
     {{2e27, 3.5e8, 2e12, 4000, 1e25, 3.8e27, -5.35989e-20, 1.06173e-15, 6.50929e-25, 12, 5.5e27}},
     {{2e27, 3.5e8, 2e12, 4000, 1e25, 3.8e27, -5.35989e-20, 1.06173e-15, 6.50929e-25, 12, 5.5e27}},
     true, all8, 0, 0, 0, false},
    {"5 Brg inside-out planet reuse", 5, 1, 1, 1e-4,
     {{2e27, 4e27}, {4.5e8, 5.5e8}, {6e11, 1.1e12}, {2000, 3500}, {5e24, 1.5e25}, {4.5e27, 5e27}, {5e-20, 8e-20},
      {-4e-16, -1.5e-16}, {-2.5e-25, -0.5e-25}, {-2, 0}, {5e27, 6e27}},
     {{3e27, 5e8, 8e11, 2500, 1e25, 4.8e27, 6.44745e-20, -2.54922e-16, -1.46936e-25, -1, 5.5e27}},
     {{3e27, 5e8, 8e11, 2500, 1e25, 4.8e27, 6.44745e-20, -2.54922e-16, -1.46936e-25, -1, 5.5e27}},
     true, all8, 0, 0, 0, false},
    {"10 Ice VII hot outside-in planet start", 10, -1, 0, 1e-8,
     {{5e26, 1.5e27}, {6e8, 8e8}, {8e10, 2.5e11}, {400, 700}, {5e24, 1.5e25}, {2e27, 3e27}, {-1.2e-19, -6e-20},
      {3e-17, 1.5e-16}, {4e-26, 1.5e-25}, {-2, 0}, {3.5e27, 4.5e27}},
     {{1e27, 7e8, 1e11, 500, 1e25, 2.5e27, -8.69204e-20, 6.63583e-17, 8.94074e-26, -1, 4e27}},
     {{1e27, 7e8, 1e11, 500, 1e25, 2.5e27, -8.69204e-20, 6.63583e-17, 8.94074e-26, -1, 4e27}},
     true, all8, 0, 0, 0, false},
    // ---- rejected, not retried: t + hn == t (GSL_FAILURE; y = the attempt) ----
    {"0 Fe hcp inside-out toy failure", 0, 1, 1, 1e-8, {TOY_FE_IN}, {PT_TOY_FE_IN}, {PT_TOY_FE_IN}, true, all8,
     1, -1, -1, false},
    // ---- start derivative non-finite (bad0, n = 0) ----
    {"0 Fe hcp inside-out start non-finite", 0, 1, 0, 1e-4,
     {{2e20, 8e20}, {1.8, 2.5}, {-3e12, -1e12}, {2500, 4000}, {0.05, 0.2}, {1e22, 2e22}, {1e-3, 2.5e-3},
      {-4e11, -1e11}, {-150, -30}, {-2, 0}, {2e21, 3e21}},
     {}, {}, true, all8, 2, -1, -1, true},
    // ---- attempt non-finite (GSL_EBADFUNC in the loop): finite outputs y, dydt_out[1], t, rho ----
    {"0 Fe hcp inside-out attempt non-finite", 0, 1, 1, 1e-4,
     {{1.48e27, 1.52e27}, {3.48e8, 3.52e8}, {0.99e10, 1.01e10}, {950, 1050}, {2.3e25, 2.4e25}, {3e27, 3.5e27},
      {7.5e-20, 8.3e-20}, {-2.7e-16, -2.6e-16}, {-7e-25, -6.5e-25}, {-2, 0}, {4.9e27, 5.1e27}},
     {{1.5e27, 3.5e8, 1e10, 1000, 2.35464e25, 3.2e27, 7.91571e-20, -2.65433e-16, -6.75516e-25, -1, 5e27}},
     {{1.5e27, 3.5e8, 1e10, 1000, 2.35464e25, 3.2e27, 7.91571e-20, -2.65433e-16, -6.75516e-25, -1, 5e27}},
     true, {0, 1, 2, 4, 6, 7}, 2, -1, -1, false},
    // ---- rejected and retried with constant steps (V2, V3 only) ----
    {"0 Fe hcp inside-out planet retry", 0, 1, 1, 1e-8, {PL_FE_IN}, {},
     {{1.5e27, 3.5e8, 2e12, 4000, 1.51e27 - 1.5e27, 1.51e27, 5.35989e-20, -5.30866e-16, -3.25465e-25, -1, 5e27}},
     false, all8, 0, 1, 0, false},
    {"0 Fe hcp inside-out planet retry after final", 0, 1, 1, 1e-8,
     {PL_FE_IN_FINAL}, {}, {}, false, all8, 0, 1, 0, false},
    {"5 Brg inside-out planet retry mixed", 5, 1, 1, 1e-6,
     {{2e27, 4e27}, {4.5e8, 5.5e8}, {6e11, 1.1e12}, {2000, 3500}, {5e24, 1.5e25}, {4.5e27, 5e27}, {5e-20, 8e-20},
      {-4e-16, -1.5e-16}, {-2.5e-25, -0.5e-25}, {-2, 0}, {5e27, 6e27}},
     {}, {}, false, all8, 0, -1, 0, false},
};

// ---- all eight outputs: io driver, 19 flat arguments ----
std::vector<std::array<double, 19>> widen_io(const std::vector<pt11>& p) {
    std::vector<std::array<double, 19>> q;
    for (const auto& a : p) {
        std::array<double, 19> w{};
        for (int i = 0; i < 11; ++i) w[i] = a[i];
        q.push_back(w);
    }
    return q;
}
aad::verify::io_spec<19> io_spec(const es_case& c, const std::string& name) {
    aad::verify::io_spec<19> s{name.c_str(), {}, {}, widen_io(c.v1), widen_io(c.v23)};
    for (int i = 0; i < 19; ++i) {
        s.io[i] = (i >= 11);
        s.domain[i] = (i < 11) ? c.dom[i] : range{0, 1};
    }
    return s;
}
auto forward_io(const es_case& c) {
    return [ph = c.phase, dir = c.dir, reuse = c.reuse, eps = c.eps_rel](
               auto& t0, auto& r, auto& P, auto& T, auto& h, auto& t1, auto& dr, auto& dP, auto& dT, auto& g, auto& M,
               auto& o0, auto& o1, auto& o2, auto& d0, auto& d1, auto& d2, auto& tt, auto& rho) {
        using S = std::remove_reference_t<decltype(t0)>;
        const S y0[3] = {r, P, T};
        const S din[3] = {dr, dP, dT};
        S y[3]{};
        S d[3]{};
        S tn{};
        aad::scalar_t<S> hn{};
        int st = 0;
        rho = evolve_step(t0, y0, h, t1, din, reuse, g, M, S(eps), dir, ph, y, d, tn, hn, st);
        o0 = y[0];
        o1 = y[1];
        o2 = y[2];
        d0 = d[0];
        d1 = d[1];
        d2 = d[2];
        tt = tn;
    };
}
// Struct copies carry .v and .a both ways (test code only).
auto adjoint_io(const es_case& c) {
    return [ph = c.phase, dir = c.dir, reuse = c.reuse, eps = c.eps_rel](
               ad& t0, ad& r, ad& P, ad& T, ad& h, ad& t1, ad& dr, ad& dP, ad& dT, ad& g, ad& M, ad& o0, ad& o1,
               ad& o2, ad& d0, ad& d1, ad& d2, ad& tt, ad& rho) {
        ad y0[3] = {r, P, T};
        ad din[3] = {dr, dP, dT};
        ad y[3] = {o0, o1, o2};
        ad d[3] = {d0, d1, d2};
        double hn;
        int st;
        evolve_step_adj(t0, y0, h, t1, din, reuse, g, M, eps, dir, ph, y, d, tt, hn, st, rho);
        r = y0[0];
        P = y0[1];
        T = y0[2];
        dr = din[0];
        dP = din[1];
        dT = din[2];
        o0 = y[0];
        o1 = y[1];
        o2 = y[2];
        d0 = d[0];
        d1 = d[1];
        d2 = d[2];
    };
}

// ---- one output alone (k = 0-2: y[k]; 3-5: dydt_out[k - 3]; 6: t; 7: the density): scalar driver ----
aad::verify::spec<11> proj_spec(const es_case& c, const std::string& name) {
    aad::verify::spec<11> s{name.c_str(), {}, c.v1, c.v23};
    for (int i = 0; i < 11; ++i) s.domain[i] = c.dom[i];
    return s;
}
auto forward_proj(const es_case& c, int k) {
    return [ph = c.phase, dir = c.dir, reuse = c.reuse, eps = c.eps_rel, k](
               auto t0, auto r, auto P, auto T, auto h, auto t1, auto dr, auto dP, auto dT, auto g, auto M) {
        using S = decltype(t0);
        const S y0[3] = {r, P, T};
        const S din[3] = {dr, dP, dT};
        S y[3]{};
        S d[3]{};
        S tn{};
        aad::scalar_t<S> hn{};
        int st = 0;
        const S rho = evolve_step(t0, y0, h, t1, din, reuse, g, M, S(eps), dir, ph, y, d, tn, hn, st);
        return k < 3 ? y[k] : (k < 6 ? d[k - 3] : (k == 6 ? tn : rho));
    };
}
auto adjoint_proj(const es_case& c, int k) {
    return [ph = c.phase, dir = c.dir, reuse = c.reuse, eps = c.eps_rel, k](
               ad& t0, ad& r, ad& P, ad& T, ad& h, ad& t1, ad& dr, ad& dP, ad& dT, ad& g, ad& M, ad& o) {
        ad y0[3] = {r, P, T};
        ad din[3] = {dr, dP, dT};
        ad y[3]{};
        ad d[3]{};
        ad tt;
        ad rho;
        double hn;
        int st;
        if (k < 3) y[k].a = o.a; else if (k < 6) d[k - 3].a = o.a; else if (k == 6) tt.a = o.a; else rho.a = o.a;
        evolve_step_adj(t0, y0, h, t1, din, reuse, g, M, eps, dir, ph, y, d, tt, hn, st, rho);
        r = y0[0];
        P = y0[1];
        T = y0[2];
        dr = din[0];
        dP = din[1];
        dT = din[2];
        const ad& res = k < 3 ? y[k] : (k < 6 ? d[k - 3] : (k == 6 ? tt : rho));
        o.v = res.v;
        o.a = res.a;
    };
}

const char* const out_name[8] = {"y_r", "y_P", "y_T", "dydt_r", "dydt_P", "dydt_T", "t", "rho"};
std::string case_name(const es_case& c, const char* what) { return std::string("evolve_step ") + c.name + " " + what; }

}  // namespace

// The exit each case covers (status, retried or not, final step or not, start derivative non-finite) holds at all of
// its random points; the V1 kink margins above are stated relative to these paths.
TEST_CASE("exit paths: evolve_step") {
    for (const auto& c : cases) {
        const auto pts = aad::verify::points(proj_spec(c, case_name(c, "all")), {});
        for (const auto& x : pts) {
            const double y0[3] = {x[1], x[2], x[3]};
            const double din[3] = {x[6], x[7], x[8]};
            double y[3], d[3], t, hn;
            int st;
            evolve_step(x[0], y0, x[4], x[5], din, c.reuse, x[9], x[10], c.eps_rel, c.dir, c.phase, y, d, t, hn, st);
            INFO(case_name(c, "") << " status=" << st << " t-t0=" << (t - x[0]) << " h=" << x[4]
                                  << " t1-t0=" << (x[5] - x[0]));
            CHECK(st == c.exp_status);
            if (c.exp_final >= 0) CHECK((t == x[5]) == (c.exp_final == 1));
            if (c.exp_retry >= 0) CHECK(((t - x[0]) < 0.999 * std::min(x[4], x[5] - x[0])) == (c.exp_retry == 1));
            if (c.exp_start_bad) CHECK((d[0] == din[0] && d[1] == din[1] && d[2] == din[2]));
        }
    }
}
TEST_CASE("V1 finite difference: evolve_step") {
    for (const auto& c : cases) {
        if (!c.run_v1) continue;
        if (c.outs.size() == 8) {
            ::aad::verify::v1_io(io_spec(c, case_name(c, "all")), forward_io(c), adjoint_io(c));
        } else {
            for (int k : c.outs)
                ::aad::verify::v1(proj_spec(c, case_name(c, out_name[k])), forward_proj(c, k), adjoint_proj(c, k));
        }
    }
}
TEST_CASE("V2 dot-product: evolve_step") {
    for (const auto& c : cases) {
        if (c.outs.size() == 8) ::aad::verify::v2_io(io_spec(c, case_name(c, "all")), forward_io(c), adjoint_io(c));
        for (int k : c.outs)
            ::aad::verify::v2(proj_spec(c, case_name(c, out_name[k])), forward_proj(c, k), adjoint_proj(c, k));
    }
}
TEST_CASE("V3 contract: evolve_step") {
    for (const auto& c : cases) {
        if (c.outs.size() == 8) ::aad::verify::v3_io(io_spec(c, case_name(c, "all")), forward_io(c), adjoint_io(c));
        for (int k : c.outs)
            ::aad::verify::v3(proj_spec(c, case_name(c, out_name[k])), forward_proj(c, k), adjoint_proj(c, k));
    }
}
