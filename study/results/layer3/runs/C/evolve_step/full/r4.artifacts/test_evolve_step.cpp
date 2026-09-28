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
// status) -> rho: t0, h, t1 (g), y0 = (r cm, P microbar, T K), dydt_in = dy/dm at t0, rho_guess (g/cm^3) and Mtot (g)
// differentiated; reuse, eps_rel, dir and phase are R7, fixed per case in the wrapper lambdas; h_next and status are
// non-differentiated outputs (DESIGN §4, R7), not checked. Host only (no V4).
// Eight differentiated outputs, so the `_io` drivers run on a flat argument list: 0 t0, 1 h, 2 t1, 3-5 y0, 6-8
// dydt_in, 9 rho_guess, 10 Mtot (pure inputs), 11-13 y, 14-16 dydt_out, 17 t, 18 the returned density (output slots,
// io mask true; written once, never read: pre-state ignored, domain [0, 1] arbitrary, adjoint 0 on exit).
// Units as in test_rkf45_step.cpp: every argument and output in a power-of-two unit U (exact rescaling): t0, t1, t 2^90,
// h 2^83, r 2^28, P 2^40, T 2^10, dr/dm 2^-63, dP/dm 2^-50, dT/dm 2^-80, Mtot 2^92, rho 1; domains and hand points are
// declared in cgs and divided by U in make_spec.
// Paths. The step-size control is not differentiated: a retried attempt's step is the constant hn, so V1 (which
// differentiates the control by finite differences) holds only where the first attempt is accepted. Every case's
// domain keeps the random points there (probed: reuse = 0 starts from the consistent derivative and is accepted
// first time at eps_rel = 1e-8, error ratio r < 0.01 with 5e24 <= h <= 2e25; reuse = 1 with an independent dydt_in at
// eps_rel = 1e-3, r in [0.01, 0.3]; the retry threshold is r > 1.1), so the recorded count n = 1 at x +- h. Retries
// (n >= 2) are V2/V3 hand points: dual<T> and the adjoint both treat the retried step as a constant (same path).
// Final-step clip bf (hs > t1 - t0): "step" cases have t1 - t0 >= 5e26 >> h, "final" cases t0 in [2.000e27, 2.001e27],
// t1 in [2.003e27, 2.004e27], so t1 - t0 <= 4e24 < h - 1e24, both >= 10 FD steps (t0/t1 steps ~1.2e22) from the
// switch. Both reuse arms, both dir arms, phases 0, 1, 2, 5, 6 (P, T, rho_guess ranges from test_rkf45_step.cpp;
// eos_density's start and count switches move the result below V1's resolution there).
// Hand points. V1: the default start rho_guess = -1; dt < 0 (t1 < t0: never clipped for h > 0); dydt_in = 0 (reuse
// = 1). V2/V3: the tie h == t1 - t0 = 2^83 exactly (not clipped, t = t0 + h); retries with an inconsistent dydt_in and
// h = 8e25 (step accepted at 0.146 h: at least two rejections, n >= 3); h = 2e26 clipped to t1 - t0 = 8e25 or 1.8e26,
// rejected and retried (the clipped first attempt, then unclipped constant steps); h = 2e26 accepted unclipped.
// Not exercised: status = 2 (GSL_EBADFUNC) needs a non-finite right-hand side, where the mirrored hydro_rhs_adj /
// rkf45_step_adj evaluate partials at NaN values (0 * NaN in the input adjoints), so V1-V3 cannot compare; status = 1
// (GSL_FAILURE) needs an error that does not shrink with the step before t + h == t, which finite inputs at these
// tolerances do not produce; it differs from acceptance only in the non-differentiated h_next and status.
namespace {

constexpr int NA = 19;
using pt = std::array<double, NA>;

constexpr double U[NA] = {0x1p90, 0x1p83, 0x1p90, 0x1p28, 0x1p40,  0x1p10,  0x1p-63, 0x1p-50, 0x1p-80, 1.0,
                          0x1p92, 0x1p28, 0x1p40, 0x1p10, 0x1p-63, 0x1p-50, 0x1p-80, 0x1p90,  1.0};

struct ecase {
    const char* name;
    int dir;
    int phase;
    int reuse;
    double eps_rel;
    bool final_step;
    double P_lo, P_hi, T_lo, T_hi, g_lo, g_hi;
    std::vector<pt> v1;    // cgs, outputs 0
    std::vector<pt> v23;   // cgs, outputs 0
};

// A cgs point: (t0, h, t1, r, P, T, dr/dm, dP/dm, dT/dm, rho_guess, Mtot); output slots 0.
pt P11(double t0, double h, double t1, double r, double P, double T, double kr, double kP, double kT, double g,
       double M) {
    return pt{t0, h, t1, r, P, T, kr, kP, kT, g, M, 0, 0, 0, 0, 0, 0, 0, 0};
}

std::vector<ecase> make_cases() {
    std::vector<ecase> cs;
    for (int dir : {+1, -1}) {
        const double s = double(dir);
        const bool in = dir > 0;
        // reuse = 0, not clipped
        cs.push_back(ecase{in ? "evolve_step 0 Fe hcp reuse0 step in" : "evolve_step 1 Fe liquid reuse0 step out", dir,
                           in ? 0 : 1, 0, 1e-8, false, 1e12, in ? 8e12 : 4e12, 300.0, in ? 3500.0 : 5000.0, -1.0, 20.0,
                           {P11(2e27, 1e25, 2.8e27, 3e8, 1.9e12, 1500.0, 0, 0, 0, -1.0, 5e27),
                            P11(2e27, 1e25, 1.5e27, 3e8, 1.9e12, 1500.0, 0, 0, 0, 14.0, 5e27)},
                           {}});
        // reuse = 0, final step (clipped)
        cs.push_back(ecase{in ? "evolve_step 2 Fo reuse0 final in" : "evolve_step 0 Fe hcp reuse0 final out", dir,
                           in ? 2 : 0, 0, 1e-8, true, 1e12, in ? 4.3e12 : 8e12, 300.0, in ? 4000.0 : 3500.0, -1.0,
                           in ? 7.0 : 20.0,
                           {P11(2.0005e27, 1e25, 2.0035e27, 3e8, 2.2e12, 1500.0, 0, 0, 0, -1.0, 5e27)},
                           {P11(0x1p91, 0x1p83, 0x1p91 + 0x1p83, 3e8, 2.2e12, 1500.0, 0, 0, 0, 5.0, 5e27)}});
        // reuse = 1, not clipped
        cs.push_back(ecase{in ? "evolve_step 5 Brg reuse1 step in" : "evolve_step 2 Fo reuse1 step out", dir,
                           in ? 5 : 2, 1, 1e-3, false, 1e12, in ? 6.3e12 : 4.3e12, 300.0, 4000.0, in ? 3.5 : -1.0,
                           in ? 8.5 : 7.0,
                           {P11(2e27, 1e25, 2.8e27, 3e8, 2.2e12, 1500.0, s * 2e-19, -s * 3e-15, -s * 1e-24, 5.0, 5e27),
                            P11(2e27, 1e25, 2.8e27, 3e8, 2.2e12, 1500.0, 0.0, 0.0, 0.0, 5.0, 5e27)},
                           {P11(2e27, 8e25, 2.8e27, 3e8, 2.2e12, 3000.0, s * 2e-19, -s * 3e-15, 1e-22, 5.0, 5e27),
                            P11(2e27, 2e26, 2.8e27, 3e8, 2.2e12, 2500.0, s * 2e-19, -s * 3e-15, 5e-24, 5.0, 5e27)}});
        // reuse = 1, final step (clipped)
        cs.push_back(ecase{in ? "evolve_step 6 PPv reuse1 final in" : "evolve_step 6 PPv reuse1 final out", dir, 6, 1,
                           1e-3, true, 1e12, 6.5e12, 300.0, 4000.0, -1.0, 9.0,
                           {P11(2.0005e27, 1e25, 2.0035e27, 3e8, 3.5e12, 1500.0, s * 1e-19, -s * 3e-15, -s * 1e-24,
                                -1.0, 5e27)},
                           {P11(2e27, 2e26, 2.08e27, 3e8, 3.5e12, 3000.0, s * 6e-19, -s * 3e-15, 1e-23, 5.0, 5e27),
                            P11(2e27, 2e26, 2.18e27, 3e8, 3.5e12, 3000.0, s * 6e-19, -s * 3e-15, 1e-23, 5.0, 5e27)}});
    }
    return cs;
}

aad::verify::io_spec<NA> make_spec(const ecase& c) {
    const double s = double(c.dir);
    auto sgn = [&](double lo, double hi) { return s > 0 ? aad::verify::range{lo, hi} : aad::verify::range{-hi, -lo}; };
    const aad::verify::range t0r = c.final_step ? aad::verify::range{2.000e27, 2.001e27} : aad::verify::range{1e27, 2e27};
    const aad::verify::range t1r = c.final_step ? aad::verify::range{2.003e27, 2.004e27} : aad::verify::range{2.5e27, 3e27};
    const aad::verify::range cgs[NA] = {t0r, {5e24, 2e25}, t1r, {2e8, 4e8}, {c.P_lo, c.P_hi}, {c.T_lo, c.T_hi},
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
               auto& t0, auto& h, auto& t1, auto& r, auto& P, auto& T, auto& kr, auto& kP, auto& kT, auto& g, auto& M,
               auto& o0, auto& o1, auto& o2, auto& d0, auto& d1, auto& d2, auto& tt, auto& rho) {
        using S = std::remove_reference_t<decltype(t0)>;
        const S y0[3] = {S(U[3]) * r, S(U[4]) * P, S(U[5]) * T};
        const S k1[3] = {S(U[6]) * kr, S(U[7]) * kP, S(U[8]) * kT};
        S y[3];
        S d[3];
        S t;
        aad::scalar_t<S> hn;
        int st;
        const S rh = evolve_step(S(U[0]) * t0, y0, S(U[1]) * h, S(U[2]) * t1, k1, reuse, S(U[9]) * g, S(U[10]) * M,
                                 S(eps), dir, ph, y, d, t, hn, st);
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
        aad::ad<double> t0(U[0] * s[0]->v), h(U[1] * s[1]->v), t1(U[2] * s[2]->v), g(U[9] * s[9]->v),
            M(U[10] * s[10]->v);
        aad::ad<double> y0[3], k1[3], y[3], d[3], t, out;
        for (int i = 0; i < 3; ++i) {
            y0[i].v = U[3 + i] * s[3 + i]->v;
            k1[i].v = U[6 + i] * s[6 + i]->v;
            y[i].a = s[11 + i]->a / U[11 + i];
            d[i].a = s[14 + i]->a / U[14 + i];
        }
        t.a = s[17]->a / U[17];
        out.a = s[18]->a / U[18];
        double hn;
        int st;
        evolve_step_adj(t0, y0, h, t1, k1, reuse, g, M, eps, dir, ph, y, d, t, hn, st, out);
        s[0]->a += U[0] * t0.a;
        s[1]->a += U[1] * h.a;
        s[2]->a += U[2] * t1.a;
        s[9]->a += U[9] * g.a;
        s[10]->a += U[10] * M.a;
        for (int i = 0; i < 3; ++i) {
            s[3 + i]->a += U[3 + i] * y0[i].a;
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
    for (const auto& c : make_cases()) ::aad::verify::v1_io(make_spec(c), forward_at(c), adjoint_at(c));
}
TEST_CASE("V2 dot-product: evolve_step") {
    for (const auto& c : make_cases()) ::aad::verify::v2_io(make_spec(c), forward_at(c), adjoint_at(c));
}
TEST_CASE("V3 contract: evolve_step") {
    for (const auto& c : make_cases()) ::aad::verify::v3_io(make_spec(c), forward_at(c), adjoint_at(c));
}
