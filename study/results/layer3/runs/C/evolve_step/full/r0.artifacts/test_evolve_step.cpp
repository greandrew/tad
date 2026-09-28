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
// status) -> rho: t0, y0 = (r cm, P microbar, T K), h, t1 (g), dydt_in = dy/dm, rho_guess (g/cm^3) and Mtot (g)
// differentiated; reuse, eps_rel, dir and phase are R7, fixed per case in the wrapper lambdas; h_next and status are
// non-differentiated outputs (DESIGN §4, R7), not checked. Eight differentiated outputs, so the `_io` drivers run on a
// flat argument list: 0 t0, 1-3 y0, 4 h, 5 t1, 6-8 dydt_in, 9 rho_guess, 10 Mtot (pure inputs), 11-13 y, 14-16 dydt_out,
// 17 t, 18 the returned density (output slots, io mask true; written once, never read by the caller: pre-state
// ignored, domain [0, 1] arbitrary, adjoint 0 on exit).
// Units: as test_rkf45_step.cpp, every argument and output in a power-of-two unit U (exact rescaling): t0, t1, t 2^90,
// h 2^83, r 2^28, P 2^40, T 2^10, dr/dm 2^-63, dP/dm 2^-50, dT/dm 2^-80, Mtot 2^92, rho 1 (same unit for y0 and y, for
// dydt_in and dydt_out). Domains and hand points are declared in cgs and divided by U in make_spec.
// Paths. The step-size control is not differentiated (the forward's contract): a retried attempt runs with the
// constant step S(hn), so the derivative of a retried step through hn is deliberately absent, while V1's difference
// quotient sees it. Retries therefore sit in V2/V3 only (V2 checks the adjoint against f<dual>, which drops the same
// dependence), and the random domains keep every attempt accepted first time, far from rkf45_hnew's 1.1 threshold:
// eps_rel = 1e-2 with reuse = 1 (the random dydt_in is not the state's derivative, so the embedded error estimate is
// O(h |dydt_in|)), eps_rel = 1e-9 with reuse = 0 (true truncation error; rmax <= 0.81 at every random point, >= 25 %
// below the threshold, which a V1 step moves by ~1e-5 relative). t1 in [3.5e27, 3.9e27] keeps the random steps
// unclipped; t0 + h < Mtot for outside-in.
// Hand points, V1 (predicates >= 10h from flipping): a clipped final step (dt = h/2, t = t1); h < 0 with dt = -50 h and
// dt = -h/2 (the dt < 0 clip arm): with a negative step the control's increase gives hn < hv but |hn| > |hv|, the
// GSL_FAILURE exit, whose differentiated outputs (y = the attempt, t = tn) are those of an acceptance, so no kink.
// V2/V3: h = 4e26 with dt = 4 h (reset: one or several retries; reuse: accepted) and dt = 0.75 h (reset: clipped
// attempt rejected, retried unclipped; reuse: clipped and accepted).
// Not covered: the two GSL_EBADFUNC exits (start derivative or an attempt not finite). Their differentiated outputs
// include non-finite values, or the reverse sweep pushes zero seeds through infinite partials (0 * inf = NaN in
// hydro_rhs_adj at r = 0); no V1-V3 comparison is possible there (test_rkf45_step.cpp precedent).
// Density-guess switches inside the callees (eos_density's start, limiter and Newton count) are below V1's resolution
// (test_eos_density.cpp); P, T and rho_guess ranges follow test_rkf45_step.cpp per phase.
namespace {

constexpr int NA = 19;
using pt = std::array<double, NA>;

constexpr double U[NA] = {0x1p90,  0x1p28,  0x1p40,  0x1p10,  0x1p83,  0x1p90,  0x1p-63, 0x1p-50, 0x1p-80, 1.0,
                          0x1p92,  0x1p28,  0x1p40,  0x1p10,  0x1p-63, 0x1p-50, 0x1p-80, 0x1p90,  1.0};

struct ecase {
    const char* name;
    int dir;
    int phase;
    int reuse;
    double eps_rel;
    double P_lo, P_hi, T_lo, T_hi, g_lo, g_hi;
    std::vector<pt> v1;    // cgs, outputs 0
    std::vector<pt> v23;   // cgs, outputs 0
};

// A cgs point: (t0, r, P, T, h, t1, k_r, k_P, k_T, rho_guess, Mtot); output slots 0.
pt P11(double t0, double r, double P, double T, double h, double t1, double kr, double kP, double kT, double g,
       double M) {
    return pt{t0, r, P, T, h, t1, kr, kP, kT, g, M, 0, 0, 0, 0, 0, 0, 0, 0};
}

std::vector<ecase> make_cases() {
    std::vector<ecase> cs;
    for (int dir : {+1, -1}) {
        const double s = double(dir);
        for (int reuse : {1, 0}) {
            const double eps = reuse ? 1e-2 : 1e-9;
            cs.push_back(ecase{dir > 0 ? (reuse ? "evolve_step 0 Fe hcp in reuse" : "evolve_step 0 Fe hcp in reset")
                                       : (reuse ? "evolve_step 0 Fe hcp out reuse" : "evolve_step 0 Fe hcp out reset"),
                               dir, 0, reuse, eps, 1e12, 8e12, 300.0, 3500.0, -1.0, 20.0,
                               {P11(2e27, 3e8, 4.4e12, 1500.0, 1e25, 2.005e27, s * 1e-19, -s * 3e-15, -s * 1e-24, -1.0, 5e27),
                                P11(1.5e27, 2.5e8, 2e12, 700.0, 5e24, 3.6e27, s * 7e-20, -s * 2e-15, -s * 1e-24, 14.8, 4.5e27),
                                P11(2e27, 3e8, 4.4e12, 1500.0, -1e25, 1.5e27, s * 1e-19, -s * 3e-15, -s * 1e-24, -1.0, 5e27),
                                P11(2e27, 3e8, 4.4e12, 1500.0, -1e25, 1.995e27, s * 1e-19, -s * 3e-15, -s * 1e-24, 14.8, 5e27)},
                               {P11(2e27, 3e8, 4.4e12, 1500.0, 4e26, 3.6e27, s * 1e-19, -s * 3e-15, -s * 1e-24, -1.0, 5e27),
                                P11(2e27, 3e8, 4.4e12, 1500.0, 4e26, 2.3e27, s * 1e-19, -s * 3e-15, -s * 1e-24, -1.0, 5e27)}});
            cs.push_back(ecase{dir > 0 ? (reuse ? "evolve_step 5 Brg in reuse" : "evolve_step 5 Brg in reset")
                                       : (reuse ? "evolve_step 5 Brg out reuse" : "evolve_step 5 Brg out reset"),
                               dir, 5, reuse, eps, 1e12, 6.3e12, 300.0, 4000.0, 3.5, 8.5,
                               {P11(2e27, 3e8, 1.2e12, 427.0, 1e25, 2.005e27, s * 2e-19, -s * 3e-15, -s * 1e-24, -1.0, 5e27)},
                               {P11(2e27, 3e8, 3e12, 1500.0, 4e26, 3.6e27, s * 2e-19, -s * 3e-15, -s * 1e-24, 5.0, 5e27)}});
        }
    }
    return cs;
}

aad::verify::io_spec<NA> make_spec(const ecase& c) {
    const double s = double(c.dir);
    auto sgn = [&](double lo, double hi) { return s > 0 ? aad::verify::range{lo, hi} : aad::verify::range{-hi, -lo}; };
    const aad::verify::range cgs[NA] = {{1e27, 3e27}, {2e8, 4e8}, {c.P_lo, c.P_hi}, {c.T_lo, c.T_hi},
                                        {5e24, 2e25}, {3.5e27, 3.9e27},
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

auto forward_at(const ecase& c) {
    return [dir = c.dir, ph = c.phase, reuse = c.reuse, eps = c.eps_rel](
               auto& t0, auto& r, auto& P, auto& T, auto& h, auto& t1, auto& kr, auto& kP, auto& kT, auto& g,
               auto& Mtot, auto& o0, auto& o1, auto& o2, auto& d0, auto& d1, auto& d2, auto& tt, auto& rho) {
        using S = std::remove_reference_t<decltype(t0)>;
        const S y0[3] = {S(U[1]) * r, S(U[2]) * P, S(U[3]) * T};
        const S k[3] = {S(U[6]) * kr, S(U[7]) * kP, S(U[8]) * kT};
        S y[3];
        S d[3];
        S tn;
        aad::scalar_t<S> hn;
        int st;
        const S rh = evolve_step(S(U[0]) * t0, y0, S(U[4]) * h, S(U[5]) * t1, k, reuse, S(U[9]) * g, S(U[10]) * Mtot,
                                 S(eps), dir, ph, y, d, tn, hn, st);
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

auto adjoint_at(const ecase& c) {
    return [dir = c.dir, ph = c.phase, reuse = c.reuse, eps = c.eps_rel](auto&... a) {
        aad::ad<double>* s[NA] = {&a...};
        aad::ad<double> t0(U[0] * s[0]->v), h(U[4] * s[4]->v), t1(U[5] * s[5]->v), g(U[9] * s[9]->v),
            Mtot(U[10] * s[10]->v);
        aad::ad<double> y0[3], k[3], y[3], d[3], tn, out;
        for (int i = 0; i < 3; ++i) {
            y0[i].v = U[1 + i] * s[1 + i]->v;
            k[i].v = U[6 + i] * s[6 + i]->v;
            y[i].a = s[11 + i]->a / U[11 + i];
            d[i].a = s[14 + i]->a / U[14 + i];
        }
        tn.a = s[17]->a / U[17];
        out.a = s[18]->a / U[18];
        double hn = 0.0;
        int st = -1;
        evolve_step_adj(t0, y0, h, t1, k, reuse, g, Mtot, eps, dir, ph, y, d, tn, hn, st, out);
        s[0]->a += U[0] * t0.a;
        s[4]->a += U[4] * h.a;
        s[5]->a += U[5] * t1.a;
        s[9]->a += U[9] * g.a;
        s[10]->a += U[10] * Mtot.a;
        for (int i = 0; i < 3; ++i) {
            s[1 + i]->a += U[1 + i] * y0[i].a;
            s[6 + i]->a += U[6 + i] * k[i].a;
            s[11 + i]->v = y[i].v / U[11 + i];
            s[11 + i]->a = y[i].a;
            s[14 + i]->v = d[i].v / U[14 + i];
            s[14 + i]->a = d[i].a;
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
