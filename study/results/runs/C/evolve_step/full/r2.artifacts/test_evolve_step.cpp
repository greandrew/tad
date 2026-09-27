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
// status) -> rho: t0, y0 = (r cm, P microbar, T K), h, t1 (g), dydt_in = dy/dm at t0, rho_guess (g/cm^3) and Mtot (g)
// differentiated; reuse, eps_rel, dir, phase are R7 parameters fixed per case in the wrapper lambdas; h_next and status
// are the non-differentiated outputs (DESIGN §4, R7), not checked. Eight differentiated outputs, so the `_io` drivers
// run on a flat argument list: 0 t0, 1-3 y0, 4 h, 5 t1, 6-8 dydt_in, 9 rho_guess, 10 Mtot (pure inputs), 11-13 y,
// 14-16 dydt_out, 17 t, 18 the returned density (output slots, io mask true; written once, never read: pre-state
// ignored, domain [0, 1] arbitrary, adjoint 0 on exit).
// Units (as test_rkf45_step.cpp): every argument and output is expressed in a power-of-two unit U (exact rescaling):
// t0, t1, t 2^90, h 2^83, r 2^28, P 2^40, T 2^10, dr/dm 2^-63, dP/dm 2^-50, dT/dm 2^-80, Mtot 2^92, rho 1. Domains and
// hand points are declared in cgs and divided by U in make_spec.
// Branches and the recorded retry count: the step control is not differentiated (a retried step is S(hn), a
// constant), so a retry is not a kink the tangent sees but a different function for a finite difference; V1 points
// are accepted at the first attempt with the control ratio far below its rejection threshold 1.1 (h a fraction of the
// accepted step at the case's tolerance), and a retried attempt (an 8x step, from a MAGRATHEA run, test_evolve_step
// primal golden row 83 with the start derivative recomputed) is a V2/V3 point. The final-step clip (hs > dt) is
// recorded in bf: the clip case keeps h > t1 - t0 at every random point with a margin >> 10h, the other cases keep
// t1 - t0 >> h, and a V1 hand point in the clip case sits on the unclipped side (dt - h = 5e23 > 10h); V2/V3 add h ==
// t1 - t0 exactly (unclipped arm). reuse = 0 computes the start derivative (dydt_in unread: adjoint 0); reuse = 1 takes
// dydt_in as k1, which is random and so inconsistent with the state: that case runs at eps_rel = 1e-2 so the embedded
// error of the inconsistent start stays far below the tolerance. At every point the first attempt is accepted with
// h_next / h >= 1.9 (control ratio <= 0.01) or clipped to t1 with a step below the other cases'. Non-finite paths
// (GSL_EBADFUNC) are not tested: a failed right-hand side leaves NaN partials in the mirrored hydro_rhs_adj /
// rkf45_step_adj calls, whose 0 * NaN reaches the input adjoints even where the outputs are finite copies of the inputs
// (start derivative failed, P < 0: observed NaN in t0, y0, Mtot adjoints); test_rkf45_step.cpp excludes them too; the
// failure status (step below one ulp of t) differs from acceptance only in the
// non-differentiated outputs. Callee switches (eos_density's start test and recorded Newton count, debye3) move the
// result below V1's resolution (test_eos_density.cpp, test_rkf45_step.cpp). Geometry and state ranges follow
// test_rkf45_step.cpp: every stage time stays below Mtot (outside-in needs Mtot - x > 0).
namespace {

constexpr int NA = 19;
constexpr int NI = 11;
using pt = std::array<double, NA>;

constexpr double U[NA] = {0x1p90, 0x1p28,  0x1p40,  0x1p10,  0x1p83, 0x1p90, 0x1p-63, 0x1p-50, 0x1p-80, 1.0,
                          0x1p92, 0x1p28,  0x1p40,  0x1p10,  0x1p-63, 0x1p-50, 0x1p-80, 0x1p90, 1.0};

struct ecase {
    const char* name;
    int dir;
    int phase;
    int reuse;
    double eps_rel;
    aad::verify::range cgs[NI];   // domains of the inputs, cgs
    std::vector<pt> v1;           // cgs, outputs 0
    std::vector<pt> v23;          // cgs, outputs 0
};

// A cgs point: (t0, r, P, T, h, t1, k_r, k_P, k_T, rho_guess, Mtot); output slots 0.
pt P11(double t0, double r, double P, double T, double h, double t1, double kr, double kP, double kT, double g,
       double M) {
    return pt{t0, r, P, T, h, t1, kr, kP, kT, g, M, 0, 0, 0, 0, 0, 0, 0, 0};
}

std::vector<ecase> make_cases() {
    using R = aad::verify::range;
    std::vector<ecase> cs;
    // inside-out, Fe hcp, start derivative computed, no clip
    cs.push_back(ecase{"evolve_step in Fe hcp fresh", +1, 0, 0, 1e-12,
                       {R{1e27, 3e27}, R{2e8, 4e8}, R{1e12, 8e12}, R{300.0, 3500.0}, R{1e24, 4e24}, R{3.5e27, 3.9e27},
                        R{3e-20, 6e-19}, R{-1.7e-14, -2e-16}, R{-4e-24, -1e-25}, R{-1.0, 20.0}, R{4e27, 6e27}},
                       {P11(2e27, 3e8, 4.4e12, 1500.0, 2e24, 3.7e27, 1e-19, -3e-15, -1e-24, -1.0, 5e27)},
                       {}});
    // outside-in, Brg, start derivative computed, no clip; V2/V3: an 8x step retried once (golden row 83)
    cs.push_back(ecase{"evolve_step out Brg fresh", -1, 5, 0, 1e-12,
                       {R{1e27, 3e27}, R{2e8, 4e8}, R{1e12, 6.3e12}, R{300.0, 4000.0}, R{1e24, 4e24},
                        R{3.5e27, 3.9e27}, R{-6e-19, -3e-20}, R{2e-16, 1.7e-14}, R{1e-25, 4e-24}, R{3.5, 8.5},
                        R{4e27, 6e27}},
                       {P11(2e27, 3e8, 1.2e12, 427.0, 2e24, 3.7e27, -2e-19, 3e-15, 1e-24, -1.0, 5e27)},
                       {P11(1.7242038253797393e+27, 541311055.77118766, 409515981262.56738, 360.12647353495777,
                            4.0913176532654876e+26, 4.4209210499999997e+27, -5.7973123476167334e-20,
                            2.8123260846107295e-16, 3.0098943490875156e-26, 4.6845690154279591,
                            6.2708099999999999e+27)}});
    // inside-out, Fe hcp, start derivative reused (random dydt_in), no clip
    cs.push_back(ecase{"evolve_step in Fe hcp reuse", +1, 0, 1, 1e-2,
                       {R{1e27, 3e27}, R{2e8, 4e8}, R{1e12, 8e12}, R{300.0, 3500.0}, R{2e23, 5e23}, R{3.5e27, 3.9e27},
                        R{3e-20, 6e-19}, R{-1.7e-14, -2e-16}, R{-4e-24, -1e-25}, R{-1.0, 20.0}, R{4e27, 6e27}},
                       {P11(2e27, 3e8, 4.4e12, 1500.0, 3e23, 3.7e27, 0.0, 0.0, 0.0, 14.8, 5e27)},
                       {}});
    // outside-in, PPv, start derivative computed, final-step clip at every random point (t1 - t0 < h)
    cs.push_back(ecase{"evolve_step out PPv clip", -1, 6, 0, 1e-12,
                       {R{2.000e27, 2.001e27}, R{2e8, 4e8}, R{1e12, 6.5e12}, R{300.0, 4000.0}, R{3e24, 6e24},
                        R{2.0015e27, 2.0025e27}, R{-6e-19, -3e-20}, R{2e-16, 1.7e-14}, R{1e-25, 4e-24}, R{-1.0, 9.0},
                        R{4e27, 6e27}},
                       {P11(2.0005e27, 3e8, 3.5e12, 1500.0, 2.5e24, 2.0005e27 + 3e24, -1e-19, 3e-15, 1e-24, -1.0, 5e27)},
                       {P11(2.0005e27, 3e8, 3.5e12, 1500.0, (2.0005e27 + 3e24) - 2.0005e27, 2.0005e27 + 3e24, -1e-19,
                            3e-15, 1e-24, -1.0, 5e27)}});
    return cs;
}

aad::verify::io_spec<NA> make_spec(const ecase& c) {
    aad::verify::io_spec<NA> sp{c.name, {}, {}, {}, {}};
    for (int i = 0; i < NA; ++i) {
        sp.io[i] = (i >= NI);
        sp.domain[i] = (i >= NI) ? aad::verify::range{0, 1} : aad::verify::range{c.cgs[i].lo / U[i], c.cgs[i].hi / U[i]};
    }
    auto scale = [](pt p) { for (int i = 0; i < NI; ++i) p[i] /= U[i]; return p; };
    for (const auto& p : c.v1) sp.v1_points.push_back(scale(p));
    for (const auto& p : c.v23) sp.v23_points.push_back(scale(p));
    return sp;
}

// Forward on double / long double / dual: unscale the inputs, call, rescale the outputs.
auto forward_at(const ecase& c) {
    return [dir = c.dir, ph = c.phase, reuse = c.reuse, eps = c.eps_rel](
               auto& t0, auto& r, auto& P, auto& T, auto& h, auto& t1, auto& kr, auto& kP, auto& kT, auto& g, auto& Mtot,
               auto& o0, auto& o1, auto& o2, auto& d0, auto& d1, auto& d2, auto& t, auto& rho) {
        using S = std::remove_reference_t<decltype(t0)>;
        const S y0[3] = {S(U[1]) * r, S(U[2]) * P, S(U[3]) * T};
        const S din[3] = {S(U[6]) * kr, S(U[7]) * kP, S(U[8]) * kT};
        S y[3];
        S d[3];
        S tt;
        aad::scalar_t<S> hn;
        int status;
        const S rh = evolve_step(S(U[0]) * t0, y0, S(U[4]) * h, S(U[5]) * t1, din, reuse, S(U[9]) * g, S(U[10]) * Mtot,
                                 S(eps), dir, ph, y, d, tt, hn, status);
        o0 = S(1.0 / U[11]) * y[0];
        o1 = S(1.0 / U[12]) * y[1];
        o2 = S(1.0 / U[13]) * y[2];
        d0 = S(1.0 / U[14]) * d[0];
        d1 = S(1.0 / U[15]) * d[1];
        d2 = S(1.0 / U[16]) * d[2];
        t = S(1.0 / U[17]) * tt;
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
        int status;
        evolve_step_adj(t0, y0, h, t1, din, reuse, g, Mtot, eps, dir, ph, y, d, t, hn, status, out);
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
    for (const auto& c : make_cases()) ::aad::verify::v1_io(make_spec(c), forward_at(c), adjoint_at(c));
}
TEST_CASE("V2 dot-product: evolve_step") {
    for (const auto& c : make_cases()) ::aad::verify::v2_io(make_spec(c), forward_at(c), adjoint_at(c));
}
TEST_CASE("V3 contract: evolve_step") {
    for (const auto& c : make_cases()) ::aad::verify::v3_io(make_spec(c), forward_at(c), adjoint_at(c));
}
