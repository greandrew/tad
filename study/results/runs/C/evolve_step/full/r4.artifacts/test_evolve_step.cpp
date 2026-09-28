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
// differentiated; reuse, eps_rel, dir and phase are R7 and fixed per case in the wrapper lambdas; h_next and status are
// non-differentiated outputs (DESIGN §4, R7), not checked. Eight differentiated outputs, so the `_io` drivers run on a
// flat argument list: 0 t0, 1-3 y0, 4 h, 5 t1, 6-8 dydt_in, 9 rho_guess, 10 Mtot (pure inputs), 11-13 y, 14-16
// dydt_out, 17 t, 18 the returned density (output slots, io mask true; written once, never read by the caller:
// pre-state ignored, domain [0, 1] arbitrary, adjoint 0 on exit).
// Units: as in test_rkf45_step.cpp every argument and output is expressed in a power-of-two unit U (exact rescaling,
// the forward's arithmetic is unchanged): t0, t1, t 2^90, h 2^83, r 2^28, P 2^40, T 2^10, dr/dm 2^-63, dP/dm 2^-50,
// dT/dm 2^-80, Mtot 2^92, rho 1. Domains and hand points are declared in cgs and divided by U in make_spec.
// Geometry, P, T, rho_guess and dydt_in domains follow test_rkf45_step.cpp (Mtot - x > 0 for outside-in; every density
// converges; dydt_in carries the sign of each direction's physical derivative).
// Paths (the forward's exits; each case keeps one per point, checked when the cases were set up):
//  - reset (reuse = 0, eps_rel = 1e-10, h in [2e24, 8e24], phases 0, 2, 5): start derivative from hydro_rhs, first
//    attempt accepted with margin (suggested next step >= 1.33 h, i.e. error ratio <= 0.1 against the 1.1 threshold).
//  - reuse (reuse = 1, eps_rel = 1e-2, h in [5e24, 2e25]): the random dydt_in is the start derivative; it is not the true
//    derivative, so at eps_rel = 1e-10 every full-size attempt is rejected; at 1e-2 the first is accepted (next >= 1.65 h).
//  - final (reuse = 1, eps_rel = 1e-2, t1 - t0 in [3e24, 8e24] < h in [1.5e25, 2e25]): the step is clipped to t1 - t0
//    (>= 7e24 from the clip threshold; V1 steps <= 1.2e22) and accepted: t = t1, h_next = h.
//  - retry (reuse = 1, eps_rel = 1e-14) and failure (eps_rel = 0: no step meets the tolerance, each is cut by 5 until it
//    no longer moves t, status 1): about 14-20 rejected attempts; the last step is <= 6e-10 h.
//  - badstart (reuse = 0, P < 0): eos_density returns NaN, the start derivative is not finite, status 2; the outputs
//    are the inputs y0, dydt_in, t0 and rho_guess (identity, the mirror of the NaN start call carries zero seeds).
//  - reset retry (reuse = 0, h in [4e25, 8e25]) and final retry (reuse = 1, eps_rel = 1e-10, final geometry):
//    full-size attempts rejected and retried (1-2 retries, resp. clipped then about 8 retries): V2/V3 only, see below.
// V1 and the step-size control: a retried step is the control's suggestion on values, S(hn), which the forward declares
// not differentiated (R7); a central difference on f<long double> differentiates through it, so V1 has no reference on
// a path whose accepted step is a full-size retry; those cases (v1 = false) run V2/V3 only. In the retry and failure
// cases the last step is <= 6e-10 h, so the control's contribution is below V1 resolution (as for a recorded-count
// change, DESIGN §9) and they keep V1. The accept/reject decision is a kink: at every V1 point the error ratio is far
// below 1.1 (accepted first attempts) or far above it (every rejection in the retry and failure cases).
//  - badstep (exit B: reuse = 1, dP/dm in [-1e-10, -3e-11] for both directions, h >= 5e24, P <= 8e12): the stage-2
//    pressure P + h dP/dm / 4 <= -2.9e13 < 0, so eos_density returns NaN, every later stage is NaN and the first attempt
//    fails the finiteness test (status 2). The outputs are y0, t0 and rho_guess (every stage density is NaN, so the
//    guess is carried through unchanged); dydt_out holds the attempt's NaN end derivative, so these cases' wrappers
//    report it as 0 in the forward and seed it with 0 in the adjoint (its mirror then carries zero seeds through the
//    NaN partials, DESIGN §3 zero seeds) and V1-V3 check y, t and the density.
// Callee switches (eos_density's start / limiter / recorded count, debye3) move the result by less than
// V1 resolves (test_rkf45_step.cpp).
// Hand points: V1 rho_guess = 0.9 (reset; >= 10h from eos_density's 0.5 start test) and the default start -1 (reuse);
// V2/V3 in the final cases h == t1 - t0 exactly (193 * 2^83 - 192 * 2^83 = 2^83: no clip, t = t0 + h, on the
// threshold) and h one ulp above it (clipped).
namespace {

constexpr int NA = 19;
using pt = std::array<double, NA>;

// 0 t0, 1-3 y0, 4 h, 5 t1, 6-8 dydt_in, 9 rho_guess, 10 Mtot | 11-13 y, 14-16 dydt_out, 17 t, 18 density
constexpr double U[NA] = {0x1p90, 0x1p28, 0x1p40, 0x1p10, 0x1p83, 0x1p90, 0x1p-63, 0x1p-50, 0x1p-80, 1.0,
                          0x1p92, 0x1p28, 0x1p40, 0x1p10, 0x1p-63, 0x1p-50, 0x1p-80, 0x1p90, 1.0};

struct ecase {
    const char* name;
    int dir;
    int phase;
    int reuse;
    double eps_rel;
    bool v1;   // false: the accepted step is a full-size retry (see above), V2/V3 only
    aad::verify::range t0, h, t1, P, T, g;
    std::vector<pt> v1_pts;    // cgs, outputs 0
    std::vector<pt> v23_pts;   // cgs, outputs 0
    bool exit_b = false;       // true: dydt_out is NaN on this path; reported 0 and seeded 0 (see above)
    aad::verify::range kP{};   // dP/dm domain (cgs) when exit_b; otherwise the direction's physical sign (make_spec)
};

// A cgs point: (t0, r, P, T, h, t1, dr/dm, dP/dm, dT/dm, rho_guess, Mtot); output slots 0.
pt P11(double t0, double r, double P, double T, double h, double t1, double kr, double kP, double kT, double g,
       double M) {
    return pt{t0, r, P, T, h, t1, kr, kP, kT, g, M, 0, 0, 0, 0, 0, 0, 0, 0};
}

constexpr aad::verify::range t0_std{1e27, 3e27}, t1_far{3.5e27, 3.9e27};
constexpr aad::verify::range t0_fin{2e27, 2.001e27}, h_fin{1.5e25, 2e25}, t1_fin{2.004e27, 2.008e27};
constexpr aad::verify::range T_std{300.0, 3500.0};

std::vector<ecase> make_cases() {
    std::vector<ecase> cs;
    for (int dir : {+1, -1}) {
        const double s = double(dir);
        const bool in = dir > 0;
        const double tq = 192.0 * 0x1p83, hq = 0x1p83;
        const pt on_clip = P11(tq, 3e8, 4.4e12, 1500.0, hq, tq + hq, s * 1e-19, -s * 3e-15, -s * 1e-24, -1.0, 5e27);
        pt above_clip = on_clip;
        above_clip[4] = hq * (1.0 + 0x1p-52);
        cs.push_back(ecase{in ? "evolve_step 0 reset in" : "evolve_step 0 reset out", dir, 0, 0, 1e-10, true, t0_std,
                           {2e24, 8e24}, t1_far, {1e12, 8e12}, T_std, {-1.0, 20.0},
                           {P11(2e27, 3e8, 4.4e12, 1500.0, 5e24, 3.7e27, 0, 0, 0, 0.9, 5e27)}, {}});
        cs.push_back(ecase{in ? "evolve_step 2 reset in" : "evolve_step 2 reset out", dir, 2, 0, 1e-10, true, t0_std,
                           {2e24, 8e24}, t1_far, {1e12, 4.3e12}, T_std, {-1.0, 7.0}, {}, {}});
        cs.push_back(ecase{in ? "evolve_step 5 reset in" : "evolve_step 5 reset out", dir, 5, 0, 1e-10, true, t0_std,
                           {2e24, 8e24}, t1_far, {1e12, 6.3e12}, T_std, {3.5, 8.5}, {}, {}});
        cs.push_back(ecase{in ? "evolve_step 0 reuse in" : "evolve_step 0 reuse out", dir, 0, 1, 1e-2, true, t0_std,
                           {5e24, 2e25}, t1_far, {1e12, 8e12}, T_std, {-1.0, 20.0},
                           {P11(2e27, 3e8, 4.4e12, 1500.0, 1e25, 3.7e27, s * 1e-19, -s * 3e-15, -s * 1e-24, -1.0, 5e27)},
                           {}});
        cs.push_back(ecase{in ? "evolve_step 0 final in" : "evolve_step 0 final out", dir, 0, 1, 1e-2, true, t0_fin,
                           h_fin, t1_fin, {1e12, 8e12}, T_std, {-1.0, 20.0}, {}, {on_clip, above_clip}});
        cs.push_back(ecase{in ? "evolve_step 0 retry in" : "evolve_step 0 retry out", dir, 0, 1, 1e-14, true, t0_std,
                           {5e24, 2e25}, t1_far, {1e12, 8e12}, T_std, {-1.0, 20.0}, {}, {}});
        cs.push_back(ecase{in ? "evolve_step 0 failure in" : "evolve_step 0 failure out", dir, 0, 1, 0.0, true, t0_std,
                           {5e24, 2e25}, t1_far, {1e12, 8e12}, T_std, {-1.0, 20.0}, {}, {}});
        cs.push_back(ecase{in ? "evolve_step 0 badstart in" : "evolve_step 0 badstart out", dir, 0, 0, 1e-10, true,
                           t0_std, {5e24, 2e25}, t1_far, {-8e12, -1e12}, T_std, {-1.0, 20.0}, {}, {}});
        cs.push_back(ecase{in ? "evolve_step 0 reset retry in" : "evolve_step 0 reset retry out", dir, 0, 0, 1e-10,
                           false, t0_std, {4e25, 8e25}, t1_far, {1e12, 8e12}, T_std, {-1.0, 20.0}, {}, {}});
        cs.push_back(ecase{in ? "evolve_step 0 final retry in" : "evolve_step 0 final retry out", dir, 0, 1, 1e-10,
                           false, t0_fin, h_fin, t1_fin, {1e12, 8e12}, T_std, {-1.0, 20.0}, {}, {on_clip, above_clip}});
        cs.push_back(ecase{in ? "evolve_step 0 badstep in" : "evolve_step 0 badstep out", dir, 0, 1, 1e-2, true, t0_std,
                           {5e24, 2e25}, t1_far, {1e12, 8e12}, T_std, {-1.0, 20.0}, {}, {}, true, {-1e-10, -3e-11}});
    }
    return cs;
}

aad::verify::io_spec<NA> make_spec(const ecase& c) {
    const double s = double(c.dir);
    auto sgn = [&](double lo, double hi) { return s > 0 ? aad::verify::range{lo, hi} : aad::verify::range{-hi, -lo}; };
    const aad::verify::range cgs[NA] = {c.t0, {2e8, 4e8}, c.P, c.T, c.h, c.t1,
                                        sgn(3e-20, 6e-19), c.exit_b ? c.kP : sgn(-1.7e-14, -2e-16), sgn(-4e-24, -1e-25), c.g,
                                        {4e27, 6e27}, {0, 1}, {0, 1}, {0, 1}, {0, 1}, {0, 1}, {0, 1}, {0, 1}, {0, 1}};
    aad::verify::io_spec<NA> sp{c.name, {}, {}, {}, {}};
    for (int i = 0; i < NA; ++i) {
        sp.io[i] = (i >= 11);
        sp.domain[i] = (i >= 11) ? cgs[i] : aad::verify::range{cgs[i].lo / U[i], cgs[i].hi / U[i]};
    }
    auto scale = [](pt p) { for (int i = 0; i < 11; ++i) p[i] /= U[i]; return p; };
    for (const auto& p : c.v1_pts) sp.v1_points.push_back(scale(p));
    for (const auto& p : c.v23_pts) sp.v23_points.push_back(scale(p));
    return sp;
}

// Forward on double / long double / dual: unscale the inputs, call, rescale the outputs.
auto forward_at(const ecase& c) {
    return [dir = c.dir, ph = c.phase, re = c.reuse, eps = c.eps_rel, xb = c.exit_b](
               auto& t0, auto& r, auto& P, auto& T, auto& h, auto& t1, auto& kr, auto& kP, auto& kT, auto& g,
               auto& Mtot, auto& o0, auto& o1, auto& o2, auto& d0, auto& d1, auto& d2, auto& tt, auto& rho) {
        using S = std::remove_reference_t<decltype(t0)>;
        const S y0[3] = {S(U[1]) * r, S(U[2]) * P, S(U[3]) * T};
        const S din[3] = {S(U[6]) * kr, S(U[7]) * kP, S(U[8]) * kT};
        S y[3];
        S d[3];
        S tn;
        aad::scalar_t<S> hn;
        int status = -1;
        const S rh = evolve_step(S(U[0]) * t0, y0, S(U[4]) * h, S(U[5]) * t1, din, re, S(U[9]) * g, S(U[10]) * Mtot,
                                 S(eps), dir, ph, y, d, tn, hn, status);
        o0 = S(1.0 / U[11]) * y[0];
        o1 = S(1.0 / U[12]) * y[1];
        o2 = S(1.0 / U[13]) * y[2];
        d0 = xb ? S(0) : S(1.0 / U[14]) * d[0];   // exit B: NaN end derivative reported as 0
        d1 = xb ? S(0) : S(1.0 / U[15]) * d[1];
        d2 = xb ? S(0) : S(1.0 / U[16]) * d[2];
        tt = S(1.0 / U[17]) * tn;
        rho = S(1.0 / U[18]) * rh;
    };
}

// Adjoint: the same unit changes on ad<double> (test code only): input values times U, output seeds times 1/U;
// input adjoints accumulate times U, output values reported times 1/U, output adjoints (0 on exit) copied back.
auto adjoint_at(const ecase& c) {
    return [dir = c.dir, ph = c.phase, re = c.reuse, eps = c.eps_rel, xb = c.exit_b](auto&... a) {
        aad::ad<double>* s[NA] = {&a...};
        aad::ad<double> t0(U[0] * s[0]->v), h(U[4] * s[4]->v), t1(U[5] * s[5]->v), g(U[9] * s[9]->v),
            Mtot(U[10] * s[10]->v);
        aad::ad<double> y0[3], din[3], y[3], d[3], tt, out;
        for (int i = 0; i < 3; ++i) {
            y0[i].v = U[1 + i] * s[1 + i]->v;
            din[i].v = U[6 + i] * s[6 + i]->v;
            y[i].a = s[11 + i]->a / U[11 + i];
            d[i].a = xb ? 0.0 : s[14 + i]->a / U[14 + i];   // exit B: dydt_out seeded with 0
        }
        tt.a = s[17]->a / U[17];
        out.a = s[18]->a / U[18];
        double hn = 0.0;
        int status = -1;
        evolve_step_adj(t0, y0, h, t1, din, re, g, Mtot, eps, dir, ph, y, d, tt, hn, status, out);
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
            s[14 + i]->v = xb ? 0.0 : d[i].v / U[14 + i];    // exit B: reported as 0, as in the forward
            s[14 + i]->a = d[i].a;
        }
        s[17]->v = tt.v / U[17];
        s[17]->a = tt.a;
        s[18]->v = out.v / U[18];
        s[18]->a = out.a;
    };
}

}  // namespace

TEST_CASE("V1 finite difference: evolve_step") {
    for (const auto& c : make_cases())
        if (c.v1) ::aad::verify::v1_io(make_spec(c), forward_at(c), adjoint_at(c));
}
TEST_CASE("V2 dot-product: evolve_step") {
    for (const auto& c : make_cases()) ::aad::verify::v2_io(make_spec(c), forward_at(c), adjoint_at(c));
}
TEST_CASE("V3 contract: evolve_step") {
    for (const auto& c : make_cases()) ::aad::verify::v3_io(make_spec(c), forward_at(c), adjoint_at(c));
}
