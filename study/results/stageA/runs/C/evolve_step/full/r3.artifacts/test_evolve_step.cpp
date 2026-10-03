// tests/adjoint/test_evolve_step.cpp — V1/V2/V3 for evolve_step (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierC/evolve_step.hpp"
#include "src/adjoint/evolve_step_adj.hpp"

#include <array>
#include <cmath>
#include <type_traits>
#include <vector>

// evolve_step(t0, y0[3], h, t1, dydt_in[3], reuse, rho_guess, Mtot, eps_rel, dir, phase, y[3], dydt_out[3], t, h_next,
// status) -> rho: t0, y0 = (r cm, P microbar, T K), h, t1 (g), dydt_in = dy/dm, rho_guess (g/cm^3) and Mtot (g)
// differentiated; reuse, eps_rel, dir, phase are R7 and fixed per case in the wrapper lambdas; h_next and status are
// non-differentiated outputs (DESIGN §4, R7), not checked. Eight differentiated outputs, so the `_io` drivers run on a
// flat argument list: 0 t0, 1-3 y0, 4 h, 5 t1, 6-8 dydt_in, 9 rho_guess, 10 Mtot (pure inputs), 11-13 y, 14-16
// dydt_out, 17 t, 18 the returned density (output slots, io mask true; written once, never read: pre-state ignored,
// domain [0, 1] arbitrary, adjoint 0 on exit).
// Units as in test_rkf45_step.cpp: every argument and output in a power-of-two unit U (exact rescaling): t0, t1, t 2^90,
// h 2^83, r 2^28, P 2^40, T 2^10, dr/dm 2^-63, dP/dm 2^-50, dT/dm 2^-80, Mtot 2^92, rho 1. Domains and hand points are
// declared in cgs and divided by U in make_spec; the adjoint wrapper multiplies input values by U, output seeds by 1/U,
// and reports input adjoints times U and output values times 1/U.
// Geometry and per-phase P, T, rho_guess ranges follow test_rkf45_step.cpp (every stage call converges; eos_density's
// internal start/limiter/Newton-count switches move the result below V1's resolution), so every attempt is finite.
// Paths (evolve_step's control): reuse 0 computes the start derivative (hydro_rhs), reuse 1 takes dydt_in; the final-step
// clip fs (h > t1 - t0); accept on the first attempt; rejections with retries; GSL_FAILURE (retry no longer moves t);
// GSL_EBADFUNC at the start (P < 0: eos_density is NaN, the outputs are copies of y0, dydt_in, t0, rho_guess, all
// finite); GSL_EBADFUNC inside the loop (the start derivative is finite, the first attempt's stage 2 has P < 0: phase 1
// below P0, P0 <= 9e5, with h/4 * dP/dm <= -2e7; for dir = -1 dP/dx < 0 needs dydt_in's dP negative (reuse 1) or
// Mtot < t0 (reuse 0), both set for that arm). There y = y0, t = t0 and the density are finite, dydt_out holds the
// attempt's NaN: those cases replace the dydt_out outputs with the constant 0 and seed them 0 (nod), so V1-V3 run on
// y, t and the density, and the zero-seed path through a non-finite rkf45_step_adj is exercised.
// "paths" checks at every V1 and V2/V3 point (random and hand) that the case takes its path: status 0 with t equal to
// the first attempt's (accept), status 0 with a different t (retry), status 1 (failure), status 2 with dydt_out
// finite (= dydt_in: EBADFUNC at the start) or not (EBADFUNC inside the loop).
// V1 runs on the cases whose every point is accepted on the first attempt (eps_rel = 1e-2: the controller's ratio
// rmax <= 1e-2, far from its 1.1 rejection threshold at x +- h, and the same decision in long double), on both EBADFUNC
// cases, and on the failure case (its last step is ~1e-14 h, so the control's share of the difference
// quotient is below V1's resolution; V1 max rel err ~6e-10 there). A retried attempt's step is the control's value hn
// (S(hn): no derivative, DESIGN §4 last paragraph, R7), which f<long double> differentiates through under a finite
// difference but f<dual> and the adjoint do not (measured: V1 err 3e-5 to 0.16 on the retry cases, e.g. dt/dP0 = 0 in
// the adjoint and nonzero in the difference quotient, P0 reaching t only through hn), so the retry cases run V2/V3 only
// (V2's tangent is f<dual>, the specified derivative).
// Clip hand points: V1 at h = dt -+ 3e23 (>= 10 h_fd = 1.2e23 of t0 / t1 on both arms), V2/V3 exactly at h == dt
// (not clipped: hs > dt is false; dt = t1 - t0 is exact by Sterbenz). Other V1 hand points as in test_rkf45_step.cpp:
// rho_guess = -1 (eos_density's default start), dydt_in = 0.
namespace {

constexpr int NA = 19;
using pt = std::array<double, NA>;
using rg = aad::verify::range;

constexpr double U[NA] = {0x1p90, 0x1p28, 0x1p40, 0x1p10, 0x1p83, 0x1p90, 0x1p-63, 0x1p-50, 0x1p-80, 1.0, 0x1p92,
                          0x1p28, 0x1p40, 0x1p10, 0x1p-63, 0x1p-50, 0x1p-80, 0x1p90, 1.0};

enum class path { accept, retry, failure, bad_start, bad_loop };

constexpr rg M_default{4e27, 6e27};
constexpr rg no_kP{0, 0};   // kP domain: the default sgn(-1.7e-14, -2e-16)

struct ecase {
    const char* name;
    int dir;
    int phase;
    int reuse;
    double eps_rel;
    bool v1;               // V1 applies (first-attempt accepts, EBADFUNC, failure)
    rg t0, h, t1, P, T, g;
    std::vector<pt> v1p;   // cgs, outputs 0
    std::vector<pt> v23p;  // cgs, outputs 0
    path expect = path::accept;
    rg M = M_default;      // Mtot domain
    rg kP = no_kP;         // dydt_in dP/dm domain override (cgs, as given; lo == hi == 0: default)
    bool nod = false;      // dydt_out left out: outputs 14-16 are the constant 0, seeded 0
};

// A cgs point: (t0, r, P, T, h, t1, kr, kP, kT, rho_guess, Mtot); output slots 0.
pt P11(double t0, double r, double P, double T, double h, double t1, double kr, double kP, double kT, double g,
       double M) {
    return pt{t0, r, P, T, h, t1, kr, kP, kT, g, M, 0, 0, 0, 0, 0, 0, 0, 0};
}

constexpr rg t0_free{1e27, 3e27}, h_free{5e24, 2e25}, t1_free{3.1e27, 3.9e27};   // never clipped: t0 + h < t1
constexpr rg t0_clip{2.0e27, 2.001e27}, h_clip{6e24, 2e25}, t1_clip{2.003e27, 2.005e27};   // dt <= 5e24 < h

struct phase_rng { int id; const char* tag; rg P, T, g; };
constexpr phase_rng PH[] = {{0, "0 Fe hcp", {1e12, 8e12}, {300.0, 3500.0}, {-1.0, 20.0}},
                            {1, "1 Fe liquid", {1e12, 4e12}, {300.0, 5000.0}, {-1.0, 20.0}},
                            {2, "2 Fo", {1e12, 4.3e12}, {300.0, 4000.0}, {-1.0, 7.0}},
                            {5, "5 Brg", {1e12, 6.3e12}, {300.0, 4000.0}, {3.5, 8.5}},
                            {6, "6 PPv", {1e12, 6.5e12}, {300.0, 4000.0}, {-1.0, 9.0}}};

std::vector<ecase> make_cases() {
    std::vector<ecase> cs;
    for (int dir : {+1, -1}) {
        const double s = double(dir);
        const bool in = dir > 0;
        // accepted on the first attempt, start derivative computed (reuse 0), every phase
        for (const auto& p : PH) {
            static const char* nm[2][5] = {{"accept reuse0 0 Fe hcp in", "accept reuse0 1 Fe liquid in",
                                            "accept reuse0 2 Fo in", "accept reuse0 5 Brg in", "accept reuse0 6 PPv in"},
                                           {"accept reuse0 0 Fe hcp out", "accept reuse0 1 Fe liquid out",
                                            "accept reuse0 2 Fo out", "accept reuse0 5 Brg out",
                                            "accept reuse0 6 PPv out"}};
            const int k = int(&p - PH);
            const double Ph = p.id == 0 ? 4.4e12 : p.id == 1 ? 1.9e12 : p.id == 2 ? 2.2e12 : p.id == 5 ? 1.2e12 : 3.5e12;
            const double Th = p.id == 1 ? 650.0 : p.id == 5 ? 427.0 : 1500.0;
            cs.push_back(ecase{nm[in ? 0 : 1][k], dir, p.id, 0, 1e-2, true, t0_free, h_free, t1_free, p.P, p.T, p.g,
                               {P11(2e27, 3e8, Ph, Th, 1e25, 3.5e27, 0, 0, 0, -1.0, 5e27)},
                               {}});
        }
        // accepted on the first attempt, start derivative reused (reuse 1)
        cs.push_back(ecase{in ? "accept reuse1 0 Fe hcp in" : "accept reuse1 0 Fe hcp out", dir, 0, 1, 1e-2, true,
                           t0_free, h_free, t1_free, PH[0].P, PH[0].T, PH[0].g,
                           {P11(2e27, 3e8, 4.4e12, 1500.0, 1e25, 3.5e27, s * 1e-19, -s * 3e-15, -s * 1e-24, -1.0, 5e27),
                            P11(1.5e27, 2.5e8, 2e12, 700.0, 5e24, 3.2e27, 0, 0, 0, 14.8, 4.5e27)},
                           {}});
        cs.push_back(ecase{in ? "accept reuse1 6 PPv in" : "accept reuse1 6 PPv out", dir, 6, 1, 1e-2, true, t0_free,
                           h_free, t1_free, PH[4].P, PH[4].T, PH[4].g,
                           {P11(2e27, 3e8, 3.5e12, 1500.0, 1e25, 3.5e27, s * 1e-19, -s * 3e-15, -s * 1e-24, -1.0, 5e27)},
                           {}});
        // final step: clipped to t1 (both reuse values), hand points on both sides of the clip and on it
        for (int reuse : {0, 1}) {
            static const char* nm[2][2] = {{"clip reuse0 2 Fo in", "clip reuse1 2 Fo in"},
                                           {"clip reuse0 2 Fo out", "clip reuse1 2 Fo out"}};
            const double t0 = 2e27, t1 = 2.004e27, dt = t1 - t0;
            cs.push_back(ecase{nm[in ? 0 : 1][reuse], dir, 2, reuse, 1e-2, true, t0_clip, h_clip, t1_clip, PH[2].P,
                               PH[2].T, PH[2].g,
                               {P11(t0, 3e8, 2.2e12, 1500.0, dt + 3e23, t1, s * 2e-19, -s * 3e-15, -s * 1e-24, 5.0, 5e27),
                                P11(t0, 3e8, 2.2e12, 1500.0, dt - 3e23, t1, s * 2e-19, -s * 3e-15, -s * 1e-24, 5.0, 5e27)},
                               {P11(t0, 3e8, 2.2e12, 1500.0, dt, t1, s * 2e-19, -s * 3e-15, -s * 1e-24, 5.0, 5e27)}});
        }
        // GSL_EBADFUNC at the start: P < 0, eos_density NaN, outputs are copies of the inputs
        cs.push_back(ecase{in ? "badfunc start 0 Fe hcp in" : "badfunc start 0 Fe hcp out", dir, 0, 0, 1e-2, true,
                           t0_free, h_free, t1_free, {-3e12, -1e12}, PH[0].T, PH[0].g, {}, {}, path::bad_start});
        // GSL_EBADFUNC inside the loop: start derivative finite (phase 1 below P0), stage 2 of the first attempt at
        // P < 0; dir = -1: dP/dx < 0 through dydt_in (reuse 1) and Mtot < t0 (reuse 0); dydt_out left out (nod)
        for (int reuse : {0, 1}) {
            static const char* nm[2][2] = {{"badfunc loop reuse0 1 Fe liquid in", "badfunc loop reuse1 1 Fe liquid in"},
                                           {"badfunc loop reuse0 1 Fe liquid out", "badfunc loop reuse1 1 Fe liquid out"}};
            const rg M = in ? M_default : rg{5e26, 9e26};
            const rg kP = in ? no_kP : rg{-1.7e-14, -2e-16};
            const double Mh = in ? 5e27 : 7e26;
            cs.push_back(ecase{nm[in ? 0 : 1][reuse], dir, 1, reuse, 1e-2, true, t0_free, h_free, t1_free, {1e3, 9e5},
                               {300.0, 5000.0}, {-1.0, 12.0},
                               {P11(2e27, 3e8, 5e5, 1000.0, 1e25, 3.5e27, s * 2e-19, -3e-15, -s * 1e-24, 7.0, Mh),
                                P11(1.5e27, 2.5e8, 1e4, 3000.0, 6e24, 3.2e27, s * 1e-19, -1e-15, -s * 2e-24, -1.0, Mh)},
                               {}, path::bad_loop, M, kP, true});
        }
        // rejected and retried (V2/V3): inconsistent dydt_in (reuse 1) or a tight tolerance (reuse 0); after a clip
        cs.push_back(ecase{in ? "retry reuse1 0 Fe hcp in" : "retry reuse1 0 Fe hcp out", dir, 0, 1, 1e-6, false,
                           t0_free, h_free, t1_free, PH[0].P, PH[0].T, PH[0].g, {}, {}, path::retry});
        cs.push_back(ecase{in ? "retry reuse1 2 Fo in" : "retry reuse1 2 Fo out", dir, 2, 1, 1e-8, false, t0_free,
                           h_free, t1_free, PH[2].P, PH[2].T, PH[2].g, {}, {}, path::retry});
        // (consistent start derivative: the truncation error is small, so the longer half of h_free and eps_rel 1e-15)
        cs.push_back(ecase{in ? "retry reuse0 2 Fo in" : "retry reuse0 2 Fo out", dir, 2, 0, 1e-15, false, t0_free,
                           {1e25, 2e25}, t1_free, PH[2].P, PH[2].T, PH[2].g, {}, {}, path::retry});
        cs.push_back(ecase{in ? "retry clip reuse1 5 Brg in" : "retry clip reuse1 5 Brg out", dir, 5, 1, 1e-6, false,
                           t0_clip, h_clip, t1_clip, PH[3].P, PH[3].T, PH[3].g, {}, {}, path::retry});
        // GSL_FAILURE: eps_rel = 0, the retries shrink the step until it no longer moves t (about 20 attempts)
        cs.push_back(ecase{in ? "failure reuse1 0 Fe hcp in" : "failure reuse1 0 Fe hcp out", dir, 0, 1, 0.0, true,
                           t0_free, h_free, t1_free, PH[0].P, PH[0].T, PH[0].g, {}, {}, path::failure});
    }
    return cs;
}

aad::verify::io_spec<NA> make_spec(const ecase& c) {
    const double s = double(c.dir);
    auto sgn = [&](double lo, double hi) { return s > 0 ? rg{lo, hi} : rg{-hi, -lo}; };
    const bool kP_default = c.kP.lo == 0.0 && c.kP.hi == 0.0;
    const rg cgs[NA] = {c.t0, {2e8, 4e8}, c.P, c.T, c.h, c.t1,
                        sgn(3e-20, 6e-19), kP_default ? sgn(-1.7e-14, -2e-16) : c.kP, sgn(-4e-24, -1e-25),
                        c.g, c.M,
                        {0, 1}, {0, 1}, {0, 1}, {0, 1}, {0, 1}, {0, 1}, {0, 1}, {0, 1}};
    aad::verify::io_spec<NA> sp{c.name, {}, {}, {}, {}};
    for (int i = 0; i < NA; ++i) {
        sp.io[i] = (i >= 11);
        sp.domain[i] = (i >= 11) ? cgs[i] : rg{cgs[i].lo / U[i], cgs[i].hi / U[i]};
    }
    auto scale = [](pt p) { for (int i = 0; i < 11; ++i) p[i] /= U[i]; return p; };
    for (const auto& p : c.v1p) sp.v1_points.push_back(scale(p));
    for (const auto& p : c.v1p) sp.v23_points.push_back(scale(p));
    for (const auto& p : c.v23p) sp.v23_points.push_back(scale(p));
    return sp;
}

// Forward on double / long double / dual: unscale the inputs, call, rescale the outputs (dydt_out left out: 0).
auto forward_at(const ecase& c) {
    return [dir = c.dir, ph = c.phase, reuse = c.reuse, eps = c.eps_rel, nod = c.nod](
               auto& t0, auto& r, auto& P, auto& T, auto& h, auto& t1, auto& kr, auto& kP, auto& kT, auto& g,
               auto& Mtot, auto& o0, auto& o1, auto& o2, auto& d0, auto& d1, auto& d2, auto& t, auto& rho) {
        using S = std::remove_reference_t<decltype(t0)>;
        const S y0[3] = {S(U[1]) * r, S(U[2]) * P, S(U[3]) * T};
        const S din[3] = {S(U[6]) * kr, S(U[7]) * kP, S(U[8]) * kT};
        S y[3];
        S d[3];
        S tt;
        aad::scalar_t<S> hn;
        int st;
        const S rh = evolve_step(S(U[0]) * t0, y0, S(U[4]) * h, S(U[5]) * t1, din, reuse, S(U[9]) * g, S(U[10]) * Mtot,
                                 S(eps), dir, ph, y, d, tt, hn, st);
        o0 = S(1.0 / U[11]) * y[0];
        o1 = S(1.0 / U[12]) * y[1];
        o2 = S(1.0 / U[13]) * y[2];
        d0 = nod ? S(0.0) : S(1.0 / U[14]) * d[0];
        d1 = nod ? S(0.0) : S(1.0 / U[15]) * d[1];
        d2 = nod ? S(0.0) : S(1.0 / U[16]) * d[2];
        t = S(1.0 / U[17]) * tt;
        rho = S(1.0 / U[18]) * rh;
    };
}

// Adjoint: the same unit changes on ad<double> (test code only): input values times U, output seeds times 1/U;
// input adjoints accumulate times U, output values reported times 1/U, output adjoints (0 on exit) copied back.
// dydt_out left out (nod): seeded 0, reported as the constant 0.
auto adjoint_at(const ecase& c) {
    return [dir = c.dir, ph = c.phase, reuse = c.reuse, eps = c.eps_rel, nod = c.nod](auto&... a) {
        aad::ad<double>* s[NA] = {&a...};
        aad::ad<double> t0(U[0] * s[0]->v), h(U[4] * s[4]->v), t1(U[5] * s[5]->v), g(U[9] * s[9]->v),
            Mtot(U[10] * s[10]->v);
        aad::ad<double> y0[3], din[3], y[3], d[3], t, out;
        for (int i = 0; i < 3; ++i) {
            y0[i].v = U[1 + i] * s[1 + i]->v;
            din[i].v = U[6 + i] * s[6 + i]->v;
            y[i].a = s[11 + i]->a / U[11 + i];
            d[i].a = nod ? 0.0 : s[14 + i]->a / U[14 + i];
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
            s[14 + i]->v = nod ? 0.0 : d[i].v / U[14 + i];
            s[14 + i]->a = d[i].a;
        }
        s[17]->v = t.v / U[17];
        s[17]->a = t.a;
        s[18]->v = out.v / U[18];
        s[18]->a = out.a;
    };
}

// The path a (scaled) point takes, from evolve_step<double> with the arithmetic of forward_at.
path path_at(const ecase& c, const pt& x) {
    const double t0 = U[0] * x[0], h = U[4] * x[4], t1 = U[5] * x[5];
    const double y0[3] = {U[1] * x[1], U[2] * x[2], U[3] * x[3]};
    const double din[3] = {U[6] * x[6], U[7] * x[7], U[8] * x[8]};
    double y[3], d[3], t, hn;
    int st = -1;
    evolve_step(t0, y0, h, t1, din, c.reuse, U[9] * x[9], U[10] * x[10], c.eps_rel, c.dir, c.phase, y, d, t, hn, st);
    const double dt = t1 - t0;
    const bool fs = (dt >= 0.0 && h > dt) || (dt < 0.0 && h < dt);
    const double t_first = fs ? t1 : t0 + h;   // t after an accepted first attempt
    if (st == 0) return t == t_first ? path::accept : path::retry;
    if (st == 1) return path::failure;
    REQUIRE(st == 2);
    const bool dfin = std::isfinite(d[0]) && std::isfinite(d[1]) && std::isfinite(d[2]);
    return dfin ? path::bad_start : path::bad_loop;
}

}  // namespace

TEST_CASE("paths: evolve_step") {
    for (const auto& c : make_cases()) {
        const auto sp = make_spec(c);
        for (const auto* extra : {&sp.v1_points, &sp.v23_points}) {
            const auto pts = ::aad::verify::points(sp, *extra);
            for (std::size_t p = 0; p < pts.size(); ++p) {
                INFO(doctest::String(c.name) << " point " << p);
                CHECK(path_at(c, pts[p]) == c.expect);
            }
        }
    }
}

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
