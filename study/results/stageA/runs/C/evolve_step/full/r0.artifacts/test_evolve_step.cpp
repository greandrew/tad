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
// status) -> rho. Differentiated: t0, y0 = (r cm, P microbar, T K), h, t1 (g), dydt_in = dy/dm, rho_guess (g/cm^3),
// Mtot (g). reuse, eps_rel, dir and phase are R7 and fixed per case in the wrapper lambdas; h_next and status are
// non-differentiated outputs (DESIGN §4, R7), not checked. Flat `_io` argument list: 0 t0, 1-3 y0, 4 h, 5 t1,
// 6-8 dydt_in, 9 rho_guess, 10 Mtot (pure inputs), 11-13 y, 14-16 dydt_out, 17 t, 18 the returned density (output
// slots, io mask true; written once, never read: pre-state ignored, domain [0, 1] arbitrary, adjoint 0 on exit).
// Units as in test_rkf45_step.cpp: every argument and output is expressed in a power-of-two unit U (exact rescaling):
// t0, t1, t 2^90, h 2^83, r 2^28, P 2^40, T 2^10, dr/dm 2^-63, dP/dm 2^-50, dT/dm 2^-80, Mtot 2^92, rho 1.
// Paths. V1 needs the same attempt sequence at x ± h_i and in the long-double reference, and a retried step is not
// differentiated (it comes from the control on values; the FD reference would see d(hn)/dx), so every V1 point, random
// or hand-chosen, is accepted (or fails) at the first attempt, n = 1. eps_rel = 1e-2 keeps the control ratio well below
// GSL's 1.1 rejection threshold for the whole k1 domain (err ~ h |k1 - f|/360). The final-step clip is a recorded
// branch: "unclipped" domains keep t1 - t0 >= 2e26 > h (h <= 2e25), "final" domains keep t1 - t0 <= 1.4e25 < h
// (h >= 2e25), margins >> the FD steps. Rejections with retries (n >= 2, V2/V3 only) are the hand points of the
// "retry" case: eps_rel = 1e-12 with an exact start derivative (reuse = 0) accepts the random steps (<= 3e24, control
// ratio <~ 1e-3) and rejects the hand steps by truncation error. GSL's failure exit ("failure" case) uses eps_rel = 0,
// which rejects every attempt, and h in [1e7, 1e8]: the shrunk step 0.2 h is below half an ulp of t (long double
// included), so double, dual and the long-double reference all fail at the first attempt (V1-V3 on the same path).
// The badfunc exit of the start derivative (reuse = 0, hydro_rhs non-finite) is the "badfunc start" case: P < 0 gives
// rho = NaN, and the outputs are the inputs copied (the hydro_rhs_adj mirror receives zero seeds). The badfunc exit
// inside the attempt loop leaves NaN in dydt_out (no V1-V3 comparison possible) and is not tested; its differentiated
// statements (y = +y0, t = +t0) are those of the badfunc-start arm, and its loop mirror is that of an accepted attempt.
// Value-dependent switches inside the callees (eos_density's start and recorded Newton count) move the result below V1
// resolution (test_eos_density.cpp, test_rkf45_step.cpp), so they are count flips, not kinks (DESIGN §9).
// Geometry and EOS ranges follow test_rkf45_step.cpp: t0 + h < Mtot (outside-in needs Mtot - x > 0), r in [2e8, 4e8],
// k1 with the physical sign of each direction, P, T, rho_guess per phase.
namespace {

constexpr int NA = 19;
using pt = std::array<double, NA>;

constexpr double U[NA] = {0x1p90,  0x1p28,  0x1p40, 0x1p10,  0x1p83,  0x1p90,  0x1p-63, 0x1p-50, 0x1p-80, 1.0,
                          0x1p92,  0x1p28,  0x1p40, 0x1p10,  0x1p-63, 0x1p-50, 0x1p-80, 0x1p90,  1.0};

struct ecase {
    const char* name;
    int dir;
    int phase;
    int reuse;
    double eps_rel;
    aad::verify::range t0, h, t1, P, T, g;
    std::vector<pt> v1;    // cgs, outputs 0
    std::vector<pt> v23;   // cgs, outputs 0
};

// A cgs point: (t0, r, P, T, h, t1, k1r, k1P, k1T, rho_guess, Mtot); output slots 0.
pt P11(double t0, double r, double P, double T, double h, double t1, double kr, double kP, double kT, double g,
       double M) {
    return pt{t0, r, P, T, h, t1, kr, kP, kT, g, M, 0, 0, 0, 0, 0, 0, 0, 0};
}

constexpr aad::verify::range t0_open{1.9e27, 2.1e27}, h_open{5e24, 2e25}, t1_open{2.3e27, 2.5e27};
constexpr aad::verify::range t0_fin{2.0e27, 2.01e27}, h_fin{2e25, 4e25}, t1_fin{2.012e27, 2.014e27};

std::vector<ecase> make_cases() {
    std::vector<ecase> cs;
    for (int dir : {+1, -1}) {
        const double s = double(dir);
        const bool in = dir > 0;
        // accepted first attempt, start derivative reused; V2/V3 add rejected attempts retried from y0
        cs.push_back(ecase{in ? "evolve_step 0 Fe hcp reuse in" : "evolve_step 0 Fe hcp reuse out", dir, 0, 1, 1e-2,
                           t0_open, h_open, t1_open, {1e12, 8e12}, {300.0, 3500.0}, {-1.0, 20.0},
                           {P11(2e27, 3e8, 4.4e12, 1500.0, 1e25, 2.4e27, s * 1e-19, -s * 3e-15, -s * 1e-24, -1.0, 5e27),
                            P11(2e27, 2.5e8, 2e12, 700.0, 5e24, 2.4e27, 0.0, 0.0, 0.0, 14.8, 4.5e27)},
                           {P11(2e27, 3e8, 4.4e12, 609.0, 1e25, 2.4e27, s * 1e-19, -s * 3e-15, -s * 1e-24, 0.5, 5e27)}});
        // accepted first attempt, start derivative computed (reuse = 0: dydt_in unused)
        cs.push_back(ecase{in ? "evolve_step 5 Brg start in" : "evolve_step 5 Brg start out", dir, 5, 0, 1e-2, t0_open,
                           h_open, t1_open, {1e12, 6.3e12}, {300.0, 4000.0}, {3.5, 8.5},
                           {P11(2e27, 3e8, 1.2e12, 427.0, 1e25, 2.4e27, 0.0, 0.0, 0.0, -1.0, 5e27)},
                           {}});
        // final step: the attempt is clipped to t1 - t0, reused start derivative
        cs.push_back(ecase{in ? "evolve_step 6 PPv final reuse in" : "evolve_step 6 PPv final reuse out", dir, 6, 1,
                           1e-2, t0_fin, h_fin, t1_fin, {1e12, 6.5e12}, {300.0, 4000.0}, {-1.0, 9.0},
                           {P11(2.005e27, 3e8, 3.5e12, 1500.0, 3e25, 2.013e27, s * 1e-19, -s * 3e-15, -s * 1e-24, -1.0,
                                5e27)},
                           {}});
        // final step with a computed start derivative
        cs.push_back(ecase{in ? "evolve_step 2 Fo final start in" : "evolve_step 2 Fo final start out", dir, 2, 0,
                           1e-2, t0_fin, h_fin, t1_fin, {1e12, 4.3e12}, {300.0, 4000.0}, {-1.0, 7.0},
                           {P11(2.005e27, 3e8, 2.2e12, 1500.0, 3e25, 2.013e27, 0.0, 0.0, 0.0, -1.0, 5e27)},
                           {}});
        // tight tolerance, computed start derivative: random steps (<= 3e24) accepted at the first attempt; V2/V3 hand
        // points: h = 1.6e26 rejected and retried from y0 (accepted step 0.26 h in, 0.2 h out); h = 1e27 clipped to
        // t1 - t0 = 4e26 first (final step), rejected, retried unclipped at least twice (accepted step ~4e25); a final
        // step t1 - t0 = 3e25 < h accepted clipped at this tolerance
        cs.push_back(ecase{in ? "evolve_step 0 Fe hcp retry in" : "evolve_step 0 Fe hcp retry out", dir, 0, 0, 1e-12,
                           t0_open, {1e24, 3e24}, t1_open, {1e12, 8e12}, {300.0, 3500.0}, {-1.0, 20.0},
                           {P11(2e27, 3e8, 4.4e12, 1500.0, 2e24, 2.4e27, 0.0, 0.0, 0.0, -1.0, 5e27)},
                           {P11(2e27, 3e8, 4.4e12, 1500.0, 1.6e26, 2.4e27, 0.0, 0.0, 0.0, 14.0, 5e27),
                            P11(2e27, 3e8, 4.4e12, 1500.0, 1e27, 2.4e27, 0.0, 0.0, 0.0, 14.0, 5e27),
                            P11(2e27, 3e8, 4.4e12, 1500.0, 1e26, 2.03e27, 0.0, 0.0, 0.0, -1.0, 5e27)}});
        // GSL failure: eps_rel = 0 rejects every attempt and the shrunk step 0.2 h cannot move t (h below the
        // long-double ulp of t0 as well, so the V1 reference fails at the same first attempt)
        cs.push_back(ecase{in ? "evolve_step 0 Fe hcp failure in" : "evolve_step 0 Fe hcp failure out", dir, 0, 1, 0.0,
                           t0_open, {1e7, 1e8}, t1_open, {1e12, 8e12}, {300.0, 3500.0}, {-1.0, 20.0},
                           {},
                           {}});
        // badfunc at the start derivative: P < 0, rho = NaN; outputs are copies of the inputs
        cs.push_back(ecase{in ? "evolve_step 0 badfunc start in" : "evolve_step 0 badfunc start out", dir, 0, 0, 1e-2,
                           t0_open, h_open, t1_open, {-4e12, -1e12}, {300.0, 3500.0}, {-1.0, 20.0},
                           {},
                           {}});
    }
    return cs;
}

aad::verify::io_spec<NA> make_spec(const ecase& c) {
    const double s = double(c.dir);
    auto sgn = [&](double lo, double hi) { return s > 0 ? aad::verify::range{lo, hi} : aad::verify::range{-hi, -lo}; };
    const aad::verify::range cgs[NA] = {c.t0, {2e8, 4e8}, c.P, c.T, c.h, c.t1,
                                        sgn(3e-20, 6e-19), sgn(-1.7e-14, -2e-16), sgn(-4e-24, -1e-25),
                                        c.g, {4e27, 6e27},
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
               auto& Mtot, auto& o0, auto& o1, auto& o2, auto& d0, auto& d1, auto& d2, auto& t, auto& rho) {
        using S = std::remove_reference_t<decltype(t0)>;
        const S y0[3] = {S(U[1]) * r, S(U[2]) * P, S(U[3]) * T};
        const S k1[3] = {S(U[6]) * kr, S(U[7]) * kP, S(U[8]) * kT};
        S y[3];
        S d[3];
        S tt;
        aad::scalar_t<S> h_next;
        int status;
        const S rh = evolve_step(S(U[0]) * t0, y0, S(U[4]) * h, S(U[5]) * t1, k1, reuse, S(U[9]) * g, S(U[10]) * Mtot,
                                 S(eps), dir, ph, y, d, tt, h_next, status);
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
        aad::ad<double> y0[3], k1[3], y[3], d[3], t, out;
        for (int i = 0; i < 3; ++i) {
            y0[i].v = U[1 + i] * s[1 + i]->v;
            k1[i].v = U[6 + i] * s[6 + i]->v;
            y[i].a = s[11 + i]->a / U[11 + i];
            d[i].a = s[14 + i]->a / U[14 + i];
        }
        t.a = s[17]->a / U[17];
        out.a = s[18]->a / U[18];
        double h_next;
        int status;
        evolve_step_adj(t0, y0, h, t1, k1, reuse, g, Mtot, eps, dir, ph, y, d, t, h_next, status, out);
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
    for (const auto& c : make_cases()) ::aad::verify::v1_io(make_spec(c), forward_at(c), adjoint_at(c));
}
TEST_CASE("V2 dot-product: evolve_step") {
    for (const auto& c : make_cases()) ::aad::verify::v2_io(make_spec(c), forward_at(c), adjoint_at(c));
}
TEST_CASE("V3 contract: evolve_step") {
    for (const auto& c : make_cases()) ::aad::verify::v3_io(make_spec(c), forward_at(c), adjoint_at(c));
}
