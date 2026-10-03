// tests/adjoint/test_hydro_rhs.cpp — V1/V2/V3 for hydro_rhs (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierC/hydro_rhs.hpp"
#include "src/adjoint/hydro_rhs_adj.hpp"

#include <array>
#include <deque>
#include <string>
#include <type_traits>
#include <vector>

// hydro_rhs(x, y[3], Mtot, rho_guess, dir, phase, dydx[3]) -> rho: x (g), y = (r cm, P microbar, T K), Mtot (g) and
// rho_guess (g/cm^3) differentiated; dir and phase are R7 control integers, so they are not driver arguments: each case
// fixes them in the wrapper lambdas below (dir = +1 inside-out, -1 outside-in; phase ids 0-6). Mtot is read only by
// dir = -1 (its adjoint is 0 for dir = +1).
// The `_io` drivers take a flat argument list: 0 x, 1-3 y[0..2], 4 Mtot, 5 rho_guess (pure inputs), 6-8 the dydx slots
// and 9 the returned density (io mask true: pure outputs, written once and never read, so their pre-state is ignored,
// domain [0, 1] is arbitrary, and their adjoint on exit is 0 whatever the seed).
// Output units: in cgs |dr/dx| ~ 1e-20 .. 1e-18, |dP/dx| ~ 1e-16 .. 1e-14, |dT/dx| ~ 1e-28 .. 1e-25 and rho ~ 3 .. 30,
// against argument magnitudes up to D = 6e27 (Mtot); the harness's floor of 1 in max(1, |fd|, |f|/D_i) would make V1
// vacuous for every output. As in test_eos_dTdm.cpp, each output slot k is reported in units of 1/K_k (K_k a power of
// two, so the rescaling is exact): the forward lambda returns K_k * output, the adjoint lambda seeds hydro_rhs_adj with
// K_k * ybar' and reports K_k * value. K is chosen per geometry so that |K_k f_k| / D_i >= 1 for every argument on the
// domain. The inputs are not rescaled.
// Branches: dir > 0 is an R7 decision (both arms are separate cases). The value-dependent switches are inside the
// verified callees: eos_dTdm's r < 1 (a jump to 0 in dydx[2]) and eos_density's start / limiter / zero-slope /
// iteration-count switches (which move the converged density by far less than V1 resolves, see test_eos_density.cpp)
// and its below_P0 arm (phase 1, P < 1e6 microbar). Geometries:
// - "outer": r in [2e8, 4e8] cm, x in [1e27, 3e27] g, Mtot in [4e27, 6e27] g (Mtot - x >= 1e27), r >= 1 arm of eos_dTdm;
//   P, T, rho_guess are eos_density's per-phase domains (P - h >= 0 on the whole domain). V1 hand points are eos_density's
//   V1 (P, T, rho_guess) points at x = 2e27, r = 3e8, Mtot = 5e27 (both start arms: rho_guess = -1 and guesses near the
//   root); V2/V3 add eos_density's V2/V3 points (P = 0, P = 1e6 on phase 1's below_P0 flip, rho_guess = 0.5, guess at
//   the root) and a domain corner.
// - "centre": r in [0.1, 0.9] cm, x in [1, 100] g, Mtot in [200, 300] g, the r < 1 arm of eos_dTdm (dydx[2] = 0);
//   h_r = eps^(1/3) * 0.9 = 5.5e-6, so every random point and the V1 hand point r = 0.5 is >= 10h from r = 1. V2/V3
//   add r = 1 - 1e-7 and r = 1 exactly (on the kink, the r >= 1 arm is taken).
// - "below P0" (phase 1 only): outer geometry with P in [1e3, 9e5] microbar (below_P0: rho is the start), rho_guess in
//   [6, 12] (the guess itself; eos_dTdm then reads rho in eos_dP's tested range) plus hand points at rho_guess = -1
//   (default start 7.018). h_P <= 5.4, so V1 points are >= 10h from P = 0 and from P = 1e6; V2/V3 add P = 0 and
//   P = 999999.
namespace {

using P10 = std::array<double, 10>;

struct geometry {
    const char* tag;
    double x_lo, x_hi, r_lo, r_hi, M_lo, M_hi;
    double x1, r1, M1;                 // V1 hand geometry
    std::vector<std::array<double, 3>> rxm23;   // extra V2/V3 geometry (x, r, Mtot)
    std::array<double, 4> K;           // output units: dydx[0], dydx[1], dydx[2], rho
};

const geometry outer{"outer", 1e27, 3e27, 2e8, 4e8, 4e27, 6e27, 2e27, 3e8, 5e27,
                     {{3e27, 2e8, 4e27}, {1e27, 4e8, 6e27}},
                     {0x1p160, 0x1p146, 0x1p188, 0x1p92}};
const geometry centre{"centre", 1.0, 100.0, 0.1, 0.9, 200.0, 300.0, 10.0, 0.5, 250.0,
                      {{50.0, 1.0 - 1e-7, 250.0}, {50.0, 1.0, 250.0}, {1.0, 0.1, 200.0}},
                      {0x1p52, 0x1p70, 0x1p60, 0x1p42}};

struct eos_domain {
    const char* name;
    int phase;
    double P_lo, P_hi, T_lo, T_hi, g_lo, g_hi;
    std::vector<std::array<double, 3>> v1;    // (P, T, rho_guess)
    std::vector<std::array<double, 3>> v23;
};

// P, T, rho_guess domains and points: tests/adjoint/test_eos_density.cpp, except that Fe liquid's random P starts at
// 3e11 microbar: eos_density returns NaN (no convergence) in its hot low-pressure corner (P = 1.17e11, T = 4863,
// rho_guess = 16.4 was drawn here), which V1-V3 cannot compare; its hand points below 3e11 converge and are kept.
const eos_domain eos_domains[] = {
    {"0 Fe hcp", 0, 1e11, 9e12, 300.0, 4000.0, -1.0, 20.0,
     {{7432689596213.7568, 707.08043067030599, 16.882851357230034}, {1202403744690.0334, 300.0, -1.0},
      {8888890225481.623, 1500.0, -1.0}},
     {{0.0, 300.0, -1.0}, {4376356676588.9673, 608.93177680783731, 0.5}}},
    {"1 Fe liquid", 1, 3e11, 4.5e12, 300.0, 5000.0, -1.0, 20.0,
     {{107564063589.86874, 3200.0, 6.8077981651376147}, {494643004531.47052, 300.0, 9.1905275229357812},
      {1866675887671.7527, 650.0, -1.0}},
     {{1e6, 1811.0, 7.0}, {2882520324.8545427, 300.0, 7.4885779816513773}}},
    {"1 Fe liquid below P0", 1, 1e3, 9e5, 300.0, 5000.0, 6.0, 12.0,
     {{5e5, 1000.0, 7.0}, {5e5, 1000.0, -1.0}, {1e4, 3000.0, 9.0}},
     {{0.0, 300.0, 7.0}, {0.0, 300.0, -1.0}, {999999.0, 2000.0, 9.0}}},
    {"2 Fo", 2, 1e9, 4.8e12, 300.0, 4000.0, -1.0, 7.0,
     {{75296439497.357101, 316.27243989751901, 3.3872655294623448}, {732748017033.57544, 300.0, -1.0},
      {4834530176803.9727, 1500.0, -1.0}},
     {{0.0, 300.0, 3.2216968170368672}, {812966017463.974, 3200.0, 4.3492907029997712}}},
    {"3 Wds", 3, 1e9, 6e12, 300.0, 4000.0, -1.0, 7.5,
     {{106368811961.00735, 321.79854924588625, 3.6693152826497997}, {947404338076.4043, 300.0, -1.0},
      {6021344033864.9492, 3200.0, 7.0}},
     {{0.0, 300.0, -1.0}, {106368811961.00735, 321.79854924588625, 3.6693152826497997}}},
    {"4 Rwd", 4, 1e9, 6.1e12, 300.0, 4000.0, -1.0, 7.5,
     {{241870691848.06982, 341.06582832660587, 4.4899401167002768}, {6173845252588.4648, 1500.0, -1.0}},
     {{0.0, 300.0, 3.4549558227848101}, {358667314408.66736, 3200.0, 3.8004514050632912}}},
    {"5 Brg", 5, 1e10, 6.8e12, 300.0, 4000.0, 3.5, 8.5,
     {{1154753559009.6982, 426.51807825993586, 5.3806449113188624}, {878554263146.92529, 404.35721938675277, -1.0},
      {6943239108896.835, 1500.0, 8.0}},
     {{94205412375.224503, 3200.0, 3.9826826945965248}, {3309588087488.4385, 300.0, 6.7705605808140916}}},
    {"6 PPv", 6, 1e9, 7e12, 300.0, 4000.0, -1.0, 9.0,
     {{1291253582136.9932, 436.92105277494039, 5.516559584626723}, {3507582529161.1299, 1500.0, -1.0}},
     {{0.0, 300.0, -1.0}, {7066243360208.3936, 300.0, 0.5}}},
};

struct hr_case {
    int dir;
    int phase;
    std::array<double, 4> K;
    aad::verify::io_spec<10> spec;
};

// The case name seeds the random points; a deque keeps every string (and its c_str) in place as it grows.
std::deque<std::string>& names() { static std::deque<std::string> n; return n; }

hr_case make_case(int dir, const geometry& g, const eos_domain& e) {
    names().push_back(std::string("hydro_rhs ") + (dir > 0 ? "m3 " : "m2 ") + e.name + " " + g.tag);
    hr_case c{dir, e.phase, g.K,
              {names().back().c_str(),
               {false, false, false, false, false, false, true, true, true, true},
               {{g.x_lo, g.x_hi}, {g.r_lo, g.r_hi}, {e.P_lo, e.P_hi}, {e.T_lo, e.T_hi}, {g.M_lo, g.M_hi},
                {e.g_lo, e.g_hi}, {0.0, 1.0}, {0.0, 1.0}, {0.0, 1.0}, {0.0, 1.0}},
               {},
               {}}};
    for (const auto& p : e.v1) c.spec.v1_points.push_back(P10{g.x1, g.r1, p[0], p[1], g.M1, p[2], 0, 0, 0, 0});
    for (const auto& p : e.v1) c.spec.v23_points.push_back(P10{g.x1, g.r1, p[0], p[1], g.M1, p[2], 0, 0, 0, 0});
    for (const auto& p : e.v23) c.spec.v23_points.push_back(P10{g.x1, g.r1, p[0], p[1], g.M1, p[2], 0, 0, 0, 0});
    for (const auto& q : g.rxm23) {
        const auto& p = e.v1.front();
        c.spec.v23_points.push_back(P10{q[0], q[1], p[0], p[1], q[2], p[2], 0, 0, 0, 0});
    }
    return c;
}

const std::vector<hr_case>& cases() {
    static const std::vector<hr_case> c = [] {
        std::vector<hr_case> v;
        for (int dir : {1, -1}) {
            for (const auto& e : eos_domains) {
                const bool below = (e.P_hi < 1e6);
                v.push_back(make_case(dir, outer, e));
                if (!below) v.push_back(make_case(dir, centre, e));
            }
        }
        return v;
    }();
    return c;
}

// Forward on double / long double / dual: pack y and dydx into the array parameters, call, report K_k * output k.
auto forward_at(const hr_case& c) {
    return [dir = c.dir, ph = c.phase, K = c.K](auto& x, auto& r, auto& P, auto& T, auto& Mtot, auto& guess,
                                                auto& d0, auto& d1, auto& d2, auto& rho) {
        using S = std::remove_reference_t<decltype(x)>;
        const S y[3] = {r, P, T};
        S d[3] = {d0, d1, d2};
        const S out = hydro_rhs(x, y, Mtot, guess, dir, ph, d);
        d0 = S(K[0]) * d[0];
        d1 = S(K[1]) * d[1];
        d2 = S(K[2]) * d[2];
        rho = S(K[3]) * out;
    };
}

// Adjoint: the same packing on ad<double> (struct copies carry .v and .a both ways; test code only); the seeds for the
// K-scaled outputs become seeds K_k * ybar' for the outputs themselves, and the recomputed values are reported scaled.
auto adjoint_at(const hr_case& c) {
    return [dir = c.dir, ph = c.phase, K = c.K](aad::ad<double>& x, aad::ad<double>& r, aad::ad<double>& P,
                                                aad::ad<double>& T, aad::ad<double>& Mtot, aad::ad<double>& guess,
                                                aad::ad<double>& d0, aad::ad<double>& d1, aad::ad<double>& d2,
                                                aad::ad<double>& rho) {
        aad::ad<double> y[3] = {r, P, T};
        aad::ad<double> d[3] = {d0, d1, d2};
        d[0].a *= K[0];
        d[1].a *= K[1];
        d[2].a *= K[2];
        rho.a *= K[3];
        hydro_rhs_adj(x, y, Mtot, guess, dir, ph, d, rho);
        r = y[0];
        P = y[1];
        T = y[2];
        d0 = d[0];
        d1 = d[1];
        d2 = d[2];
        d0.v *= K[0];
        d1.v *= K[1];
        d2.v *= K[2];
        rho.v *= K[3];
    };
}

}  // namespace

TEST_CASE("V1 finite difference: hydro_rhs") {
    for (const auto& c : cases()) ::aad::verify::v1_io(c.spec, forward_at(c), adjoint_at(c));
}
TEST_CASE("V2 dot-product: hydro_rhs") {
    for (const auto& c : cases()) ::aad::verify::v2_io(c.spec, forward_at(c), adjoint_at(c));
}
TEST_CASE("V3 contract: hydro_rhs") {
    for (const auto& c : cases()) ::aad::verify::v3_io(c.spec, forward_at(c), adjoint_at(c));
}
