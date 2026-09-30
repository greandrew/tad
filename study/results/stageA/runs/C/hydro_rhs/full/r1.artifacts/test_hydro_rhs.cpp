// tests/adjoint/test_hydro_rhs.cpp — V1/V2/V3 for hydro_rhs (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierC/hydro_rhs.hpp"
#include "src/adjoint/hydro_rhs_adj.hpp"

#include <array>
#include <string>
#include <type_traits>
#include <vector>

// hydro_rhs(x, y[3], Mtot, rho_guess, dir, phase, dydx[3]) returns the density and writes dydx: x (g), y = (r cm,
// P microbar, T K), Mtot (g) and rho_guess (g/cm^3) differentiated; dir and phase are R7 control integers, so they are
// not driver arguments: each case fixes them in the wrapper lambdas below. Four outputs (dydx[0..2] and the returned
// density) need the `_io` drivers with a flat argument list (as test_ring_fractions.cpp): arguments 0-5 are x, y0, y1,
// y2, Mtot, rho_guess (pure inputs), 6-9 are dydx[0], dydx[1], dydx[2] and the returned density (io mask true). The
// output slots are written once and never read, so their pre-state is ignored (domain [0, 1] is arbitrary) and their
// adjoint on exit is 0 whatever the seed; the adjoint lambda seeds the return output from slot 9 and reports its value
// there.
// Output units: in cgs dr/dm ~ 1e-20 .. 1e-18, dP/dm ~ 1e-16 .. 1e-14 and dT/dm ~ 1e-25 at planetary radii, below the
// harness's floor of 1 in every scale (V1 max(1, |fd|, |f|/D_i), V2 max(1, ..)), which would make those checks vacuous.
// Each case therefore reports output k in units of 1/K[k] (y'_k = K[k] y_k, K[k] a power of two so the rescaling is
// exact, as test_eos_dTdm.cpp): the forward lambda returns K[k] * y_k, the adjoint lambda seeds hydro_rhs_adj with
// K[k] * ybar'_k and reports K[k] * y_k.v. K is chosen so that |K[k] y_k| >= max_i D_i for every output that is not
// identically zero, so V1 is the harness's relative, unit-invariant check on every component. The inputs are not
// rescaled.
// hydro_rhs has one source-level branch, on the R7 integer dir (not a kink: every case runs both arms' own points).
// Its value-dependent switches are those of eos_density (start, zero slope, step limiter, recorded count; below_P0 for
// phase 1) and of eos_dTdm (r < 1). Domains and (P, T, rho_guess) points are eos_density's (test_eos_density.cpp),
// where the Newton switches are shown to move the density far below V1's resolution; its below_P0 case is repeated
// here. Each phase has three cases:
// - "in" / "out": dir = +1 / -1, planetary interiors x in [1e27, 3e27] g, r in [2e8, 4e8] cm, Mtot in [5e27, 6e27] g
//   (so Mtot - x > 0), all on eos_dTdm's r >= 1 arm; V1 hand points are two of eos_density's V1 points, V2/V3 add
//   eos_density's V2/V3 points (P = 0, rho_guess = 0.5, guesses equal to the root).
// - "centre": dir = +1, x in [10, 100] g, r in [0.3, 0.9] cm, eos_dTdm's r < 1 arm (dydx[2] = 0, K[2] = 1);
//   h_r = eps^(1/3) * 0.9 = 5.5e-6, so every V1 point is >= 10h from r = 1. V2/V3 add r = 1 - 1e-7 and r = 1 exactly
//   (on the kink, the r >= 1 arm is taken).
namespace {

using P10 = std::array<double, 10>;
using PTG = std::array<double, 3>;   // (P, T, rho_guess)

struct hcase {
    std::string name;
    int dir;
    int phase;
    double K[4];
    std::array<aad::verify::range, 6> dom;
    std::vector<P10> v1;
    std::vector<P10> v23;
};

P10 pt(double x, double r, const PTG& q, double M) { return P10{x, r, q[0], q[1], M, q[2], 0.0, 0.0, 0.0, 0.0}; }

struct phase_data {
    const char* name;
    int phase;
    double P_lo, P_hi, T_lo, T_hi, g_lo, g_hi;
    std::vector<PTG> v1;
    std::vector<PTG> v23;
};

const phase_data phases[] = {
    {"0 Fe hcp", 0, 1e11, 9e12, 300.0, 4000.0, -1.0, 20.0,
     {{7432689596213.7568, 707.08043067030599, 16.882851357230034}, {1202403744690.0334, 300.0, -1.0}},
     {{0.0, 300.0, -1.0}, {227000148305.46033, 3200.0, -1.0}, {4376356676588.9673, 608.93177680783731, 0.5}}},
    {"1 Fe liquid", 1, 1e10, 4.5e12, 300.0, 5000.0, -1.0, 20.0,
     {{107564063589.86874, 3200.0, 6.8077981651376147}, {1866675887671.7527, 650.0, -1.0}},
     {{1e6, 1811.0, 7.0}, {2882520324.8545427, 300.0, 7.4885779816513773}}},
    {"1 Fe liquid below P0", 1, 1e3, 9e5, 300.0, 5000.0, -1.0, 12.0,
     {{5e5, 1000.0, 7.0}, {5e5, 1000.0, -1.0}, {1e4, 3000.0, 0.6}},
     {{0.0, 300.0, 7.0}, {0.0, 300.0, -1.0}, {5e5, 1000.0, 0.5}, {999999.0, 2000.0, 9.0}}},
    {"2 Fo", 2, 1e9, 4.8e12, 300.0, 4000.0, -1.0, 7.0,
     {{75296439497.357101, 316.27243989751901, 3.3872655294623448}, {732748017033.57544, 300.0, -1.0}},
     {{100000.0, 300.0, 3.2216970699172753}, {0.0, 300.0, 3.2216968170368672},
      {812966017463.974, 3200.0, 4.3492907029997712}}},
    {"3 Wds", 3, 1e9, 6e12, 300.0, 4000.0, -1.0, 7.5,
     {{106368811961.00735, 321.79854924588625, 3.6693152826497997}, {2750055766019.686, 1500.0, -1.0}},
     {{0.0, 300.0, -1.0}, {6021344033864.9492, 3200.0, 7.0}}},
    {"4 Rwd", 4, 1e9, 6.1e12, 300.0, 4000.0, -1.0, 7.5,
     {{241870691848.06982, 341.06582832660587, 4.4899401167002768}, {6173845252588.4648, 1500.0, -1.0}},
     {{0.0, 300.0, 3.4549558227848101}, {358667314408.66736, 3200.0, 3.8004514050632912}}},
    {"5 Brg", 5, 1e10, 6.8e12, 300.0, 4000.0, 3.5, 8.5,
     {{1154753559009.6982, 426.51807825993586, 5.3806449113188624}, {878554263146.92529, 404.35721938675277, -1.0}},
     {{94205412375.224503, 3200.0, 3.9826826945965248}, {3309588087488.4385, 300.0, 6.7705605808140916}}},
    {"6 PPv", 6, 1e9, 7e12, 300.0, 4000.0, -1.0, 9.0,
     {{1291253582136.9932, 436.92105277494039, 5.516559584626723}, {7772054185876.1172, 714.82090872150081, -1.0}},
     {{0.0, 300.0, -1.0}, {7066243360208.3936, 300.0, 0.5}}},
};

std::vector<hcase> cases() {
    std::vector<hcase> c;
    for (const auto& p : phases) {
        const aad::verify::range Pr{p.P_lo, p.P_hi}, Tr{p.T_lo, p.T_hi}, gr{p.g_lo, p.g_hi}, Mr{5e27, 6e27};
        for (int dir : {1, -1}) {
            hcase h{std::string("hydro_rhs ") + p.name + (dir > 0 ? " in" : " out"), dir, p.phase,
                    {0x1p170, 0x1p150, 0x1p186, 0x1p100},
                    {{{1e27, 3e27}, {2e8, 4e8}, Pr, Tr, Mr, gr}}, {}, {}};
            for (std::size_t i = 0; i < p.v1.size(); ++i) {
                h.v1.push_back(i % 2 == 0 ? pt(2e27, 3e8, p.v1[i], 5.5e27) : pt(1.5e27, 2.5e8, p.v1[i], 6e27));
                h.v23.push_back(h.v1.back());
            }
            for (const auto& q : p.v23) h.v23.push_back(pt(2e27, 3e8, q, 5.5e27));
            c.push_back(h);
        }
        hcase h{std::string("hydro_rhs ") + p.name + " centre", 1, p.phase,
                {0x1p60, 0x1p90, 1.0, 0x1p50},
                {{{10.0, 100.0}, {0.3, 0.9}, Pr, Tr, Mr, gr}}, {}, {}};
        h.v1.push_back(pt(50.0, 0.5, p.v1[0], 5.5e27));
        h.v23.push_back(pt(50.0, 0.5, p.v1[0], 5.5e27));
        h.v23.push_back(pt(50.0, 1.0 - 1e-7, p.v1[0], 5.5e27));
        h.v23.push_back(pt(50.0, 1.0, p.v1[0], 5.5e27));
        h.v23.push_back(pt(50.0, 1.0, p.v1[1], 5.5e27));
        c.push_back(h);
    }
    return c;
}

aad::verify::io_spec<10> make_spec(const hcase& c) {
    aad::verify::io_spec<10> s{c.name.c_str(),
                               {false, false, false, false, false, false, true, true, true, true},
                               {},
                               c.v1,
                               c.v23};
    for (std::size_t i = 0; i < 6; ++i) s.domain[i] = c.dom[i];
    for (std::size_t i = 6; i < 10; ++i) s.domain[i] = {0.0, 1.0};
    return s;
}

// Forward on long double / double / dual<double>: pack y into the array parameter, call, rescale the outputs.
auto forward_at(const hcase& c) {
    return [dir = c.dir, ph = c.phase, K0 = c.K[0], K1 = c.K[1], K2 = c.K[2], K3 = c.K[3]](
               auto& x, auto& y0, auto& y1, auto& y2, auto& Mtot, auto& g, auto& d0, auto& d1, auto& d2, auto& rho) {
        using S = std::remove_reference_t<decltype(x)>;
        const S y[3] = {y0, y1, y2};
        S d[3];
        const S r = hydro_rhs(x, y, Mtot, g, dir, ph, d);
        d0 = S(K0) * d[0];
        d1 = S(K1) * d[1];
        d2 = S(K2) * d[2];
        rho = S(K3) * r;
    };
}

// Adjoint: the same packing on ad<double> (struct copies carry .v and .a both ways; test code only), with the seeds
// for y_k taken from the seeds for y'_k = K[k] y_k and the reported values rescaled.
auto adjoint_at(const hcase& c) {
    return [dir = c.dir, ph = c.phase, K0 = c.K[0], K1 = c.K[1], K2 = c.K[2], K3 = c.K[3]](
               aad::ad<double>& x, aad::ad<double>& y0, aad::ad<double>& y1, aad::ad<double>& y2,
               aad::ad<double>& Mtot, aad::ad<double>& g, aad::ad<double>& d0, aad::ad<double>& d1,
               aad::ad<double>& d2, aad::ad<double>& rho) {
        aad::ad<double> y[3] = {y0, y1, y2};
        aad::ad<double> d[3] = {d0, d1, d2};
        d[0].a *= K0;
        d[1].a *= K1;
        d[2].a *= K2;
        rho.a *= K3;
        hydro_rhs_adj(x, y, Mtot, g, dir, ph, d, rho);
        y0 = y[0];
        y1 = y[1];
        y2 = y[2];
        d0 = d[0];
        d1 = d[1];
        d2 = d[2];
        d0.v *= K0;
        d1.v *= K1;
        d2.v *= K2;
        rho.v *= K3;
    };
}

}  // namespace

TEST_CASE("V1 finite difference: hydro_rhs") {
    for (const auto& c : cases()) ::aad::verify::v1_io(make_spec(c), forward_at(c), adjoint_at(c));
}
TEST_CASE("V2 dot-product: hydro_rhs") {
    for (const auto& c : cases()) ::aad::verify::v2_io(make_spec(c), forward_at(c), adjoint_at(c));
}
TEST_CASE("V3 contract: hydro_rhs") {
    for (const auto& c : cases()) ::aad::verify::v3_io(make_spec(c), forward_at(c), adjoint_at(c));
}
