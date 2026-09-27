// tests/adjoint/test_hydro_rhs.cpp — V1/V2/V3 for hydro_rhs (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierC/hydro_rhs.hpp"
#include "src/adjoint/hydro_rhs_adj.hpp"

#include <array>
#include <vector>

// hydro_rhs(x, y[3], Mtot, rho_guess, dir, phase, dydx[3]) -> rho: x (g), y = (r cm, P microbar, T K), Mtot (g) and
// rho_guess (g/cm^3) differentiated; dir and phase are R7 control integers, fixed per case in the wrapper lambdas. The
// function has an array output and a return value, so it runs under the `_io` drivers with a flat argument list:
// 0 x, 1-3 y, 4 Mtot, 5 rho_guess (pure inputs), 6-8 the dydx slots and 9 the returned density (io mask true; pure
// outputs, written once and never read, so their pre-state is ignored — domain [0, 1] — and their adjoint on exit is 0).
// Output units: in cgs dr/dx ~ 1e-20 .. 1e-18, dP/dx ~ 1e-16 .. 1e-14 and dT/dx ~ 1e-29 .. 1e-24, below the harness's
// floor of 1 in every scale (V1 max(1, |fd|, |f|/D_i), V2/V3 max(1, ..)), which would make those checks vacuous. The
// wrappers report each output m in units of 2^-k_m (y'_m = K_m y_m, K_m a power of two, so the rescaling is exact):
// the forward lambda returns K_m * output, the adjoint lambda seeds hydro_rhs_adj with K_m * ybar'_m and reports
// K_m * value. Each case's K_m keeps |K_m y_m| / D_i >= 1 for every argument i over the case's domain (largest D_i: Mtot
// or x, <= 6e27 g; the phase's P in the centre case with dir = +1) and the four outputs within a few decades of each
// other, so V1 is the harness's relative, unit-invariant check on every component and V2 weighs every output.
// The inputs are not rescaled.
// Value-dependent switches: those of eos_density (start, limiter, iteration count, below_P0; see
// test_eos_density.cpp — P, T, rho_guess domains and points are taken from there) and the r < 1 branch of eos_dTdm.
// dir is a control integer (no kink). Cases per phase: "outer" r in [2e8, 4e8] cm, masses 1e27 .. 6e27 g (planetary
// interiors) for dir = +1 and dir = -1. Phase 1 adds the below_P0 domain (P < 1e6 microbar) for both directions. Fe hcp
// adds the "centre" cases (r in [0.1, 0.9] cm, the r < 1 arm of eos_dTdm, dT/dx = 0): h_r = eps^(1/3) * 0.9 = 5.5e-6,
// so the random points and the V1 hand point r = 0.5 are >= 10h from r = 1; V2/V3 add r = 1 - 1e-7 and r = 1 exactly
// (on the kink, the r >= 1 arm). dir = -1 V2/V3 add x = Mtot (the mass above the point equals the total: m = 0).
namespace {

using pt6 = std::array<double, 6>;   // x, r, P, T, Mtot, rho_guess

struct hcase {
    const char* name;
    int phase;
    int dir;
    double K[4];                    // output units: dydx[0..2], rho
    aad::verify::range dom[6];
    std::vector<pt6> v1;
    std::vector<pt6> v23;
};

constexpr double p2(int k) { double v = 1.0; for (int i = 0; i < k; ++i) v *= 2.0; return v; }

// Outer geometry: two (x, r, Mtot) triples inside the domains, alternated over the phase's (P, T, rho_guess) points.
std::vector<pt6> outer(std::vector<std::array<double, 3>> eos) {
    std::vector<pt6> v;
    for (std::size_t i = 0; i < eos.size(); ++i) {
        if (i % 2 == 0) v.push_back({2e27, 3e8, eos[i][0], eos[i][1], 5e27, eos[i][2]});
        else            v.push_back({1.5e27, 2.5e8, eos[i][0], eos[i][1], 4.5e27, eos[i][2]});
    }
    return v;
}
std::vector<pt6> with(std::vector<pt6> v, std::vector<pt6> extra) {
    v.insert(v.end(), extra.begin(), extra.end());
    return v;
}

constexpr double Ko[4] = {p2(162), p2(150), p2(196), p2(95)};   // outer: ~1e29 .. 1e35 in the reported units

#define HYDRO_OUTER(PH, TAG, PLO, PHI, TLO, THI, GLO, GHI, V1PTS, V23PTS)                                            \
    {"hydro_rhs " #PH " " TAG " outer dir+1", PH, 1, {Ko[0], Ko[1], Ko[2], Ko[3]},                                   \
     {{1e27, 3e27}, {2e8, 4e8}, {PLO, PHI}, {TLO, THI}, {4e27, 6e27}, {GLO, GHI}}, outer(V1PTS), outer(V23PTS)},    \
    {"hydro_rhs " #PH " " TAG " outer dir-1", PH, -1, {Ko[0], Ko[1], Ko[2], Ko[3]},                                  \
     {{1e27, 3e27}, {2e8, 4e8}, {PLO, PHI}, {TLO, THI}, {4e27, 6e27}, {GLO, GHI}}, outer(V1PTS),                     \
     with(outer(V23PTS), {{3e27, 3e8, V23PTS[0][0], V23PTS[0][1], 3e27, V23PTS[0][2]}})}

using eos3 = std::vector<std::array<double, 3>>;

const hcase cases[] = {
    HYDRO_OUTER(0, "Fe hcp", 1e11, 9e12, 300.0, 4000.0, -1.0, 20.0,
                (eos3{{7432689596213.7568, 707.08043067030599, 16.882851357230034}, {1202403744690.0334, 300.0, -1.0},
                      {8888890225481.623, 1500.0, -1.0}, {4376356676588.9673, 608.93177680783731, 14.792279053146308}}),
                (eos3{{0.0, 300.0, -1.0}, {227000148305.46033, 3200.0, -1.0},
                      {4376356676588.9673, 608.93177680783731, 0.5}})),
    HYDRO_OUTER(1, "Fe liquid", 1e10, 4.5e12, 300.0, 5000.0, -1.0, 20.0,
                (eos3{{107564063589.86874, 3200.0, 6.8077981651376147}, {494643004531.47052, 300.0, 9.1905275229357812},
                      {4600121714044.5332, 1500.0, 14.296376146788992}, {1866675887671.7527, 650.0, -1.0}}),
                (eos3{{1e6, 1811.0, 7.0}, {2882520324.8545427, 300.0, 7.4885779816513773}})),
    HYDRO_OUTER(1, "Fe liquid below P0", 1e3, 9e5, 300.0, 5000.0, -1.0, 12.0,
                (eos3{{5e5, 1000.0, 7.0}, {5e5, 1000.0, -1.0}, {1e4, 3000.0, 0.6}}),
                (eos3{{0.0, 300.0, 7.0}, {0.0, 300.0, -1.0}, {5e5, 1000.0, 0.5}, {999999.0, 2000.0, 9.0}})),
    HYDRO_OUTER(2, "Fo", 1e9, 4.8e12, 300.0, 4000.0, -1.0, 7.0,
                (eos3{{75296439497.357101, 316.27243989751901, 3.3872655294623448}, {732748017033.57544, 300.0, -1.0},
                      {2174046930197.0796, 1500.0, 5.0}, {4834530176803.9727, 1500.0, -1.0}}),
                (eos3{{100000.0, 300.0, 3.2216970699172753}, {0.0, 300.0, 3.2216968170368672},
                      {812966017463.974, 3200.0, 4.3492907029997712}})),
    HYDRO_OUTER(3, "Wds", 1e9, 6e12, 300.0, 4000.0, -1.0, 7.5,
                (eos3{{106368811961.00735, 321.79854924588625, 3.6693152826497997}, {947404338076.4043, 300.0, -1.0},
                      {2750055766019.686, 1500.0, -1.0}, {6021344033864.9492, 3200.0, 7.0}}),
                (eos3{{0.0, 300.0, -1.0}, {106368811961.00735, 321.79854924588625, 3.6693152826497997}})),
    HYDRO_OUTER(4, "Rwd", 1e9, 6.1e12, 300.0, 4000.0, -1.0, 7.5,
                (eos3{{241870691848.06982, 341.06582832660587, 4.4899401167002768},
                      {1023266097591.4507, 300.0, 4.6641903607594939}, {6173845252588.4648, 1500.0, -1.0}}),
                (eos3{{0.0, 300.0, 3.4549558227848101}, {358667314408.66736, 3200.0, 3.8004514050632912}})),
    HYDRO_OUTER(5, "Brg", 1e10, 6.8e12, 300.0, 4000.0, 3.5, 8.5,
                (eos3{{1154753559009.6982, 426.51807825993586, 5.3806449113188624},
                      {878554263146.92529, 404.35721938675277, -1.0}, {6943239108896.835, 1500.0, 8.0}}),
                (eos3{{94205412375.224503, 3200.0, 3.9826826945965248}, {3309588087488.4385, 300.0, 6.7705605808140916}})),
    HYDRO_OUTER(6, "PPv", 1e9, 7e12, 300.0, 4000.0, -1.0, 9.0,
                (eos3{{1291253582136.9932, 436.92105277494039, 5.516559584626723},
                      {7772054185876.1172, 714.82090872150081, -1.0}, {3507582529161.1299, 1500.0, -1.0}}),
                (eos3{{0.0, 300.0, -1.0}, {7066243360208.3936, 300.0, 0.5}})),
    // Centre (r < 1, eos_dTdm's zero arm), Fe hcp. dir = +1: x = m in [1, 100] g; largest D_i is P (9e12).
    {"hydro_rhs 0 Fe hcp centre dir+1", 0, 1, {p2(52), p2(72), 1.0, p2(42)},
     {{1.0, 100.0}, {0.1, 0.9}, {1e11, 9e12}, {300.0, 4000.0}, {4e27, 6e27}, {-1.0, 20.0}},
     {{10.0, 0.5, 7432689596213.7568, 707.08043067030599, 5e27, 16.882851357230034},
      {50.0, 0.5, 1202403744690.0334, 300.0, 5e27, -1.0}},
     {{50.0, 1.0 - 1e-7, 1202403744690.0334, 300.0, 5e27, -1.0}, {50.0, 1.0, 1202403744690.0334, 300.0, 5e27, -1.0},
      {50.0, 1.0, 4376356676588.9673, 608.93177680783731, 5e27, 14.792279053146308}}},
    // dir = -1 at r < 1 (x = Mtot - m with planetary masses; the r branch is independent of the masses); D_i <= 6e27.
    {"hydro_rhs 0 Fe hcp centre dir-1", 0, -1, {p2(101), p2(32), 1.0, p2(95)},
     {{1e27, 3e27}, {0.1, 0.9}, {1e11, 9e12}, {300.0, 4000.0}, {4e27, 6e27}, {-1.0, 20.0}},
     {{2e27, 0.5, 7432689596213.7568, 707.08043067030599, 5e27, 16.882851357230034},
      {1.5e27, 0.5, 1202403744690.0334, 300.0, 4.5e27, -1.0}},
     {{2e27, 1.0 - 1e-7, 1202403744690.0334, 300.0, 5e27, -1.0}, {2e27, 1.0, 1202403744690.0334, 300.0, 5e27, -1.0},
      {3e27, 1.0, 4376356676588.9673, 608.93177680783731, 3e27, 14.792279053146308}}},
};

#undef HYDRO_OUTER

std::vector<std::array<double, 10>> flat(const std::vector<pt6>& v) {
    std::vector<std::array<double, 10>> out;
    for (const auto& p : v) out.push_back({p[0], p[1], p[2], p[3], p[4], p[5], 0.0, 0.0, 0.0, 0.0});
    return out;
}

aad::verify::io_spec<10> make_spec(const hcase& c) {
    aad::verify::io_spec<10> s{c.name, {false, false, false, false, false, false, true, true, true, true}, {},
                               flat(c.v1), flat(c.v23)};
    for (int i = 0; i < 6; ++i) s.domain[i] = c.dom[i];
    for (int i = 6; i < 10; ++i) s.domain[i] = {0.0, 1.0};
    return s;
}

// Forward on double / long double / dual: pack y[3], call, report the outputs in the case's units.
auto forward_at(const hcase& c) {
    return [ph = c.phase, dir = c.dir, K0 = c.K[0], K1 = c.K[1], K2 = c.K[2], K3 = c.K[3]](
               auto& x, auto& y0, auto& y1, auto& y2, auto& Mtot, auto& rho_guess, auto& d0, auto& d1, auto& d2,
               auto& rho) {
        using S = std::remove_reference_t<decltype(x)>;
        const S y[3] = {y0, y1, y2};
        S dydx[3];
        const S r = hydro_rhs(x, y, Mtot, rho_guess, dir, ph, dydx);
        d0 = S(K0) * dydx[0];
        d1 = S(K1) * dydx[1];
        d2 = S(K2) * dydx[2];
        rho = S(K3) * r;
    };
}

// Adjoint: the same packing on ad<double> (struct copies carry .v and .a both ways; test code only).
auto adjoint_at(const hcase& c) {
    return [ph = c.phase, dir = c.dir, K0 = c.K[0], K1 = c.K[1], K2 = c.K[2], K3 = c.K[3]](
               aad::ad<double>& x, aad::ad<double>& y0, aad::ad<double>& y1, aad::ad<double>& y2,
               aad::ad<double>& Mtot, aad::ad<double>& rho_guess, aad::ad<double>& d0, aad::ad<double>& d1,
               aad::ad<double>& d2, aad::ad<double>& rho) {
        aad::ad<double> y[3] = {y0, y1, y2};
        aad::ad<double> dydx[3] = {d0, d1, d2};
        dydx[0].a *= K0;   // seed for y = f from the seed for y' = K f
        dydx[1].a *= K1;
        dydx[2].a *= K2;
        rho.a *= K3;
        hydro_rhs_adj(x, y, Mtot, rho_guess, dir, ph, dydx, rho);
        y0 = y[0];
        y1 = y[1];
        y2 = y[2];
        d0 = dydx[0];
        d1 = dydx[1];
        d2 = dydx[2];
        d0.v *= K0;        // report y' = K f
        d1.v *= K1;
        d2.v *= K2;
        rho.v *= K3;
    };
}

}  // namespace

TEST_CASE("V1 finite difference: hydro_rhs") {
    for (const auto& c : cases) ::aad::verify::v1_io(make_spec(c), forward_at(c), adjoint_at(c));
}
TEST_CASE("V2 dot-product: hydro_rhs") {
    for (const auto& c : cases) ::aad::verify::v2_io(make_spec(c), forward_at(c), adjoint_at(c));
}
TEST_CASE("V3 contract: hydro_rhs") {
    for (const auto& c : cases) ::aad::verify::v3_io(make_spec(c), forward_at(c), adjoint_at(c));
}
