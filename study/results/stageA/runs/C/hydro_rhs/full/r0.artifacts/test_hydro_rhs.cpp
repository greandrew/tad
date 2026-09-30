// tests/adjoint/test_hydro_rhs.cpp — V1/V2/V3 for hydro_rhs (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierC/hydro_rhs.hpp"
#include "src/adjoint/hydro_rhs_adj.hpp"

#include <array>
#include <type_traits>
#include <vector>

// hydro_rhs(x, y[3], Mtot, rho_guess, dir, phase, dydx[3]) -> rho: x (g), y = (r cm, P microbar, T K), Mtot (g) and
// rho_guess (g/cm^3) differentiated; dir and phase are R7 control integers, fixed per case in the wrapper lambdas.
// Four outputs (dydx[0..2] and the returned density), so the `_io` drivers are used with a flat argument list:
// 0 x, 1 r, 2 P, 3 T, 4 Mtot, 5 rho_guess (pure inputs), 6-8 dydx[0..2], 9 the density (output slots, io mask
// true). The output slots are written once and never read: their pre-state is ignored (domain [0, 1] arbitrary) and
// their adjoint on exit is 0. y and dydx are packed into C arrays for the call and unpacked afterwards.
// Output units: in cgs dr/dm ~ 1e-19, dP/dm ~ 1e-15, dT/dm ~ 1e-25 and rho ~ 10, far below (or near) the harness's
// floor of 1 in every scale, which would make most checks vacuous. The wrappers therefore report each output in a
// power-of-two unit (exact rescaling): dydx[0] * 2^160, dydx[1] * 2^150, dydx[2] * 2^186 (eos_dTdm's test unit),
// rho * 2^96; the adjoint wrapper multiplies each seed by the same factor and reports the rescaled value. With the
// domains below |K f| / D_i >= 1 for every output and argument, so V1 is the relative, unit-invariant check.
// The inputs are not rescaled.
// Branches: dir is an R7 integer (both arms are separate cases, no kink). The value-dependent switches are those of
// the callees: eos_density's start / limiter / recorded count (below V1 resolution, see test_eos_density.cpp) and its
// below_P0 jump (phase 1, P < 1e6 microbar: own case), eos_dTdm's r < 1 (own "centre" case, dir = +1 only: for
// dir = -1 the centre is Mtot - x ~ 0, a cancellation no difference quotient on x resolves) and debye3's switches
// (continuous to rounding). P, T and rho_guess domains and hand points are eos_density's per phase
// (test_eos_density.cpp), so every point is on the converging path (no NaN); geometry: x in [1e27, 3e27] g, r in
// [2e8, 4e8] cm, Mtot in [4e27, 6e27] g (Mtot - x >= 1e27 > 0). Centre case: x in [0, 100] g, r in [0.1, 0.9] cm
// (h_r = eps^(1/3) * 0.9 = 5.5e-6, random points and V1 point r = 0.5 >= 10h from r = 1); V2/V3 add r = 1 - 1e-7
// and r = 1 exactly (on the kink, the r >= 1 arm).
namespace {

constexpr double K0 = 0x1p160;   // dydx[0] unit
constexpr double K1 = 0x1p150;   // dydx[1] unit
constexpr double K2 = 0x1p186;   // dydx[2] unit
constexpr double K3 = 0x1p96;    // density unit

using pt = std::array<double, 10>;
using ptg = std::array<double, 3>;   // (P, T, rho_guess)

struct hcase {
    const char* name;
    int dir;
    int phase;
    double x_lo, x_hi, r_lo, r_hi, M_lo, M_hi, P_lo, P_hi, T_lo, T_hi, g_lo, g_hi;
    std::vector<ptg> v1;
    std::vector<ptg> v23;
    bool centre = false;
};

// Geometry of the hand points: planetary interior (x, r, Mtot), alternated over the (P, T, rho_guess) points.
pt at(const hcase& c, const ptg& q, std::size_t k) {
    if (c.centre) return {10.0 + 20.0 * double(k), 0.5, q[0], q[1], 150.0, q[2], 0, 0, 0, 0};
    return (k % 2 == 0) ? pt{2e27, 3e8, q[0], q[1], 5e27, q[2], 0, 0, 0, 0}
                        : pt{1.5e27, 2.5e8, q[0], q[1], 4.5e27, q[2], 0, 0, 0, 0};
}

#define HYDRO_RHS_CASES(PH, TAG, PLO, PHI, TLO, THI, GLO, GHI, V1, V23)                                              \
    {"hydro_rhs " #PH " " TAG " in", +1, PH, 1e27, 3e27, 2e8, 4e8, 4e27, 6e27, PLO, PHI, TLO, THI, GLO, GHI, V1, V23}, \
    {"hydro_rhs " #PH " " TAG " out", -1, PH, 1e27, 3e27, 2e8, 4e8, 4e27, 6e27, PLO, PHI, TLO, THI, GLO, GHI, V1, V23}

#define PTS(...) std::vector<ptg>{__VA_ARGS__}

const hcase cases[] = {
    HYDRO_RHS_CASES(0, "Fe hcp", 1e11, 9e12, 300.0, 4000.0, -1.0, 20.0,
        PTS({7432689596213.7568, 707.08043067030599, 16.882851357230034}, {1202403744690.0334, 300.0, -1.0},
            {8888890225481.623, 1500.0, -1.0}, {4376356676588.9673, 608.93177680783731, 14.792279053146308}),
        PTS({0.0, 300.0, -1.0}, {227000148305.46033, 3200.0, -1.0}, {4376356676588.9673, 608.93177680783731, 0.5})),
    HYDRO_RHS_CASES(1, "Fe liquid", 1e10, 4.5e12, 300.0, 5000.0, -1.0, 20.0,
        PTS({107564063589.86874, 3200.0, 6.8077981651376147}, {494643004531.47052, 300.0, 9.1905275229357812},
            {4600121714044.5332, 1500.0, 14.296376146788992}, {1866675887671.7527, 650.0, -1.0}),
        PTS({1e6, 1811.0, 7.0}, {2882520324.8545427, 300.0, 7.4885779816513773})),
    HYDRO_RHS_CASES(1, "Fe liquid below P0", 1e3, 9e5, 300.0, 5000.0, -1.0, 12.0,
        PTS({5e5, 1000.0, 7.0}, {5e5, 1000.0, -1.0}, {1e4, 3000.0, 0.6}),
        PTS({0.0, 300.0, 7.0}, {0.0, 300.0, -1.0}, {5e5, 1000.0, 0.5}, {999999.0, 2000.0, 9.0})),
    HYDRO_RHS_CASES(2, "Fo", 1e9, 4.8e12, 300.0, 4000.0, -1.0, 7.0,
        PTS({75296439497.357101, 316.27243989751901, 3.3872655294623448}, {732748017033.57544, 300.0, -1.0},
            {2174046930197.0796, 1500.0, 5.0}, {4834530176803.9727, 1500.0, -1.0}),
        PTS({100000.0, 300.0, 3.2216970699172753}, {0.0, 300.0, 3.2216968170368672},
            {812966017463.974, 3200.0, 4.3492907029997712})),
    HYDRO_RHS_CASES(3, "Wds", 1e9, 6e12, 300.0, 4000.0, -1.0, 7.5,
        PTS({106368811961.00735, 321.79854924588625, 3.6693152826497997}, {947404338076.4043, 300.0, -1.0},
            {2750055766019.686, 1500.0, -1.0}, {6021344033864.9492, 3200.0, 7.0}),
        PTS({0.0, 300.0, -1.0}, {106368811961.00735, 321.79854924588625, 3.6693152826497997})),
    HYDRO_RHS_CASES(4, "Rwd", 1e9, 6.1e12, 300.0, 4000.0, -1.0, 7.5,
        PTS({241870691848.06982, 341.06582832660587, 4.4899401167002768},
            {1023266097591.4507, 300.0, 4.6641903607594939}, {6173845252588.4648, 1500.0, -1.0}),
        PTS({0.0, 300.0, 3.4549558227848101}, {358667314408.66736, 3200.0, 3.8004514050632912})),
    HYDRO_RHS_CASES(5, "Brg", 1e10, 6.8e12, 300.0, 4000.0, 3.5, 8.5,
        PTS({1154753559009.6982, 426.51807825993586, 5.3806449113188624},
            {878554263146.92529, 404.35721938675277, -1.0}, {6943239108896.835, 1500.0, 8.0}),
        PTS({94205412375.224503, 3200.0, 3.9826826945965248}, {3309588087488.4385, 300.0, 6.7705605808140916})),
    HYDRO_RHS_CASES(6, "PPv", 1e9, 7e12, 300.0, 4000.0, -1.0, 9.0,
        PTS({1291253582136.9932, 436.92105277494039, 5.516559584626723},
            {7772054185876.1172, 714.82090872150081, -1.0}, {3507582529161.1299, 1500.0, -1.0}),
        PTS({0.0, 300.0, -1.0}, {7066243360208.3936, 300.0, 0.5})),
    {"hydro_rhs 0 Fe hcp centre in", +1, 0, 0.0, 100.0, 0.1, 0.9, 100.0, 200.0, 1e11, 9e12, 300.0, 4000.0, -1.0, 20.0,
     PTS({7432689596213.7568, 707.08043067030599, 16.882851357230034}, {1202403744690.0334, 300.0, -1.0}),
     PTS({1202403744690.0334, 300.0, -1.0}), true},
};

#undef PTS
#undef HYDRO_RHS_CASES

aad::verify::io_spec<10> make_spec(const hcase& c) {
    aad::verify::io_spec<10> s{c.name,
                               {false, false, false, false, false, false, true, true, true, true},
                               {{c.x_lo, c.x_hi}, {c.r_lo, c.r_hi}, {c.P_lo, c.P_hi}, {c.T_lo, c.T_hi},
                                {c.M_lo, c.M_hi}, {c.g_lo, c.g_hi}, {0.0, 1.0}, {0.0, 1.0}, {0.0, 1.0}, {0.0, 1.0}},
                               {},
                               {}};
    for (std::size_t k = 0; k < c.v1.size(); ++k) s.v1_points.push_back(at(c, c.v1[k], k));
    for (std::size_t k = 0; k < c.v23.size(); ++k) s.v23_points.push_back(at(c, c.v23[k], k));
    if (c.centre) {   // on and next to eos_dTdm's r = 1 switch
        pt q = at(c, c.v23[0], 0);
        q[1] = 1.0 - 1e-7;
        s.v23_points.push_back(q);
        q[1] = 1.0;
        s.v23_points.push_back(q);
    }
    return s;
}

// Forward on double / long double / dual: pack y and dydx, call, unpack the rescaled outputs.
auto forward_at(const hcase& c) {
    return [dir = c.dir, ph = c.phase](auto& x, auto& r, auto& P, auto& T, auto& Mtot, auto& g, auto& d0, auto& d1,
                                       auto& d2, auto& rho) {
        using S = std::remove_reference_t<decltype(x)>;
        const S y[3] = {r, P, T};
        S d[3];
        const S rh = hydro_rhs(x, y, Mtot, g, dir, ph, d);
        d0 = S(K0) * d[0];
        d1 = S(K1) * d[1];
        d2 = S(K2) * d[2];
        rho = S(K3) * rh;
    };
}

// Adjoint: the same packing on ad<double> (struct copies carry .v and .a both ways; test code only); each seed is
// multiplied by its unit factor on entry, each output value by it on exit.
auto adjoint_at(const hcase& c) {
    return [dir = c.dir, ph = c.phase](aad::ad<double>& x, aad::ad<double>& r, aad::ad<double>& P,
                                       aad::ad<double>& T, aad::ad<double>& Mtot, aad::ad<double>& g,
                                       aad::ad<double>& d0, aad::ad<double>& d1, aad::ad<double>& d2,
                                       aad::ad<double>& rho) {
        aad::ad<double> y[3] = {r, P, T};
        aad::ad<double> d[3];
        d[0].a = K0 * d0.a;
        d[1].a = K1 * d1.a;
        d[2].a = K2 * d2.a;
        aad::ad<double> out;
        out.a = K3 * rho.a;
        hydro_rhs_adj(x, y, Mtot, g, dir, ph, d, out);
        r = y[0];
        P = y[1];
        T = y[2];
        d0.v = K0 * d[0].v;  d0.a = d[0].a;
        d1.v = K1 * d[1].v;  d1.a = d[1].a;
        d2.v = K2 * d[2].v;  d2.a = d[2].a;
        rho.v = K3 * out.v;  rho.a = out.a;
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
