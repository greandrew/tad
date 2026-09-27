// tests/adjoint/test_rkf45_step.cpp — V1/V2/V3 for rkf45_step (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierC/hydro_rhs.hpp"
#include "src/forward/tierC/rkf45_step.hpp"
#include "src/adjoint/rkf45_step_adj.hpp"

#include <array>
#include <cstddef>
#include <type_traits>
#include <vector>

// rkf45_step(t, h, y[3], k1[3], Mtot, rho_guess, dir, phase, y1[3], err[3], dydt_out[3]) -> rho: t, h, y = (r cm,
// P microbar, T K), k1, Mtot (g) and rho_guess (g/cm^3) differentiated; dir and phase are R7 control integers, fixed
// per case in the wrapper lambdas; err is the non-differentiated output (DESIGN §4, R7): a local of the wrappers,
// not checked. Eight outputs (y1[0..2], dydt_out[0..2] and the returned density guess), so the `_io` drivers are used
// with a flat argument list: 0 t, 1 h, 2 r, 3 P, 4 T, 5-7 k1[0..2], 8 Mtot, 9 rho_guess (pure inputs), 10-12 y1,
// 13-15 dydt_out, 16 the density (output slots, io mask true; written once, never read: pre-state ignored, domain
// [0, 1] arbitrary, adjoint 0 on exit).
// Units: in cgs the arguments span 1e-24 (dT/dm) to 6e27 (Mtot), so in raw units V2's inner product is dominated by
// the h * k1 terms (1e24) and the t, h, Mtot components are invisible to it, and V1 is vacuous for most components.
// Every argument and output is therefore expressed in an exact power-of-two unit (rescaling is exact, no rounding):
// t in 2^90 g, h in 2^75 g (2^55 g for the below-P0 cases), r in 2^28 cm, P in 2^40 microbar, T in 2^11 K, Mtot in
// 2^92 g, derivatives (k1, dydt_out) in state unit / 2^90 g, y1 in the state units, densities in g/cm^3. With the
// domains below every argument and output is O(0.01-10) in its unit. The forward wrapper multiplies each argument by
// its unit and divides each output by its unit; the adjoint wrapper does the same to the values, divides each output
// seed by the output's unit and adds unit * (physical adjoint) to each argument's adjoint.
// Branches: dir is an R7 integer (both arms are separate cases, no kink). rkf45_step's own branches (b2..b7, the
// finiteness of each stage density) take their else arm only when eos_density fails, which makes every output NaN
// except the returned guess, so no point of any check can sit on it: every point here converges (all b_k true).
// The value-dependent switches are the callees': eos_density's guess reset at rho_guess = 0.5 and its recorded Newton
// count (both below V1 resolution, see test_eos_density.cpp / test_hydro_rhs.cpp) and its below-P0 jump at
// P = 1e6 microbar (phase 1: own cases whose stage pressures stay >= 1e5 below it), eos_dTdm's r < 1 (never reached:
// r >= 2e8 cm) and debye3's switches (continuous to rounding). P, T and rho_guess domains and hand points are
// hydro_rhs's per phase (test_hydro_rhs.cpp), with P >= 2e10 so that the stage states (P changes by at most ~1e9 over
// a step h <= 6e22 g) stay on the converging path; geometry: t in [1e27, 3e27] g, r in [2e8, 4e8] cm, Mtot in
// [4e27, 6e27] g; k1 random in the magnitude range of hydro_rhs over that geometry, with its dir's signs. Hand V1
// points use the self-consistent start derivative k1 = hydro_rhs(t, y) (as GSL's evolve passes it); V2/V3 add the
// first hand point with rho_guess exactly on the reset threshold 0.5 (only where the phase's guess domain contains it:
// Brg's Newton iteration does not converge from 0.5, the forward itself returns NaN) and with the reset guess -1.
namespace {

constexpr double Kt = 0x1p90;    // t unit
constexpr double Kr = 0x1p28;    // r unit
constexpr double KP = 0x1p40;    // P unit
constexpr double KT = 0x1p11;    // T unit
constexpr double KM = 0x1p92;    // Mtot unit
constexpr double Kdr = 0x1p-62;  // dr/dm unit = Kr / Kt
constexpr double KdP = 0x1p-50;  // dP/dm unit = KP / Kt
constexpr double KdT = 0x1p-79;  // dT/dm unit = KT / Kt

constexpr std::size_t N = 17;
using pt = std::array<double, N>;
using ptg = std::array<double, 3>;   // (P, T, rho_guess)

struct scase {
    const char* name;
    int dir;
    int phase;
    double Kh;   // h unit
    double h_lo, h_hi, P_lo, P_hi, T_lo, T_hi, g_lo, g_hi;
    std::vector<ptg> v1;
};

std::array<double, N> units(const scase& c) {
    return {Kt, c.Kh, Kr, KP, KT, Kdr, KdP, KdT, KM, 1.0, Kr, KP, KT, Kdr, KdP, KdT, 1.0};
}

// A hand point in physical units (planetary interior geometry alternated over the (P, T, rho_guess) points, k1 the
// derivative at the start), returned in the test units.
pt at(const scase& c, const ptg& q, std::size_t k) {
    const bool even = (k % 2 == 0);
    const double t = even ? 2e27 : 1.5e27;
    const double h = (even ? 0.6 : 0.3) * c.h_hi;
    const double r = even ? 3e8 : 2.5e8;
    const double M = even ? 5e27 : 4.5e27;
    const double y[3] = {r, q[0], q[1]};
    double d[3];
    hydro_rhs(t, y, M, q[2], c.dir, c.phase, d);
    pt p{t, h, r, q[0], q[1], d[0], d[1], d[2], M, q[2], 0, 0, 0, 0, 0, 0, 0};
    const auto K = units(c);
    for (std::size_t i = 0; i < 10; ++i) p[i] /= K[i];
    return p;
}

aad::verify::range scaled(double lo, double hi, double K) { return {lo / K, hi / K}; }

aad::verify::io_spec<N> make_spec(const scase& c) {
    const double s = c.dir > 0 ? 1.0 : -1.0;   // k1 signs: dr/dx, -dP/dx, -dT/dx have the sign of dir
    const auto kr = s > 0 ? scaled(2e-20, 6e-19, Kdr) : scaled(-6e-19, -2e-20, Kdr);
    const auto kP = s > 0 ? scaled(-1e-14, -2e-16, KdP) : scaled(2e-16, 1e-14, KdP);
    const auto kT = s > 0 ? scaled(-1e-23, -1e-26, KdT) : scaled(1e-26, 1e-23, KdT);
    aad::verify::io_spec<N> sp{c.name,
                               {false, false, false, false, false, false, false, false, false, false,
                                true, true, true, true, true, true, true},
                               {scaled(1e27, 3e27, Kt), scaled(c.h_lo, c.h_hi, c.Kh), scaled(2e8, 4e8, Kr),
                                scaled(c.P_lo, c.P_hi, KP), scaled(c.T_lo, c.T_hi, KT), kr, kP, kT,
                                scaled(4e27, 6e27, KM), {c.g_lo, c.g_hi},
                                {0.0, 1.0}, {0.0, 1.0}, {0.0, 1.0}, {0.0, 1.0}, {0.0, 1.0}, {0.0, 1.0}, {0.0, 1.0}},
                               {},
                               {}};
    for (std::size_t k = 0; k < c.v1.size(); ++k) sp.v1_points.push_back(at(c, c.v1[k], k));
    for (std::size_t k = 0; k < c.v1.size(); ++k) sp.v23_points.push_back(at(c, c.v1[k], k));
    ptg q = c.v1[0];
    if (c.g_lo <= 0.5) {   // on eos_density's guess-reset threshold, where the phase's guess domain contains it
        q[2] = 0.5;
        sp.v23_points.push_back(at(c, q, 0));
    }
    q[2] = -1.0;  // the reset guess
    sp.v23_points.push_back(at(c, q, 0));
    return sp;
}

// Forward on double / long double / dual: unit conversion, pack the arrays, call, unpack.
auto forward_at(const scase& c) {
    return [dir = c.dir, ph = c.phase, K = units(c)](auto&... x) {
        static_assert(sizeof...(x) == N);
        using S = std::common_type_t<std::remove_reference_t<decltype(x)>...>;
        S* a[N] = {&x...};
        const S y[3] = {S(K[2]) * *a[2], S(K[3]) * *a[3], S(K[4]) * *a[4]};
        const S k1[3] = {S(K[5]) * *a[5], S(K[6]) * *a[6], S(K[7]) * *a[7]};
        S y1[3];
        S d[3];
        aad::scalar_t<S> e[3];   // not differentiated, not checked
        const S g = rkf45_step(S(K[0]) * *a[0], S(K[1]) * *a[1], y, k1, S(K[8]) * *a[8], *a[9], dir, ph, y1, e, d);
        for (int i = 0; i < 3; ++i) {
            *a[10 + i] = y1[i] / S(K[10 + i]);
            *a[13 + i] = d[i] / S(K[13 + i]);
        }
        *a[16] = g;
    };
}

// Adjoint: the same conversion on ad<double> (physical-unit locals built from values; test code only). Output seeds
// are divided by the output unit on entry; argument adjoints receive unit * physical adjoint.
auto adjoint_at(const scase& c) {
    return [dir = c.dir, ph = c.phase, K = units(c)](auto&... x) {
        static_assert(sizeof...(x) == N);
        static_assert((std::is_same_v<std::remove_reference_t<decltype(x)>, aad::ad<double>> && ...));
        aad::ad<double>* a[N] = {&x...};
        aad::ad<double> t(K[0] * a[0]->v);
        aad::ad<double> h(K[1] * a[1]->v);
        aad::ad<double> y[3] = {aad::ad<double>(K[2] * a[2]->v), aad::ad<double>(K[3] * a[3]->v),
                                aad::ad<double>(K[4] * a[4]->v)};
        aad::ad<double> k1[3] = {aad::ad<double>(K[5] * a[5]->v), aad::ad<double>(K[6] * a[6]->v),
                                 aad::ad<double>(K[7] * a[7]->v)};
        aad::ad<double> M(K[8] * a[8]->v);
        aad::ad<double> y1[3];
        aad::ad<double> d[3];
        double e[3];
        for (int i = 0; i < 3; ++i) {
            y1[i].a = a[10 + i]->a / K[10 + i];
            d[i].a = a[13 + i]->a / K[13 + i];
        }
        aad::ad<double> g;
        g.a = a[16]->a;
        rkf45_step_adj(t, h, y, k1, M, *a[9], dir, ph, y1, e, d, g);
        a[0]->a += K[0] * t.a;
        a[1]->a += K[1] * h.a;
        for (int i = 0; i < 3; ++i) {
            a[2 + i]->a += K[2 + i] * y[i].a;
            a[5 + i]->a += K[5 + i] * k1[i].a;
        }
        a[8]->a += K[8] * M.a;
        for (int i = 0; i < 3; ++i) {
            a[10 + i]->v = y1[i].v / K[10 + i];
            a[10 + i]->a = y1[i].a;
            a[13 + i]->v = d[i].v / K[13 + i];
            a[13 + i]->a = d[i].a;
        }
        a[16]->v = g.v;
        a[16]->a = g.a;
    };
}

#define PTS(...) std::vector<ptg>{__VA_ARGS__}
#define RKF45_CASES(PH, TAG, KH, HLO, HHI, PLO, PHI, TLO, THI, GLO, GHI, V1)                     \
    {"rkf45_step " #PH " " TAG " in", +1, PH, KH, HLO, HHI, PLO, PHI, TLO, THI, GLO, GHI, V1}, \
    {"rkf45_step " #PH " " TAG " out", -1, PH, KH, HLO, HHI, PLO, PHI, TLO, THI, GLO, GHI, V1}

const scase cases[] = {
    RKF45_CASES(0, "Fe hcp", 0x1p75, 1e22, 6e22, 1e11, 9e12, 300.0, 4000.0, -1.0, 20.0,
        PTS({7432689596213.7568, 707.08043067030599, 16.882851357230034}, {1202403744690.0334, 300.0, -1.0},
            {8888890225481.623, 1500.0, -1.0}, {4376356676588.9673, 608.93177680783731, 14.792279053146308})),
    RKF45_CASES(1, "Fe liquid", 0x1p75, 1e22, 6e22, 2e10, 4.5e12, 300.0, 5000.0, -1.0, 20.0,
        PTS({107564063589.86874, 3200.0, 6.8077981651376147}, {494643004531.47052, 300.0, 9.1905275229357812},
            {4600121714044.5332, 1500.0, 14.296376146788992}, {1866675887671.7527, 650.0, -1.0})),
    RKF45_CASES(1, "Fe liquid below P0", 0x1p55, 1e16, 6e16, 1e4, 9e5, 300.0, 5000.0, -1.0, 12.0,
        PTS({5e5, 1000.0, 7.0}, {5e5, 1000.0, -1.0}, {1e4, 3000.0, 0.6})),
    RKF45_CASES(2, "Fo", 0x1p75, 1e22, 6e22, 2e10, 4.8e12, 300.0, 4000.0, -1.0, 7.0,
        PTS({75296439497.357101, 316.27243989751901, 3.3872655294623448}, {732748017033.57544, 300.0, -1.0},
            {2174046930197.0796, 1500.0, 5.0}, {4834530176803.9727, 1500.0, -1.0})),
    RKF45_CASES(3, "Wds", 0x1p75, 1e22, 6e22, 2e10, 6e12, 300.0, 4000.0, -1.0, 7.5,
        PTS({106368811961.00735, 321.79854924588625, 3.6693152826497997}, {947404338076.4043, 300.0, -1.0},
            {2750055766019.686, 1500.0, -1.0}, {6021344033864.9492, 3200.0, 7.0})),
    RKF45_CASES(4, "Rwd", 0x1p75, 1e22, 6e22, 2e10, 6.1e12, 300.0, 4000.0, -1.0, 7.5,
        PTS({241870691848.06982, 341.06582832660587, 4.4899401167002768},
            {1023266097591.4507, 300.0, 4.6641903607594939}, {6173845252588.4648, 1500.0, -1.0})),
    RKF45_CASES(5, "Brg", 0x1p75, 1e22, 6e22, 2e10, 6.8e12, 300.0, 4000.0, 3.5, 8.5,
        PTS({1154753559009.6982, 426.51807825993586, 5.3806449113188624},
            {878554263146.92529, 404.35721938675277, -1.0}, {6943239108896.835, 1500.0, 8.0})),
    RKF45_CASES(6, "PPv", 0x1p75, 1e22, 6e22, 2e10, 7e12, 300.0, 4000.0, -1.0, 9.0,
        PTS({1291253582136.9932, 436.92105277494039, 5.516559584626723},
            {7772054185876.1172, 714.82090872150081, -1.0}, {3507582529161.1299, 1500.0, -1.0})),
};

#undef RKF45_CASES
#undef PTS

}  // namespace

TEST_CASE("V1 finite difference: rkf45_step") {
    for (const auto& c : cases) ::aad::verify::v1_io(make_spec(c), forward_at(c), adjoint_at(c));
}
TEST_CASE("V2 dot-product: rkf45_step") {
    for (const auto& c : cases) ::aad::verify::v2_io(make_spec(c), forward_at(c), adjoint_at(c));
}
TEST_CASE("V3 contract: rkf45_step") {
    for (const auto& c : cases) ::aad::verify::v3_io(make_spec(c), forward_at(c), adjoint_at(c));
}
