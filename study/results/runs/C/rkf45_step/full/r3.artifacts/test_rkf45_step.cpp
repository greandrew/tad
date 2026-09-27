// tests/adjoint/test_rkf45_step.cpp — V1/V2/V3 for rkf45_step (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierC/rkf45_step.hpp"
#include "src/adjoint/rkf45_step_adj.hpp"

#include <array>
#include <type_traits>
#include <vector>

// rkf45_step(t, h, y[3], k1[3], Mtot, rho_guess, dir, phase, y1[3], err[3], dydt_out[3]) -> rho: t, h (g), y = (r cm,
// P microbar, T K), k1 (the state derivative at t), Mtot (g) and rho_guess (g/cm^3) differentiated; dir and phase are
// R7 control integers, fixed per case in the wrapper lambdas. err is the non-differentiated output (DESIGN §4, R7): it
// is not a driver slot and is not checked. Seven differentiated outputs (y1[0..2], dydt_out[0..2], the returned
// density), so the `_io` drivers are used with a flat argument list: 0 t, 1 h, 2 r, 3 P, 4 T, 5-7 k1[0..2], 8 Mtot,
// 9 rho_guess (pure inputs), 10-12 y1[0..2], 13-15 dydt_out[0..2], 16 the density (output slots, io mask true). The
// output slots are written once and their pre-state is ignored (domain [0, 1] arbitrary); their adjoint on exit is 0.
// Output units: as in test_hydro_rhs.cpp each output is reported in a power-of-two unit (exact rescaling) so that
// |K f| / D_i >= 1 for every output and argument (D_i up to 6e27 g) and V1 is the relative, unit-invariant check:
// y1 = (r, P, T) * (2^70, 2^80, 2^90), dydt_out * (2^160, 2^150, 2^186) (hydro_rhs's units), rho * 2^96. The adjoint
// wrapper multiplies each seed by the same factor and reports the rescaled value. The inputs are not rescaled.
// Branches: the six `magrathea_finite(rho_j)` tests take their false arm only when a stage density is NaN, which makes
// every later stage derivative and y1 / dydt_out NaN (hydro_rhs propagates it): no driver can compare those outputs,
// so every point keeps all seven stage evaluations on the converging path (true arms). dir is an R7 integer (both arms
// are separate cases). The value-dependent switches are those of the callees (see test_hydro_rhs.cpp /
// test_eos_density.cpp): eos_density's start (rho_guess < 0.5, first stage only; later stages start from the previous
// stage's density), limiter and recorded count move the result by less than V1 resolves, so they are count flips, not
// kinks; the domains take rho_guess on both sides of 0.5 and V2/V3 add rho_guess = 0.5 exactly where eos_density
// converges from it (Fe hcp, PPv). eos_density's below_P0 jump (phase 1, P < 1e6 microbar) gets its own surface cases
// with P in [2e5, 7e5] and a step h <= 5e19 g, so every stage pressure stays >= 10h from P = 1e6 and from P = 0.
// eos_dTdm's r < 1 switch is at the centre, outside every domain here (r >= 2.5e8 cm).
// Domains: interior geometry t in [1.5e27, 2.5e27] g, r in [2.5e8, 3.5e8] cm, Mtot in [4e27, 6e27] g, h in [5e23, 2e24] g,
// k1 of the order of the actual derivative (dr/dm = 1/(4 pi r^2 rho), |dP/dm| = G m/(4 pi r^4), |dT/dm| estimated),
// with dir's sign ((+, -, -) inside-out, (-, +, +) outside-in); with |b_jl| <= 8 and stage |dP/dm| <= 6e-15 every
// stage pressure moves by <= 1e11 microbar, so P >= 2e11 keeps it positive (every point converges: V2 has no NaN). P / T / rho_guess per
// phase inside eos_density's tested domains (test_eos_density.cpp), rho_guess as there.
namespace {

constexpr double KY0 = 0x1p70;    // y1[0] unit
constexpr double KY1 = 0x1p80;    // y1[1] unit
constexpr double KY2 = 0x1p90;    // y1[2] unit
constexpr double KD0 = 0x1p160;   // dydt_out[0] unit
constexpr double KD1 = 0x1p150;   // dydt_out[1] unit
constexpr double KD2 = 0x1p186;   // dydt_out[2] unit
constexpr double KR = 0x1p96;     // density unit

constexpr std::size_t NA = 17;
using pt = std::array<double, NA>;
using ptg = std::array<double, 3>;   // (P, T, rho_guess)
using aad::verify::range;

struct geom {
    range t, h, r, k0, k1, k2, M;   // k0..k2: magnitudes of k1[0..2]; the sign is dir's
    double ht, hh, hr, hk0, hk1, hk2, hM;   // hand-point geometry (even points; odd points shifted below)
};

constexpr geom interior{{1.5e27, 2.5e27}, {5e23, 2e24}, {2.5e8, 3.5e8}, {4e-20, 6e-19}, {2e-16, 5e-15}, {2e-26, 2e-24},
                        {4e27, 6e27}, 2e27, 1e24, 3e8, 1e-19, 1.5e-15, 3e-25, 5e27};
constexpr geom surface{{1e23, 1e24}, {1e19, 5e19}, {5.5e8, 6.5e8}, {2e-20, 4e-20}, {1e-16, 3e-16}, {1e-26, 1e-24},
                       {4e27, 6e27}, 5e23, 3e19, 6e8, 3e-20, 2e-16, 3e-25, 5e27};

struct rcase {
    const char* name;
    int dir;
    int phase;
    geom g;
    range P, T, rg;
    std::vector<ptg> v1;
    std::vector<ptg> v23;
};

// k1 domain with dir's sign: inside-out (dr, dP, dT) = (+, -, -), outside-in (-, +, +).
range signed_range(const range& m, double s) { return s > 0 ? m : range{-m.hi, -m.lo}; }

pt at(const rcase& c, const ptg& q, std::size_t k) {
    const geom& g = c.g;
    const double f = (k % 2 == 0) ? 1.0 : 1.2;   // alternate the hand geometry
    const double d = double(c.dir);
    return {g.ht * (k % 2 == 0 ? 1.0 : 0.9), g.hh * f, g.hr * (k % 2 == 0 ? 1.0 : 0.95), q[0], q[1],
            d * g.hk0 * f, -d * g.hk1 * f, -d * g.hk2 * f, g.hM * (k % 2 == 0 ? 1.0 : 0.9), q[2],
            0, 0, 0, 0, 0, 0, 0};
}

#define RKF45_CASES(PH, TAG, G, PLO, PHI, TLO, THI, GLO, GHI, V1, V23)                                  \
    {"rkf45_step " #PH " " TAG " in", +1, PH, G, {PLO, PHI}, {TLO, THI}, {GLO, GHI}, V1, V23},              \
    {"rkf45_step " #PH " " TAG " out", -1, PH, G, {PLO, PHI}, {TLO, THI}, {GLO, GHI}, V1, V23}

#define PTS(...) std::vector<ptg>{__VA_ARGS__}

const rcase cases[] = {
    RKF45_CASES(0, "Fe hcp", interior, 2e11, 8.5e12, 500.0, 3800.0, -1.0, 20.0,
        PTS({7432689596213.7568, 707.08043067030599, 16.882851357230034}, {1202403744690.0334, 300.0, -1.0},
            {4376356676588.9673, 608.93177680783731, 14.792279053146308}),
        PTS({4376356676588.9673, 608.93177680783731, 0.5}, {227000148305.46033, 3200.0, -1.0})),
    RKF45_CASES(1, "Fe liquid", interior, 2e11, 4.2e12, 500.0, 4800.0, -1.0, 20.0,
        PTS({494643004531.47052, 300.0, 9.1905275229357812}, {4600121714044.5332, 1500.0, 14.296376146788992},
            {1866675887671.7527, 650.0, -1.0}),
        PTS({1866675887671.7527, 3200.0, 9.0})),
    RKF45_CASES(2, "Fo", interior, 2e11, 4.5e12, 500.0, 3800.0, -1.0, 7.0,
        PTS({732748017033.57544, 300.0, -1.0}, {2174046930197.0796, 1500.0, 5.0}, {4434530176803.9727, 1500.0, -1.0}),
        PTS({812966017463.974, 3200.0, 4.3492907029997712})),
    RKF45_CASES(3, "Wds", interior, 2e11, 5.7e12, 500.0, 3800.0, -1.0, 7.5,
        PTS({947404338076.4043, 300.0, -1.0}, {2750055766019.686, 1500.0, -1.0}, {5621344033864.9492, 3200.0, 7.0}),
        PTS({947404338076.4043, 1500.0, 3.9})),
    RKF45_CASES(4, "Rwd", interior, 2e11, 5.8e12, 500.0, 3800.0, -1.0, 7.5,
        PTS({241870691848.06982, 341.06582832660587, 4.4899401167002768},
            {1023266097591.4507, 300.0, 4.6641903607594939}, {5673845252588.4648, 1500.0, -1.0}),
        PTS({358667314408.66736, 3200.0, 3.8004514050632912})),
    RKF45_CASES(5, "Brg", interior, 2e11, 6.5e12, 500.0, 3800.0, 3.5, 8.5,
        PTS({1154753559009.6982, 426.51807825993586, 5.3806449113188624},
            {878554263146.92529, 404.35721938675277, -1.0}, {6443239108896.835, 1500.0, 8.0}),
        PTS({3309588087488.4385, 300.0, 6.7705605808140916})),
    RKF45_CASES(6, "PPv", interior, 2e11, 6.7e12, 500.0, 3800.0, -1.0, 9.0,
        PTS({1291253582136.9932, 436.92105277494039, 5.516559584626723},
            {6772054185876.1172, 714.82090872150081, -1.0}, {3507582529161.1299, 1500.0, -1.0}),
        PTS({6066243360208.3936, 300.0, 0.5})),
    RKF45_CASES(1, "Fe liquid below P0", surface, 2e5, 7e5, 500.0, 4800.0, -1.0, 12.0,
        PTS({5e5, 1000.0, 7.0}, {5e5, 1000.0, -1.0}, {3e5, 3000.0, 0.6}),
        PTS({5e5, 1000.0, 0.5}, {6e5, 2000.0, 9.0})),
};

#undef PTS
#undef RKF45_CASES

aad::verify::io_spec<NA> make_spec(const rcase& c) {
    const double d = double(c.dir);
    aad::verify::io_spec<NA> s{c.name,
                               {false, false, false, false, false, false, false, false, false, false,
                                true, true, true, true, true, true, true},
                               {c.g.t, c.g.h, c.g.r, c.P, c.T, signed_range(c.g.k0, d), signed_range(c.g.k1, -d),
                                signed_range(c.g.k2, -d), c.g.M, c.rg,
                                {0.0, 1.0}, {0.0, 1.0}, {0.0, 1.0}, {0.0, 1.0}, {0.0, 1.0}, {0.0, 1.0}, {0.0, 1.0}},
                               {},
                               {}};
    for (std::size_t k = 0; k < c.v1.size(); ++k) s.v1_points.push_back(at(c, c.v1[k], k));
    for (std::size_t k = 0; k < c.v23.size(); ++k) s.v23_points.push_back(at(c, c.v23[k], k));
    return s;
}

// Forward on double / long double / dual: pack y and k1, call, unpack the rescaled outputs (err is dropped).
auto forward_at(const rcase& c) {
    return [dir = c.dir, ph = c.phase](auto& t, auto& h, auto& r, auto& P, auto& T, auto& ka, auto& kb, auto& kc,
                                       auto& Mtot, auto& rg, auto& o0, auto& o1, auto& o2, auto& d0, auto& d1,
                                       auto& d2, auto& rho) {
        using S = std::remove_reference_t<decltype(t)>;
        const S y[3] = {r, P, T};
        const S k[3] = {ka, kb, kc};
        S Y[3];
        aad::scalar_t<S> e[3];
        S d[3];
        const S g = rkf45_step(t, h, y, k, Mtot, rg, dir, ph, Y, e, d);
        o0 = S(KY0) * Y[0];
        o1 = S(KY1) * Y[1];
        o2 = S(KY2) * Y[2];
        d0 = S(KD0) * d[0];
        d1 = S(KD1) * d[1];
        d2 = S(KD2) * d[2];
        rho = S(KR) * g;
    };
}

// Adjoint: the same packing on ad<double> (struct copies carry .v and .a both ways; test code only); each seed is
// multiplied by its unit factor on entry, each output value by it on exit.
auto adjoint_at(const rcase& c) {
    return [dir = c.dir, ph = c.phase](aad::ad<double>& t, aad::ad<double>& h, aad::ad<double>& r,
                                       aad::ad<double>& P, aad::ad<double>& T, aad::ad<double>& ka,
                                       aad::ad<double>& kb, aad::ad<double>& kc, aad::ad<double>& Mtot,
                                       aad::ad<double>& rg, aad::ad<double>& o0, aad::ad<double>& o1,
                                       aad::ad<double>& o2, aad::ad<double>& d0, aad::ad<double>& d1,
                                       aad::ad<double>& d2, aad::ad<double>& rho) {
        aad::ad<double> y[3] = {r, P, T};
        aad::ad<double> k[3] = {ka, kb, kc};
        aad::ad<double> Y[3];
        Y[0].a = KY0 * o0.a;
        Y[1].a = KY1 * o1.a;
        Y[2].a = KY2 * o2.a;
        double e[3];
        aad::ad<double> d[3];
        d[0].a = KD0 * d0.a;
        d[1].a = KD1 * d1.a;
        d[2].a = KD2 * d2.a;
        aad::ad<double> out;
        out.a = KR * rho.a;
        rkf45_step_adj(t, h, y, k, Mtot, rg, dir, ph, Y, e, d, out);
        r = y[0];
        P = y[1];
        T = y[2];
        ka = k[0];
        kb = k[1];
        kc = k[2];
        o0.v = KY0 * Y[0].v;  o0.a = Y[0].a;
        o1.v = KY1 * Y[1].v;  o1.a = Y[1].a;
        o2.v = KY2 * Y[2].v;  o2.a = Y[2].a;
        d0.v = KD0 * d[0].v;  d0.a = d[0].a;
        d1.v = KD1 * d[1].v;  d1.a = d[1].a;
        d2.v = KD2 * d[2].v;  d2.a = d[2].a;
        rho.v = KR * out.v;   rho.a = out.a;
    };
}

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
