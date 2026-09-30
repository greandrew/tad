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
// The function has three output slots and a return value, so it is verified with the `_io` drivers on a flat argument
// list: 0 x, 1 r, 2 P, 3 T, 4 Mtot, 5 rho_guess (pure inputs), 6-8 dydx[0..2], 9 the returned density (in-out mask
// true; written once and never read, so their pre-state is ignored — domain [0, 1] is arbitrary, points pad with 0 —
// and their adjoint on exit is 0).
// Output units: in cgs dr/dm ~ 1e-20..1e-18, dP/dm ~ 1e-16..1e-14 and dT/dm ~ 1e-25, below the harness's floor of 1 in
// every scale, which would make every check vacuous. The wrappers therefore report output k as K_k times the forward's
// (K_k a power of two per case, so the rescaling is exact): the forward lambda returns K_k * dydx[k] and K_3 * rho, the
// adjoint lambda seeds hydro_rhs_adj with K_k * ybar_k and reports K_k * value. With the planetary domains below
// |K_k f_k| / D_i >= 1 for every argument (D_i <= 6e27 g), so V1 is the harness's relative, unit-invariant check. The
// density is scaled by 2^40 so that its derivative in P (~1e-12 cm^3/g per microbar) is judged relatively too.
// The inputs are not rescaled.
// Branches: the source-level dir > 0 (an R7 integer, no kink): every phase has a dir = +1 and a dir = -1 case.
// Value-dependent switches inside the callees are those of eos_density (start, limiter, recorded count: below V1's
// resolution, see test_eos_density.cpp) and eos_dTdm's r < 1. Planetary cases ("outer"): r in [2e8, 4e8] cm, enclosed
// mass m in [1e27, 3e27] g (dir = +1: x = m; dir = -1: x in [1e27, 3e27], Mtot in [4e27, 6e27], so Mtot - x >= 1e27),
// (P, T, rho_guess) domains and hand points of test_eos_density.cpp per phase (the converging path; Brg guesses >= 3.5).
// "centre" cases (phase 0): r in [0.1, 0.9] cm, masses of 50-200 g, the r < 1 arm of eos_dTdm (dT/dm = 0); h_r =
// eps^(1/3) * 0.9 = 5.5e-6, so every V1 point is >= 10h from r = 1; V2/V3 add r = 1 - 1e-7 and r = 1 exactly (the r >= 1
// arm). r = 0 is excluded (dr/dm = 1/0).
namespace {

using P6 = std::array<double, 6>;
using P3 = std::array<double, 3>;

struct hcase {
    const char* name;
    int phase;
    int dir;
    double K[4];                 // output units: dydx[0..2], rho
    aad::verify::range dom[6];   // x, r, P, T, Mtot, rho_guess
    std::vector<P6> v1;
    std::vector<P6> v23;
};

// (P, T, rho_guess) triples placed at two interior (x, r, Mtot) positions.
std::vector<P6> at_interior(const std::vector<P3>& t) {
    std::vector<P6> out;
    for (std::size_t i = 0; i < t.size(); ++i) {
        const bool alt = (i % 2) != 0;
        out.push_back(P6{alt ? 1.3e27 : 2.0e27, alt ? 2.4e8 : 3.1e8, t[i][0], t[i][1], alt ? 4.6e27 : 5.3e27, t[i][2]});
    }
    return out;
}

constexpr double K0 = 0x1p160;   // dr/dm
constexpr double K1 = 0x1p148;   // dP/dm
constexpr double K2 = 0x1p190;   // dT/dm
constexpr double K3 = 0x1p40;    // rho

void add_phase(std::vector<hcase>& c, const char* up, const char* down, int ph, double Plo, double Phi, double Tlo,
               double Thi, double glo, double ghi, const std::vector<P3>& v1, const std::vector<P3>& v23) {
    c.push_back({up, ph, +1, {K0, K1, K2, K3},
                 {{1e27, 3e27}, {2e8, 4e8}, {Plo, Phi}, {Tlo, Thi}, {4e27, 6e27}, {glo, ghi}},
                 at_interior(v1), at_interior(v23)});
    c.push_back({down, ph, -1, {K0, K1, K2, K3},
                 {{1e27, 3e27}, {2e8, 4e8}, {Plo, Phi}, {Tlo, Thi}, {4e27, 6e27}, {glo, ghi}},
                 at_interior(v1), at_interior(v23)});
}

std::vector<hcase> cases() {
    std::vector<hcase> c;
    add_phase(c, "hydro_rhs 0 Fe hcp in", "hydro_rhs 0 Fe hcp out", 0, 1e11, 9e12, 300.0, 4000.0, -1.0, 20.0,
              {{7432689596213.7568, 707.08043067030599, 16.882851357230034}, {1202403744690.0334, 300.0, -1.0},
               {8888890225481.623, 1500.0, -1.0}, {4376356676588.9673, 608.93177680783731, 14.792279053146308}},
              {{0.0, 300.0, -1.0}, {227000148305.46033, 3200.0, -1.0}, {4376356676588.9673, 608.93177680783731, 0.5}});
    add_phase(c, "hydro_rhs 1 Fe liquid in", "hydro_rhs 1 Fe liquid out", 1, 1e10, 4.5e12, 300.0, 5000.0, -1.0, 20.0,
              {{107564063589.86874, 3200.0, 6.8077981651376147}, {494643004531.47052, 300.0, 9.1905275229357812},
               {4600121714044.5332, 1500.0, 14.296376146788992}, {1866675887671.7527, 650.0, -1.0}},
              {{1e6, 1811.0, 7.0}, {2882520324.8545427, 300.0, 7.4885779816513773}});
    add_phase(c, "hydro_rhs 2 Fo in", "hydro_rhs 2 Fo out", 2, 1e9, 4.8e12, 300.0, 4000.0, -1.0, 7.0,
              {{75296439497.357101, 316.27243989751901, 3.3872655294623448}, {732748017033.57544, 300.0, -1.0},
               {2174046930197.0796, 1500.0, 5.0}, {4834530176803.9727, 1500.0, -1.0}},
              {{100000.0, 300.0, 3.2216970699172753}, {0.0, 300.0, 3.2216968170368672},
               {812966017463.974, 3200.0, 4.3492907029997712}});
    add_phase(c, "hydro_rhs 3 Wds in", "hydro_rhs 3 Wds out", 3, 1e9, 6e12, 300.0, 4000.0, -1.0, 7.5,
              {{106368811961.00735, 321.79854924588625, 3.6693152826497997}, {947404338076.4043, 300.0, -1.0},
               {2750055766019.686, 1500.0, -1.0}, {6021344033864.9492, 3200.0, 7.0}},
              {{0.0, 300.0, -1.0}, {106368811961.00735, 321.79854924588625, 3.6693152826497997}});
    add_phase(c, "hydro_rhs 4 Rwd in", "hydro_rhs 4 Rwd out", 4, 1e9, 6.1e12, 300.0, 4000.0, -1.0, 7.5,
              {{241870691848.06982, 341.06582832660587, 4.4899401167002768}, {1023266097591.4507, 300.0, 4.6641903607594939},
               {6173845252588.4648, 1500.0, -1.0}},
              {{0.0, 300.0, 3.4549558227848101}, {358667314408.66736, 3200.0, 3.8004514050632912}});
    add_phase(c, "hydro_rhs 5 Brg in", "hydro_rhs 5 Brg out", 5, 1e10, 6.8e12, 300.0, 4000.0, 3.5, 8.5,
              {{1154753559009.6982, 426.51807825993586, 5.3806449113188624}, {878554263146.92529, 404.35721938675277, -1.0},
               {6943239108896.835, 1500.0, 8.0}},
              {{94205412375.224503, 3200.0, 3.9826826945965248}, {3309588087488.4385, 300.0, 6.7705605808140916}});
    add_phase(c, "hydro_rhs 6 PPv in", "hydro_rhs 6 PPv out", 6, 1e9, 7e12, 300.0, 4000.0, -1.0, 9.0,
              {{1291253582136.9932, 436.92105277494039, 5.516559584626723}, {7772054185876.1172, 714.82090872150081, -1.0},
               {3507582529161.1299, 1500.0, -1.0}},
              {{0.0, 300.0, -1.0}, {7066243360208.3936, 300.0, 0.5}});
    // centre, phase 0: dir = +1 (x = m in [50, 100] g), dir = -1 (x in [50, 100] g, Mtot in [150, 200] g).
    c.push_back({"hydro_rhs 0 Fe hcp centre in", 0, +1, {0x1p10, 0x1p30, 0x1p100, K3},
                 {{50.0, 100.0}, {0.1, 0.9}, {1e11, 9e12}, {300.0, 4000.0}, {150.0, 200.0}, {-1.0, 20.0}},
                 {P6{80.0, 0.5, 4376356676588.9673, 608.93177680783731, 170.0, 14.792279053146308}},
                 {P6{80.0, 1.0 - 1e-7, 1202403744690.0334, 300.0, 170.0, -1.0},
                  P6{80.0, 1.0, 7432689596213.7568, 707.08043067030599, 170.0, 16.882851357230034}}});
    c.push_back({"hydro_rhs 0 Fe hcp centre out", 0, -1, {0x1p10, 0x1p30, 0x1p100, K3},
                 {{50.0, 100.0}, {0.1, 0.9}, {1e11, 9e12}, {300.0, 4000.0}, {150.0, 200.0}, {-1.0, 20.0}},
                 {P6{80.0, 0.5, 4376356676588.9673, 608.93177680783731, 170.0, 14.792279053146308}},
                 {P6{80.0, 1.0 - 1e-7, 1202403744690.0334, 300.0, 170.0, -1.0},
                  P6{80.0, 1.0, 7432689596213.7568, 707.08043067030599, 170.0, 16.882851357230034}}});
    return c;
}

aad::verify::io_spec<10> make_spec(const hcase& c) {
    aad::verify::io_spec<10> s{c.name, {false, false, false, false, false, false, true, true, true, true}, {}, {}, {}};
    for (int i = 0; i < 6; ++i) s.domain[i] = c.dom[i];
    for (int i = 6; i < 10; ++i) s.domain[i] = {0.0, 1.0};
    for (const auto& p : c.v1) {
        std::array<double, 10> q{};
        for (int i = 0; i < 6; ++i) q[i] = p[i];
        s.v1_points.push_back(q);
    }
    for (const auto& p : c.v23) {
        std::array<double, 10> q{};
        for (int i = 0; i < 6; ++i) q[i] = p[i];
        s.v23_points.push_back(q);
    }
    return s;
}

// Forward on double / long double / dual: pack the flat slots into the array parameters, call, write the scaled outputs.
auto forward_at(const hcase& c) {
    return [ph = c.phase, dir = c.dir, k0 = c.K[0], k1 = c.K[1], k2 = c.K[2], k3 = c.K[3]](auto& a0, auto&... rest) {
        static_assert(sizeof...(rest) == 9);
        using S = std::remove_reference_t<decltype(a0)>;
        S* p[10] = {&a0, &rest...};
        const S y[3] = {*p[1], *p[2], *p[3]};
        S dydx[3] = {*p[6], *p[7], *p[8]};
        const S rho = hydro_rhs(*p[0], y, *p[4], *p[5], dir, ph, dydx);
        *p[6] = S(k0) * dydx[0];
        *p[7] = S(k1) * dydx[1];
        *p[8] = S(k2) * dydx[2];
        *p[9] = S(k3) * rho;
    };
}

// Adjoint: the same packing on ad<double> (struct copies carry .v and .a both ways; test code only). The seed of the
// scaled output K_k f_k is ybar_k, so f_k is seeded with K_k ybar_k; the reported value is K_k f_k.
auto adjoint_at(const hcase& c) {
    return [ph = c.phase, dir = c.dir, k0 = c.K[0], k1 = c.K[1], k2 = c.K[2], k3 = c.K[3]](aad::ad<double>& a0,
                                                                                         auto&... rest) {
        static_assert(sizeof...(rest) == 9);
        static_assert((std::is_same_v<std::remove_reference_t<decltype(rest)>, aad::ad<double>> && ...));
        aad::ad<double>* p[10] = {&a0, &rest...};
        const double k[4] = {k0, k1, k2, k3};
        aad::ad<double> y[3] = {*p[1], *p[2], *p[3]};
        aad::ad<double> dydx[3] = {*p[6], *p[7], *p[8]};
        aad::ad<double> rho = *p[9];
        for (int i = 0; i < 3; ++i) dydx[i].a *= k[i];
        rho.a *= k[3];
        hydro_rhs_adj(*p[0], y, *p[4], *p[5], dir, ph, dydx, rho);
        for (int i = 0; i < 3; ++i) *p[1 + i] = y[i];
        for (int i = 0; i < 3; ++i) { dydx[i].v *= k[i]; *p[6 + i] = dydx[i]; }
        rho.v *= k[3];
        *p[9] = rho;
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
