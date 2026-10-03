// tests/adjoint/test_lorenz_rk4.cpp — V1/V2/V3 for lorenz_rk4 (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierB/lorenz_rk4.hpp"
#include "src/adjoint/lorenz_rk4_adj.hpp"

// lorenz_rk4<N>(x0, y0, z0, sigma, rho, beta): N RK4 steps of dt = 0.025 of the Lorenz-63 system, returns z(N dt).
// The trip count N is a template parameter, so the AAD_VERIFY_ADJOINT macro (which pastes NAME##_adj) cannot name
// lorenz_rk4<N>; the drivers are called directly with wrapper lambdas (as in test_llsq_term.cpp). N = 32 (T = 0.8,
// the documented default) is the main case; N = 1 is the shortest loop.
// One kink: the final branch x(N dt) > y(N dt) selects z or 0.9 z; elsewhere the function is a polynomial in all six
// arguments. Domain: initial state around the Lorenz attractor, parameters around the classical chaotic regime
// (sigma = 10, rho = 28, beta = 8/3), where RK4 with dt = 0.025 is stable. The random points take both arms of the
// branch with the predicate clear of its threshold over the FD step. Hand-chosen points: the classical parameters
// from (1, 1, 1), and a point on the attractor; both are in the V1 and V2/V3 lists. The origin (a fixed point:
// x = y = 0 at every step) sits exactly on the kink and is therefore a V2/V3-only point (B2 list below).

namespace {

template <int N>
auto forward_n() {
    return [](auto... x) { return lorenz_rk4<N>(x...); };
}

template <int N>
auto adjoint_n() {
    return [](auto&... a) { lorenz_rk4_adj<N>(a...); };
}

aad::verify::spec<6> make_spec(const char* name) {
    return aad::verify::spec<6>{
        name,
        {{-10.0, 10.0}, {-10.0, 10.0}, {10.0, 40.0}, {8.0, 12.0}, {20.0, 32.0}, {2.0, 3.0}},
        {
            {1.0, 1.0, 1.0, 10.0, 28.0, 8.0 / 3.0},
            {-8.0, 7.0, 27.0, 10.0, 28.0, 8.0 / 3.0},
        },
        {
            {1.0, 1.0, 1.0, 10.0, 28.0, 8.0 / 3.0},
            {-8.0, 7.0, 27.0, 10.0, 28.0, 8.0 / 3.0},
        },
    };
}

}  // namespace

TEST_CASE("V1 finite difference: lorenz_rk4") {
    ::aad::verify::v1(make_spec("lorenz_rk4 N=32"), forward_n<32>(), adjoint_n<32>());
    ::aad::verify::v1(make_spec("lorenz_rk4 N=1"), forward_n<1>(), adjoint_n<1>());
}
TEST_CASE("V2 dot-product: lorenz_rk4") {
    ::aad::verify::v2(make_spec("lorenz_rk4 N=32"), forward_n<32>(), adjoint_n<32>());
    ::aad::verify::v2(make_spec("lorenz_rk4 N=1"), forward_n<1>(), adjoint_n<1>());
}
TEST_CASE("V3 contract: lorenz_rk4") {
    ::aad::verify::v3(make_spec("lorenz_rk4 N=32"), forward_n<32>(), adjoint_n<32>());
    ::aad::verify::v3(make_spec("lorenz_rk4 N=1"), forward_n<1>(), adjoint_n<1>());
}


// ================================================================================================
// Session B2: the experimenter's Tier B points, added after this adjoint was
// installed verbatim from study run B/lorenz_rk4/full/r0. They are the frozen hidden test of that session
// (kept outside this repository's snapshots), inlined so the test stays self-contained: points on the kinks and ties (V2/V3), clear of
// them (V1), and the smallest instantiation (one iteration of every loop). Every repeat's adjoint passed
// them.
#include <array>
#include <cmath>
#include <cstdint>
#include <random>
#include <type_traits>
#include <vector>
#include "src/forward/tierB/lorenz_rk4.hpp"

namespace hidden {
template <class S>
inline constexpr bool is_ad = std::is_same_v<std::remove_cvref_t<S>, aad::ad<double>>;

// Standard normals for the LIBOR paths: Box-Muller on the verify generator (stdlib-independent).
inline std::array<double, 40> normals(std::uint64_t seed) {
    std::mt19937_64 g(seed);
    std::array<double, 40> z{};
    for (double& v : z) {
        const double u1 = 1.0 - aad::verify::u01(g), u2 = aad::verify::u01(g);
        v = std::sqrt(-2.0 * std::log(u1)) * std::cos(6.283185307179586 * u2);
    }
    return z;
}

template <std::size_t N>
std::array<double, N> fill(double v) { std::array<double, N> a{}; a.fill(v); return a; }
}  // namespace hidden

#define B2_VERIFY(LABEL, SPEC, F, ADJ)                                                        \
    TEST_CASE("V1 finite difference: " LABEL " (B2 points)") { ::aad::verify::v1(SPEC, F, ADJ); }                          \
    TEST_CASE("V2 dot-product: " LABEL " (B2 points)") { ::aad::verify::v2(SPEC, F, ADJ); }                          \
    TEST_CASE("V3 contract: " LABEL " (B2 points)") { ::aad::verify::v3(SPEC, F, ADJ); }
#define B2_VERIFY_IO(LABEL, SPEC, F, ADJ)                                                     \
    TEST_CASE("V1 finite difference: " LABEL " (B2 points)") { ::aad::verify::v1_io(SPEC, F, ADJ); }                       \
    TEST_CASE("V2 dot-product: " LABEL " (B2 points)") { ::aad::verify::v2_io(SPEC, F, ADJ); }                       \
    TEST_CASE("V3 contract: " LABEL " (B2 points)") { ::aad::verify::v3_io(SPEC, F, ADJ); }

namespace hidden {
inline aad::verify::spec<6> lorenz_rk4_spec(const char* name) {
    aad::verify::spec<6> s{name, {{-15, 15}, {-15, 15}, {5, 40}, {8, 12}, {20, 35}, {2, 3.5}}, {}, {}};
    const std::vector<std::array<double, 6>> pts = {
        {1, 1, 1, 10, 28, 8.0 / 3},        // the classic start
        {0, 0, 0, 10, 28, 8.0 / 3},        // the fixed point at the origin
        {5, -3, 20, 10, 28, 8.0 / 3},      // a symmetric pair: z and its (z0, sigma, rho, beta)
        {-5, 3, 20, 10, 28, 8.0 / 3},      //   gradient agree, the (x0, y0) gradient changes sign
        {0.5, -2, 25, 10, 28, 8.0 / 3},    // near the lobe switch (x crosses 0)
    };
    // The origin is a fixed point with x = y = 0 at every step: exactly on the x > y kink of the final branch, so
    // V2/V3 only (V1 points must sit >= 10h from a kink).
    for (const auto& p : pts)
        if (!(p[0] == 0 && p[1] == 0 && p[2] == 0)) s.v1_points.push_back(p);
    s.v23_points = pts;
    return s;
}
inline const auto lorenz_32 = lorenz_rk4_spec("hidden:lorenz_rk4<32>");
inline const auto lorenz_1 = lorenz_rk4_spec("hidden:lorenz_rk4<1>");

template <int N>
struct lorenz_pack {
    template <class S>
    static S f(S x, S y, S z, S s, S r, S b) { return lorenz_rk4<N>(x, y, z, s, r, b); }
    template <class A>
    static void adj(A& x, A& y, A& z, A& s, A& r, A& b, A& out) { lorenz_rk4_adj<N>(x, y, z, s, r, b, out); }
};
}  // namespace hidden

using L32 = hidden::lorenz_pack<32>;
using L1 = hidden::lorenz_pack<1>;
B2_VERIFY("lorenz_rk4<32>", hidden::lorenz_32, [](auto... x) { return L32::f(x...); }, [](auto&... a) { L32::adj(a...); })
B2_VERIFY("lorenz_rk4<1>", hidden::lorenz_1, [](auto... x) { return L1::f(x...); }, [](auto&... a) { L1::adj(a...); })
