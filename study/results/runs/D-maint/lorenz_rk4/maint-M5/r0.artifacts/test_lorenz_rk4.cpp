// tests/adjoint/test_lorenz_rk4.cpp — V1/V2/V3 for lorenz_rk4 (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierB/lorenz_rk4.hpp"
#include "src/adjoint/lorenz_rk4_adj.hpp"

// lorenz_rk4<N>(x0, y0, z0, sigma, rho, beta): N RK4 steps of dt = 0.025 of the Lorenz-63 system, returns
// z(N dt) + 0.1 e with e = sum over steps of dt * x(after the step).
// The trip count N is a template parameter, so the AAD_VERIFY_ADJOINT macro (which pastes NAME##_adj) cannot name
// lorenz_rk4<N>; the drivers are called directly with wrapper lambdas (as in test_llsq_term.cpp). N = 32 (T = 0.8,
// the documented default) is the main case; N = 1 is the shortest loop.
// No branches, no kinks: the function is a polynomial in all six arguments. Domain: initial state around the
// Lorenz attractor, parameters around the classical chaotic regime (sigma = 10, rho = 28, beta = 8/3), where RK4
// with dt = 0.025 is stable. Hand-chosen points: the classical parameters from (1, 1, 1), and a point on the
// attractor; both are in the V1 and V2/V3 lists.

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
// (kept outside this repository's snapshots), inlined so the test stays self-contained. lorenz_rk4 is a
// polynomial with no branches or kinks; both N = 32 and the smallest instantiation N = 1 (one loop iteration)
// are run. Every point is in V2/V3. The origin is a V1 point only for N = 1: it is the saddle of the Lorenz
// system (unstable eigenvalue 11.8, growth ~1.3e4 over T = 0.8) and f = 0 there, so for N = 32 the central
// difference's cubic truncation term (e is odd in (x0, y0)) is ~5e-5 relative at the harness step — the
// reference, not the adjoint, misses V1's 1e-6 (V2 passes there at the rounding level).
#include <array>
#include <vector>

#define B2_VERIFY(LABEL, SPEC, F, ADJ)                                                        \
    TEST_CASE("V1 finite difference: " LABEL " (B2 points)") { ::aad::verify::v1(SPEC, F, ADJ); }                          \
    TEST_CASE("V2 dot-product: " LABEL " (B2 points)") { ::aad::verify::v2(SPEC, F, ADJ); }                          \
    TEST_CASE("V3 contract: " LABEL " (B2 points)") { ::aad::verify::v3(SPEC, F, ADJ); }

namespace hidden {
inline aad::verify::spec<6> lorenz_rk4_spec(const char* name, bool origin_in_v1) {
    aad::verify::spec<6> s{name, {{-15, 15}, {-15, 15}, {5, 40}, {8, 12}, {20, 35}, {2, 3.5}}, {}, {}};
    const std::array<double, 6> origin = {0, 0, 0, 10, 28, 8.0 / 3};   // the fixed point at the origin
    const std::vector<std::array<double, 6>> pts = {
        {1, 1, 1, 10, 28, 8.0 / 3},        // the classic start
        {5, -3, 20, 10, 28, 8.0 / 3},      // a symmetric pair: z and its (z0, sigma, rho, beta)
        {-5, 3, 20, 10, 28, 8.0 / 3},      //   gradient agree, the (x0, y0) gradient changes sign
        {0.5, -2, 25, 10, 28, 8.0 / 3},    // near the lobe switch (x crosses 0)
    };
    s.v1_points = pts;
    if (origin_in_v1) s.v1_points.push_back(origin);
    s.v23_points = pts;
    s.v23_points.push_back(origin);
    return s;
}
inline const auto lorenz_32 = lorenz_rk4_spec("hidden:lorenz_rk4<32>", false);
inline const auto lorenz_1 = lorenz_rk4_spec("hidden:lorenz_rk4<1>", true);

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
