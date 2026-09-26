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
