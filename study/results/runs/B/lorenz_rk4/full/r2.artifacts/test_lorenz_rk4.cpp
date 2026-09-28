// tests/adjoint/test_lorenz_rk4.cpp — V1/V2/V3 for lorenz_rk4 (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierB/lorenz_rk4.hpp"
#include "src/adjoint/lorenz_rk4_adj.hpp"

// lorenz_rk4<N>(x0, y0, z0, sigma, rho, beta): N RK4 steps of dt = 0.025 of the Lorenz-63 system, returning z.
// Polynomial right-hand side: smooth everywhere, no domain constraints, no branches, no kinks. N is a template
// parameter, so the drivers are called with explicit lambdas (AAD_VERIFY_ADJOINT cannot pass it).
// Random domain: initial state around the attractor, x0, y0 in [-10, 10], z0 in [5, 40]; parameters around the
// classical chaotic regime, sigma in [8, 12], rho in [20, 32], beta in [2, 3.5]. N = 32 integrates to T = 0.8.
// Extra points (V1 and V2/V3): the classical case (1, 1, 1, 10, 28, 8/3); the origin (an equilibrium: the z-axis
// is invariant, so dz/dx0 = dz/dy0 = 0 and z stays 0); the equilibrium C+ = (sqrt(beta (rho - 1)), same, rho - 1);
// a point with negative x0, y0 and small z0. V2/V3 only: all-zero arguments.
// Cases: N = 32 (the documented default) and N = 1 (one iteration of the loop).

template <int STEPS>
struct lorenz_case {
    static constexpr auto f = [](auto... a) { return lorenz_rk4<STEPS>(a...); };
    static constexpr auto adj = [](auto&... a) { lorenz_rk4_adj<STEPS>(a...); };
};

static aad::verify::spec<6> make_spec(const char* name) {
    const double beta = 8.0 / 3.0;
    const double cp = 8.48528137423857;   // sqrt(beta * (rho - 1)) for rho = 28, beta = 8/3: sqrt(72)
    aad::verify::spec<6> s{name, {{-10.0, 10.0}, {-10.0, 10.0}, {5.0, 40.0}, {8.0, 12.0}, {20.0, 32.0}, {2.0, 3.5}},
                           {}, {}};
    s.v1_points = {{1.0, 1.0, 1.0, 10.0, 28.0, beta},
                   {0.0, 0.0, 0.0, 10.0, 28.0, beta},
                   {cp, cp, 27.0, 10.0, 28.0, beta},
                   {-6.0, -3.5, 2.0, 9.0, 24.0, 3.0}};
    s.v23_points = s.v1_points;
    s.v23_points.push_back({0.0, 0.0, 0.0, 0.0, 0.0, 0.0});
    return s;
}

using case32 = lorenz_case<32>;
using case1 = lorenz_case<1>;
static const auto spec32 = make_spec("lorenz_rk4 N32");
static const auto spec1 = make_spec("lorenz_rk4 N1");

TEST_CASE("V1 finite difference: lorenz_rk4") {
    ::aad::verify::v1(spec32, case32::f, case32::adj);
    ::aad::verify::v1(spec1, case1::f, case1::adj);
}
TEST_CASE("V2 dot-product: lorenz_rk4") {
    ::aad::verify::v2(spec32, case32::f, case32::adj);
    ::aad::verify::v2(spec1, case1::f, case1::adj);
}
TEST_CASE("V3 contract: lorenz_rk4") {
    ::aad::verify::v3(spec32, case32::f, case32::adj);
    ::aad::verify::v3(spec1, case1::f, case1::adj);
}
