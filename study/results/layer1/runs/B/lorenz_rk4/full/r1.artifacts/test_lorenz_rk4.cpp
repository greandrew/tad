// tests/adjoint/test_lorenz_rk4.cpp — V1/V2/V3 for lorenz_rk4 (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierB/lorenz_rk4.hpp"
#include "src/adjoint/lorenz_rk4_adj.hpp"

// lorenz_rk4<N>(x0, y0, z0, sigma, rho, beta): N RK4 steps (dt = 0.025) of Lorenz-63, returns z(N dt).
// Six scalar inputs, scalar return. N is a template trip count that the generic macro cannot pass, so
// the lambdas below fix N = 32 (the documented default, T = 0.8 below two Lyapunov times).
// Polynomial in all six arguments: no branches, no kinks, no domain constraints. The domain is the
// chaotic regime around the classical parameters (sigma 10, rho 28, beta 8/3) and a trajectory-sized box
// of initial states, where the derivatives stay O(1..100) over T = 0.8.
// Hand-chosen points: the classical start (1, 1, 1); the origin fixed point (z stays 0); the pair
// related by the (x, y) -> (-x, -y) symmetry; a non-chaotic rho < 1 (decays to the origin).
constexpr int lorenz_n = 32;

static const aad::verify::spec<6> lorenz_rk4_spec{
    "lorenz_rk4",
    {{-10.0, 10.0}, {-10.0, 10.0}, {5.0, 40.0}, {8.0, 12.0}, {20.0, 32.0}, {2.0, 3.5}},
    {   // V1 extra points (no kinks, so no distance constraint)
        {1.0, 1.0, 1.0, 10.0, 28.0, 8.0 / 3},
        {0.0, 0.0, 0.0, 10.0, 28.0, 8.0 / 3},
        {5.0, -3.0, 20.0, 10.0, 28.0, 8.0 / 3},
        {-5.0, 3.0, 20.0, 10.0, 28.0, 8.0 / 3},
        {2.0, -1.0, 3.0, 10.0, 0.5, 8.0 / 3},
    },
    {   // V2/V3 extra points
        {1.0, 1.0, 1.0, 10.0, 28.0, 8.0 / 3},
        {0.0, 0.0, 0.0, 10.0, 28.0, 8.0 / 3},
        {5.0, -3.0, 20.0, 10.0, 28.0, 8.0 / 3},
        {-5.0, 3.0, 20.0, 10.0, 28.0, 8.0 / 3},
        {2.0, -1.0, 3.0, 10.0, 0.5, 8.0 / 3},
    },
};

static constexpr auto lorenz_rk4_fwd = [](auto... x) { return lorenz_rk4<lorenz_n>(x...); };   // double / dual<double>
static constexpr auto lorenz_rk4_rev = [](auto&... a) { lorenz_rk4_adj<lorenz_n>(a...); };     // ad<double>, out last

TEST_CASE("V1 finite difference: lorenz_rk4") {
    ::aad::verify::v1(lorenz_rk4_spec, lorenz_rk4_fwd, lorenz_rk4_rev);
}
TEST_CASE("V2 dot-product: lorenz_rk4") {
    ::aad::verify::v2(lorenz_rk4_spec, lorenz_rk4_fwd, lorenz_rk4_rev);
}
TEST_CASE("V3 contract: lorenz_rk4") {
    ::aad::verify::v3(lorenz_rk4_spec, lorenz_rk4_fwd, lorenz_rk4_rev);
}
