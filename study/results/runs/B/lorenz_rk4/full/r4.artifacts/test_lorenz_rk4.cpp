// tests/adjoint/test_lorenz_rk4.cpp — V1/V2/V3 for lorenz_rk4 (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierB/lorenz_rk4.hpp"
#include "src/adjoint/lorenz_rk4_adj.hpp"

// lorenz_rk4<N>(x0, y0, z0, sigma, rho, beta): N RK4 steps of the Lorenz-63 system, returns z(N dt).
// Polynomial in all six arguments: no branches, no kinks, no domain constraints. The step count N is a template
// parameter (fixed loop), so the macro's NAME##_adj pasting cannot be used; the drivers are called directly.
// Random domain: initial state around the attractor, parameters around the classical (10, 28, 8/3).
// Hand-chosen points: the classical parameters from (1, 1, 1); the origin (a fixed point, z stays 0);
// the sub-critical regime rho = 0.5 (decay to the origin); a state with negative x0, y0.
// Cases: the documented N = 32 (T = 0.8) and the smallest instantiation N = 1.
static const aad::verify::spec<6> lorenz_rk4_spec_32{
    "lorenz_rk4 N32",
    {{-10.0, 10.0}, {-10.0, 10.0}, {5.0, 35.0}, {8.0, 12.0}, {20.0, 32.0}, {2.0, 3.0}},
    {   // V1 extra points (no kinks)
        {1.0, 1.0, 1.0, 10.0, 28.0, 8.0 / 3.0},
        {0.0, 0.0, 0.0, 10.0, 28.0, 8.0 / 3.0},
        {3.0, -2.0, 4.0, 10.0, 0.5, 8.0 / 3.0},
        {-5.0, -8.0, 20.0, 10.0, 28.0, 8.0 / 3.0},
    },
    {   // V2/V3 extra points
        {1.0, 1.0, 1.0, 10.0, 28.0, 8.0 / 3.0},
        {0.0, 0.0, 0.0, 10.0, 28.0, 8.0 / 3.0},
        {3.0, -2.0, 4.0, 10.0, 0.5, 8.0 / 3.0},
        {-5.0, -8.0, 20.0, 10.0, 28.0, 8.0 / 3.0},
    },
};
static const aad::verify::spec<6> lorenz_rk4_spec_1{
    "lorenz_rk4 N1",
    {{-10.0, 10.0}, {-10.0, 10.0}, {5.0, 35.0}, {8.0, 12.0}, {20.0, 32.0}, {2.0, 3.0}},
    {
        {1.0, 1.0, 1.0, 10.0, 28.0, 8.0 / 3.0},
        {0.0, 0.0, 0.0, 10.0, 28.0, 8.0 / 3.0},
        {-5.0, -8.0, 20.0, 10.0, 28.0, 8.0 / 3.0},
    },
    {
        {1.0, 1.0, 1.0, 10.0, 28.0, 8.0 / 3.0},
        {0.0, 0.0, 0.0, 10.0, 28.0, 8.0 / 3.0},
        {-5.0, -8.0, 20.0, 10.0, 28.0, 8.0 / 3.0},
    },
};

static constexpr auto lorenz_rk4_32     = [](auto... x) { return lorenz_rk4<32>(x...); };
static constexpr auto lorenz_rk4_adj_32 = [](auto&... a) { lorenz_rk4_adj<32>(a...); };
static constexpr auto lorenz_rk4_1      = [](auto... x) { return lorenz_rk4<1>(x...); };
static constexpr auto lorenz_rk4_adj_1  = [](auto&... a) { lorenz_rk4_adj<1>(a...); };

TEST_CASE("V1 finite difference: lorenz_rk4") {
    ::aad::verify::v1(lorenz_rk4_spec_32, lorenz_rk4_32, lorenz_rk4_adj_32);
    ::aad::verify::v1(lorenz_rk4_spec_1, lorenz_rk4_1, lorenz_rk4_adj_1);
}
TEST_CASE("V2 dot-product: lorenz_rk4") {
    ::aad::verify::v2(lorenz_rk4_spec_32, lorenz_rk4_32, lorenz_rk4_adj_32);
    ::aad::verify::v2(lorenz_rk4_spec_1, lorenz_rk4_1, lorenz_rk4_adj_1);
}
TEST_CASE("V3 contract: lorenz_rk4") {
    ::aad::verify::v3(lorenz_rk4_spec_32, lorenz_rk4_32, lorenz_rk4_adj_32);
    ::aad::verify::v3(lorenz_rk4_spec_1, lorenz_rk4_1, lorenz_rk4_adj_1);
}
