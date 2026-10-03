// tests/adjoint/test_lorenz_rk4.cpp — V1/V2/V3 for lorenz_rk4 (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierB/lorenz_rk4.hpp"
#include "src/adjoint/lorenz_rk4_adj.hpp"

// lorenz_rk4<N>(x0, y0, z0, sigma, rho, beta): N RK4 steps of the Lorenz-63 system, returning the final z.
// Polynomial in all six arguments: no branches, no kinks, no domain constraints. The step count N is a template
// parameter, so AAD_VERIFY_ADJOINT (which calls NAME(x...) with deduced arguments) cannot name it; the drivers are
// called directly with lambdas over lorenz_rk4<N> / lorenz_rk4_adj<N>.
// Domain: initial states on the attractor's scale, parameters around the classical chaotic regime; dt = 0.025 keeps
// RK4 stable there (|dt * lambda| <= 0.025 * (sigma + 1) < 0.5).
// Hand-chosen points: the classical (1, 1, 1; 10, 28, 8/3); the origin (an equilibrium); a sub-critical rho = 0.5
// (origin globally stable); a negative initial state.
// Cases: the documented N = 32 (T = 0.8) and the smallest instantiation N = 1.
static const aad::verify::spec<6> lorenz_spec_32{
    "lorenz_rk4 N32",
    {{-10.0, 10.0}, {-10.0, 10.0}, {5.0, 35.0}, {8.0, 12.0}, {20.0, 32.0}, {2.0, 3.5}},
    {
        {1.0, 1.0, 1.0, 10.0, 28.0, 8.0 / 3.0},
        {0.0, 0.0, 0.0, 10.0, 28.0, 8.0 / 3.0},
        {1.0, 1.0, 1.0, 10.0, 0.5, 8.0 / 3.0},
        {-5.0, -7.0, 20.0, 9.0, 24.0, 3.0},
    },
    {
        {1.0, 1.0, 1.0, 10.0, 28.0, 8.0 / 3.0},
        {0.0, 0.0, 0.0, 10.0, 28.0, 8.0 / 3.0},
        {1.0, 1.0, 1.0, 10.0, 0.5, 8.0 / 3.0},
        {-5.0, -7.0, 20.0, 9.0, 24.0, 3.0},
    },
};
static const aad::verify::spec<6> lorenz_spec_1{
    "lorenz_rk4 N1",
    {{-10.0, 10.0}, {-10.0, 10.0}, {5.0, 35.0}, {8.0, 12.0}, {20.0, 32.0}, {2.0, 3.5}},
    {
        {1.0, 1.0, 1.0, 10.0, 28.0, 8.0 / 3.0},
        {0.0, 0.0, 0.0, 10.0, 28.0, 8.0 / 3.0},
    },
    {
        {1.0, 1.0, 1.0, 10.0, 28.0, 8.0 / 3.0},
        {0.0, 0.0, 0.0, 10.0, 28.0, 8.0 / 3.0},
    },
};

static constexpr auto lorenz_f_32   = [](auto... a) { return lorenz_rk4<32>(a...); };
static constexpr auto lorenz_adj_32 = [](auto&... a) { lorenz_rk4_adj<32>(a...); };
static constexpr auto lorenz_f_1    = [](auto... a) { return lorenz_rk4<1>(a...); };
static constexpr auto lorenz_adj_1  = [](auto&... a) { lorenz_rk4_adj<1>(a...); };

TEST_CASE("V1 finite difference: lorenz_rk4") {
    ::aad::verify::v1(lorenz_spec_32, lorenz_f_32, lorenz_adj_32);
    ::aad::verify::v1(lorenz_spec_1, lorenz_f_1, lorenz_adj_1);
}
TEST_CASE("V2 dot-product: lorenz_rk4") {
    ::aad::verify::v2(lorenz_spec_32, lorenz_f_32, lorenz_adj_32);
    ::aad::verify::v2(lorenz_spec_1, lorenz_f_1, lorenz_adj_1);
}
TEST_CASE("V3 contract: lorenz_rk4") {
    ::aad::verify::v3(lorenz_spec_32, lorenz_f_32, lorenz_adj_32);
    ::aad::verify::v3(lorenz_spec_1, lorenz_f_1, lorenz_adj_1);
}
