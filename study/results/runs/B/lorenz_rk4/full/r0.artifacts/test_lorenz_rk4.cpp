// tests/adjoint/test_lorenz_rk4.cpp — V1/V2/V3 for lorenz_rk4 (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierB/lorenz_rk4.hpp"
#include "src/adjoint/lorenz_rk4_adj.hpp"

// lorenz_rk4<N>(x0, y0, z0, sigma, rho, beta): N RK4 steps of the Lorenz-63 system, returns z(N dt).
// Polynomial in all six arguments: no branches, no kinks, no domain constraints. The domain brackets the classical
// chaotic regime (sigma = 10, rho = 28, beta = 8/3) with initial states of attractor size; dt * (sigma + 1) <= 0.33
// is well inside RK4's stability region, so the integration stays bounded at every random point.
// Hand-chosen points: the classical start (1, 1, 1) with the classical parameters; a state near the attractor's
// C- fixed point; the sub-critical regime rho = 0.5 (decay to the origin); the origin itself (a fixed point, V2/V3).
// Cases: N = 32 (T = 0.8, the documented default) and N = 1 (one iteration of the loop).

static constexpr auto lorenz_f32   = [](auto... a) { return lorenz_rk4<32>(a...); };
static constexpr auto lorenz_adj32 = [](auto&... a) { lorenz_rk4_adj<32>(a...); };
static constexpr auto lorenz_f1    = [](auto... a) { return lorenz_rk4<1>(a...); };
static constexpr auto lorenz_adj1  = [](auto&... a) { lorenz_rk4_adj<1>(a...); };

static aad::verify::spec<6> lorenz_spec(const char* name) {
    return aad::verify::spec<6>{
        name,
        {{-8.0, 8.0}, {-8.0, 8.0}, {5.0, 35.0}, {8.0, 12.0}, {20.0, 32.0}, {2.0, 3.5}},
        {   // V1 extra points
            {1.0, 1.0, 1.0, 10.0, 28.0, 8.0 / 3.0},
            {-8.0, -8.0, 27.0, 10.0, 28.0, 8.0 / 3.0},
            {1.0, 1.0, 1.0, 10.0, 0.5, 8.0 / 3.0},
        },
        {   // V2/V3 extra points
            {1.0, 1.0, 1.0, 10.0, 28.0, 8.0 / 3.0},
            {-8.0, -8.0, 27.0, 10.0, 28.0, 8.0 / 3.0},
            {1.0, 1.0, 1.0, 10.0, 0.5, 8.0 / 3.0},
            {0.0, 0.0, 0.0, 10.0, 28.0, 8.0 / 3.0},
        },
    };
}

static const auto spec32 = lorenz_spec("lorenz_rk4 N32");
static const auto spec1  = lorenz_spec("lorenz_rk4 N1");

TEST_CASE("V1 finite difference: lorenz_rk4") {
    ::aad::verify::v1(spec32, lorenz_f32, lorenz_adj32);
    ::aad::verify::v1(spec1, lorenz_f1, lorenz_adj1);
}
TEST_CASE("V2 dot-product: lorenz_rk4") {
    ::aad::verify::v2(spec32, lorenz_f32, lorenz_adj32);
    ::aad::verify::v2(spec1, lorenz_f1, lorenz_adj1);
}
TEST_CASE("V3 contract: lorenz_rk4") {
    ::aad::verify::v3(spec32, lorenz_f32, lorenz_adj32);
    ::aad::verify::v3(spec1, lorenz_f1, lorenz_adj1);
}
