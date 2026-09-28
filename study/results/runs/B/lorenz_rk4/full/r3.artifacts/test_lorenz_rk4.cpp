// tests/adjoint/test_lorenz_rk4.cpp — V1/V2/V3 for lorenz_rk4 (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierB/lorenz_rk4.hpp"
#include "src/adjoint/lorenz_rk4_adj.hpp"

// lorenz_rk4<N>(x0, y0, z0, sigma, rho, beta): arithmetic only, no branches, no kinks, no domain constraints.
// Domain: states around the attractor, parameters around the classical chaotic regime (sigma 10, rho 28, beta 8/3).
// Hand points: the classical start (1, 1, 1) and the origin (a fixed point; the parameter sensitivities vanish there
// but the state sensitivities do not). Cases: the documented N = 32 (T = 0.8) and the smallest instantiation N = 1.

static const aad::verify::spec<6> lorenz_spec_32{
    "lorenz_rk4 N32",
    {{-10.0, 10.0}, {-10.0, 10.0}, {10.0, 40.0}, {8.0, 12.0}, {20.0, 32.0}, {2.0, 3.5}},
    {{1.0, 1.0, 1.0, 10.0, 28.0, 8.0 / 3.0}, {0.0, 0.0, 0.0, 10.0, 28.0, 8.0 / 3.0}},
    {{1.0, 1.0, 1.0, 10.0, 28.0, 8.0 / 3.0}, {0.0, 0.0, 0.0, 10.0, 28.0, 8.0 / 3.0}},
};
static const aad::verify::spec<6> lorenz_spec_1{
    "lorenz_rk4 N1",
    {{-10.0, 10.0}, {-10.0, 10.0}, {10.0, 40.0}, {8.0, 12.0}, {20.0, 32.0}, {2.0, 3.5}},
    {{1.0, 1.0, 1.0, 10.0, 28.0, 8.0 / 3.0}, {0.0, 0.0, 0.0, 10.0, 28.0, 8.0 / 3.0}},
    {{1.0, 1.0, 1.0, 10.0, 28.0, 8.0 / 3.0}, {0.0, 0.0, 0.0, 10.0, 28.0, 8.0 / 3.0}},
};

static constexpr auto f32 = [](auto... x) { return lorenz_rk4<32>(x...); };
static constexpr auto adj32 = [](auto&... a) { lorenz_rk4_adj<32>(a...); };
static constexpr auto f1 = [](auto... x) { return lorenz_rk4<1>(x...); };
static constexpr auto adj1 = [](auto&... a) { lorenz_rk4_adj<1>(a...); };

TEST_CASE("V1 finite difference: lorenz_rk4") {
    ::aad::verify::v1(lorenz_spec_32, f32, adj32);
    ::aad::verify::v1(lorenz_spec_1, f1, adj1);
}
TEST_CASE("V2 dot-product: lorenz_rk4") {
    ::aad::verify::v2(lorenz_spec_32, f32, adj32);
    ::aad::verify::v2(lorenz_spec_1, f1, adj1);
}
TEST_CASE("V3 contract: lorenz_rk4") {
    ::aad::verify::v3(lorenz_spec_32, f32, adj32);
    ::aad::verify::v3(lorenz_spec_1, f1, adj1);
}
