// tests/adjoint/test_lorenz_rk4.cpp — V1/V2/V3 for lorenz_rk4 (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierB/lorenz_rk4.hpp"
#include "src/adjoint/lorenz_rk4_adj.hpp"

// lorenz_rk4<N>(x0, y0, z0, sigma, rho, beta): N classical RK4 steps of the Lorenz-63 system, returns z(N dt).
// Arithmetic only: no branches, no kinks, no domain constraints. The template trip count N is passed through
// lambdas (the one-line macro cannot token-paste a template argument list).
// Random domain around the chaotic regime (sigma ~ 10, rho ~ 28, beta ~ 8/3) with initial states of attractor
// magnitude; RK4 with dt = 0.025 is well inside its stability region there (|dt * lambda| < 1).
// Hand-chosen points (V1 and V2/V3): the classic start (1, 1, 1), the origin equilibrium (trajectory stays at 0),
// the nontrivial equilibrium C+ = (sqrt(beta (rho - 1)), sqrt(beta (rho - 1)), rho - 1), and a sub-critical
// rho = 0.5 decaying trajectory. Cases: the default N = 32 and the smallest instantiation N = 1.

static aad::verify::spec<6> make_spec(const char* name) {
    aad::verify::spec<6> s{name,
                           {{-10.0, 10.0}, {-10.0, 10.0}, {5.0, 35.0}, {8.0, 12.0}, {20.0, 32.0}, {2.0, 3.5}},
                           {},
                           {}};
    const double cp = 8.48528137423857;   // sqrt(8/3 * 27)
    const std::vector<std::array<double, 6>> hand = {
        {1.0, 1.0, 1.0, 10.0, 28.0, 8.0 / 3.0},
        {0.0, 0.0, 0.0, 10.0, 28.0, 8.0 / 3.0},
        {cp, cp, 27.0, 10.0, 28.0, 8.0 / 3.0},
        {5.0, -3.0, 2.0, 10.0, 0.5, 8.0 / 3.0},
    };
    s.v1_points = hand;
    s.v23_points = hand;
    return s;
}

static const auto spec_32 = make_spec("lorenz_rk4 N32");
static const auto spec_1 = make_spec("lorenz_rk4 N1");

static constexpr auto f32 = [](auto... x) { return lorenz_rk4<32>(x...); };
static constexpr auto a32 = [](auto&... a) { lorenz_rk4_adj<32>(a...); };
static constexpr auto f1 = [](auto... x) { return lorenz_rk4<1>(x...); };
static constexpr auto a1 = [](auto&... a) { lorenz_rk4_adj<1>(a...); };

TEST_CASE("V1 finite difference: lorenz_rk4") {
    ::aad::verify::v1(spec_32, f32, a32);
    ::aad::verify::v1(spec_1, f1, a1);
}
TEST_CASE("V2 dot-product: lorenz_rk4") {
    ::aad::verify::v2(spec_32, f32, a32);
    ::aad::verify::v2(spec_1, f1, a1);
}
TEST_CASE("V3 contract: lorenz_rk4") {
    ::aad::verify::v3(spec_32, f32, a32);
    ::aad::verify::v3(spec_1, f1, a1);
}
