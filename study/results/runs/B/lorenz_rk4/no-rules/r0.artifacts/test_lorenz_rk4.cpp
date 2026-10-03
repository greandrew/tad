// tests/adjoint/test_lorenz_rk4.cpp — V1/V2/V3 for lorenz_rk4 (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierB/lorenz_rk4.hpp"
#include "src/adjoint/lorenz_rk4_adj.hpp"

// lorenz_rk4<N>(x0, y0, z0, sigma, rho, beta): six differentiated scalars, return z(N dt).
// Arithmetic only, no branches, fixed trip count N: no kinks, so every point is a V1 point.
// Domain: the chaotic regime around the classical parameters, state narrowed to x0, y0 in [-10, 10],
// z0 in [10, 30] so the V1 step h_i = eps^(1/3)*max(|x_i|, D_i) stays small enough for the central
// difference's truncation error over T = 0.8 of chaotic flow (z0 in [5, 40] gave 1.1e-6 relative).
// Hand points: the classical (1, 1, 1; 10, 28, 8/3) start; the origin (a fixed point: every k is 0);
// a start on the z-axis (x = y = 0 stays invariant, z decays as exp(-beta t)).
// Instantiations: the default N = 32 (T = 0.8) and the smallest, N = 1 (one iteration of the loop).

namespace {
aad::verify::spec<6> make_spec(const char* name) {
    aad::verify::spec<6> s{name, {{-10, 10}, {-10, 10}, {10, 30}, {8, 12}, {20, 35}, {2, 3.5}}, {}, {}};
    s.v1_points = {{1, 1, 1, 10, 28, 8.0 / 3}, {0, 0, 0, 10, 28, 8.0 / 3}, {0, 0, 20, 10, 28, 8.0 / 3}};
    s.v23_points = s.v1_points;
    return s;
}
const auto spec32 = make_spec("lorenz_rk4<32>");
const auto spec1 = make_spec("lorenz_rk4<1>");

constexpr auto f32 = [](auto... a) { return lorenz_rk4<32>(a...); };
constexpr auto adj32 = [](auto&... a) { lorenz_rk4_adj<32>(a...); };
constexpr auto f1 = [](auto... a) { return lorenz_rk4<1>(a...); };
constexpr auto adj1 = [](auto&... a) { lorenz_rk4_adj<1>(a...); };
}  // namespace

TEST_CASE("V1 finite difference: lorenz_rk4") {
    ::aad::verify::v1(spec32, f32, adj32);
    ::aad::verify::v1(spec1, f1, adj1);
}
TEST_CASE("V2 dot-product: lorenz_rk4") {
    ::aad::verify::v2(spec32, f32, adj32);
    ::aad::verify::v2(spec1, f1, adj1);
}
TEST_CASE("V3 contract: lorenz_rk4") {
    ::aad::verify::v3(spec32, f32, adj32);
    ::aad::verify::v3(spec1, f1, adj1);
}
