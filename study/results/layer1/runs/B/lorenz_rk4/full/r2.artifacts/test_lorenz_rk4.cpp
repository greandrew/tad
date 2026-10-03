// tests/adjoint/test_lorenz_rk4.cpp — V1/V2/V3 for lorenz_rk4 (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierB/lorenz_rk4.hpp"
#include "src/adjoint/lorenz_rk4_adj.hpp"

// lorenz_rk4<N>(x0, y0, z0, sigma, rho, beta): scalar return z(N*dt), six differentiated pure inputs.
// N is a template trip count that the macro cannot deduce, so the lambdas below fix it; two
// configurations: N = 32 (the documented default, T = 0.8) and N = 1 (a single step, loop boundary).
// Polynomial in all six inputs: no branches, no kinks, no domain constraints. Domain: the chaotic regime
// the forward documents, parameters around the classical (10, 28, 8/3) with rho above the chaos onset
// (~24.7): sigma in [9, 11], rho in [25, 32], beta in [2.2, 3.2]; initial state in the attractor's box
// x0 in [-15, 15], y0 in [-20, 20], z0 in [5, 45]. dt = 0.025 keeps RK4 well inside its stability region.
// V1 note: over T = 0.8 the central difference has an O(h^2) truncation error that grows with the
// trajectory's sensitivity; a first domain with rho in [20, 35] drew a sub-critical point (rho = 21.8,
// x0 = 14) where it reached 3e-6 and was shown to fall 16x per h/4 (not an adjoint error; V2 1.6e-14).
// Hand-chosen points: the classical Lorenz start (1, 1, 1, 10, 28, 8/3); the equilibrium at the origin;
// a point on the attractor; a sub-critical rho = 0.5 (trajectory decays to the origin).
// There are no index parameters, so no aliasing case exists.

namespace {
const std::vector<std::array<double, 6>> hand_points{
    {1.0, 1.0, 1.0, 10.0, 28.0, 8.0 / 3.0},     // classical Lorenz start
    {0.0, 0.0, 0.0, 10.0, 28.0, 8.0 / 3.0},     // equilibrium at the origin
    {-8.0, 7.0, 27.0, 10.0, 28.0, 8.0 / 3.0},   // on the attractor
    {1.0, 1.0, 1.0, 10.0, 0.5, 8.0 / 3.0},      // sub-critical rho
};

const aad::verify::spec<6> spec_n32{
    "lorenz_rk4",
    {{-15.0, 15.0}, {-20.0, 20.0}, {5.0, 45.0}, {9.0, 11.0}, {25.0, 32.0}, {2.2, 3.2}},
    hand_points,   // V1 extra points (no kinks)
    hand_points,   // V2/V3 extra points
};

const aad::verify::spec<6> spec_n1{
    "lorenz_rk4_n1",
    {{-15.0, 15.0}, {-20.0, 20.0}, {5.0, 45.0}, {9.0, 11.0}, {25.0, 32.0}, {2.2, 3.2}},
    hand_points,
    hand_points,
};

constexpr auto f_n32   = [](auto... x) { return lorenz_rk4<32>(x...); };
constexpr auto adj_n32 = [](auto&... a) { lorenz_rk4_adj<32>(a...); };
constexpr auto f_n1    = [](auto... x) { return lorenz_rk4<1>(x...); };
constexpr auto adj_n1  = [](auto&... a) { lorenz_rk4_adj<1>(a...); };
}  // namespace

TEST_CASE("V1 finite difference: lorenz_rk4 (N=32)") { ::aad::verify::v1(spec_n32, f_n32, adj_n32); }
TEST_CASE("V2 dot-product: lorenz_rk4 (N=32)") { ::aad::verify::v2(spec_n32, f_n32, adj_n32); }
TEST_CASE("V3 contract: lorenz_rk4 (N=32)") { ::aad::verify::v3(spec_n32, f_n32, adj_n32); }
TEST_CASE("V1 finite difference: lorenz_rk4 (N=1)") { ::aad::verify::v1(spec_n1, f_n1, adj_n1); }
TEST_CASE("V2 dot-product: lorenz_rk4 (N=1)") { ::aad::verify::v2(spec_n1, f_n1, adj_n1); }
TEST_CASE("V3 contract: lorenz_rk4 (N=1)") { ::aad::verify::v3(spec_n1, f_n1, adj_n1); }
