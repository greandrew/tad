// tests/adjoint/test_lorenz_rk4.cpp — V1/V2/V3 for lorenz_rk4 (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierB/lorenz_rk4.hpp"
#include "src/adjoint/lorenz_rk4_adj.hpp"

// lorenz_rk4<N>(x0, y0, z0, sigma, rho, beta): N RK4 steps (dt = 0.025) of the Lorenz-63 system, returns z.
// Scalar return, six differentiated scalar inputs. The trip count N is a template parameter, so AAD_VERIFY_ADJOINT
// (which pastes NAME##_adj) cannot name lorenz_rk4<N>; the lambdas below call both for a fixed N instead.
// Two configurations: N = 32 (the default, T = 0.8, below two Lyapunov times) and N = 1 (a single step).
// Polynomial in all inputs: no branches, no kinks, no domain constraints. The domain is the chaotic regime around
// the classical parameters (sigma 10, rho 28, beta 8/3); dt * (sigma + 1) <= 0.33 keeps RK4 well inside stability.
// Hand-chosen points: the classical start (1, 1, 1), the origin (a fixed point), the nontrivial fixed point
// C+ = (sqrt(beta (rho - 1)), sqrt(beta (rho - 1)), rho - 1) for the classical parameters, and a
// non-chaotic rho < 1 case (outside the random domain; the FD step still uses the declared domain magnitude).

namespace {
template <int N>
auto forward_n() {
    return [](auto... x) { return lorenz_rk4<N>(x...); };
}
template <int N>
auto adjoint_n() {
    return [](auto&... a) { lorenz_rk4_adj<N>(a...); };
}

const std::vector<std::array<double, 6>> hand_points{
    {1.0, 1.0, 1.0, 10.0, 28.0, 8.0 / 3.0},                                           // classical start
    {0.0, 0.0, 0.0, 10.0, 28.0, 8.0 / 3.0},                                           // origin fixed point
    {8.48528137423857, 8.48528137423857, 27.0, 10.0, 28.0, 8.0 / 3.0},               // C+ fixed point
    {-2.0, 3.0, 5.0, 10.0, 0.5, 8.0 / 3.0},                                           // rho < 1, decays to origin
};

const aad::verify::spec<6> spec_n32{
    "lorenz_rk4",
    {{-5.0, 5.0}, {-5.0, 5.0}, {10.0, 30.0}, {8.0, 12.0}, {20.0, 32.0}, {2.0, 3.5}},
    hand_points,   // V1 extra points (no kinks, so no distance constraint)
    hand_points,   // V2/V3 extra points
};

const aad::verify::spec<6> spec_n1{
    "lorenz_rk4_n1",
    {{-5.0, 5.0}, {-5.0, 5.0}, {10.0, 30.0}, {8.0, 12.0}, {20.0, 32.0}, {2.0, 3.5}},
    hand_points,
    hand_points,
};
}  // namespace

TEST_CASE("V1 finite difference: lorenz_rk4 (N=32)") {
    ::aad::verify::v1(spec_n32, forward_n<32>(), adjoint_n<32>());
}
TEST_CASE("V2 dot-product: lorenz_rk4 (N=32)") {
    ::aad::verify::v2(spec_n32, forward_n<32>(), adjoint_n<32>());
}
TEST_CASE("V3 contract: lorenz_rk4 (N=32)") {
    ::aad::verify::v3(spec_n32, forward_n<32>(), adjoint_n<32>());
}
TEST_CASE("V1 finite difference: lorenz_rk4 (N=1)") {
    ::aad::verify::v1(spec_n1, forward_n<1>(), adjoint_n<1>());
}
TEST_CASE("V2 dot-product: lorenz_rk4 (N=1)") {
    ::aad::verify::v2(spec_n1, forward_n<1>(), adjoint_n<1>());
}
TEST_CASE("V3 contract: lorenz_rk4 (N=1)") {
    ::aad::verify::v3(spec_n1, forward_n<1>(), adjoint_n<1>());
}
