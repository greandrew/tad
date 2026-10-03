// tests/adjoint/test_lorenz_rk4.cpp — V1/V2/V3 for lorenz_rk4 (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierB/lorenz_rk4.hpp"
#include "src/adjoint/lorenz_rk4_adj.hpp"

// lorenz_rk4<N>(x0, y0, z0, sigma, rho, beta): N RK4 steps (dt = 0.025) of the Lorenz-63 system, returning
// the final z. Polynomial in all six inputs: no branches, no kinks, no domain constraints. The trip count
// N is a template parameter, so the macro cannot name the function; the lambdas below fix N. N = 32
// (T = 0.8, the documented default) is the main case; N = 1 is the shortest loop.
// Domain: initial state in the core of the attractor, x0 in [-10, 10], y0 in [-10, 10], z0 in [10, 30];
// parameters around the classical chaotic regime, sigma in [8, 12], rho in [20, 32], beta in [2, 3]. RK4
// with dt = 0.025 is well inside its stability region there. A wider initial box (x0 in [-15, 15], y0 in
// [-20, 20], z0 in [5, 40]) drew a point, (-11.2379, 10.3073, 7.2327, 9.69044, 21.1727, 2.83847), whose
// trajectory swings hard (|dz/dx0| ~ 200): at the harness step the central difference there is off by
// up to 3.5e-6 relative, converging to the adjoint as O(h^2) when h is halved (2.2e-6, 5.4e-7, 1.3e-7,
// 3.4e-8 on x0), i.e. FD truncation, not an adjoint error. That point is kept in the V2/V3 list only.
// Hand-chosen points (V1 and V2/V3): the textbook start (1, 1, 1) at (10, 28, 8/3); the origin, a fixed
// point where z stays zero; the fixed point C+ = (sqrt(beta (rho - 1)), sqrt(beta (rho - 1)), rho - 1).

namespace {

template <int N>
auto forward_n() {
    return [](auto x0, auto y0, auto z0, auto sigma, auto rho, auto beta) {
        return lorenz_rk4<N>(x0, y0, z0, sigma, rho, beta);
    };
}

template <int N>
auto adjoint_n() {
    return [](auto&... a) { lorenz_rk4_adj<N>(a...); };
}

aad::verify::spec<6> make_spec(const char* name) {
    const double cp = 8.48528137423857;   // sqrt(8/3 * 27)
    return aad::verify::spec<6>{
        name,
        {{-10.0, 10.0}, {-10.0, 10.0}, {10.0, 30.0}, {8.0, 12.0}, {20.0, 32.0}, {2.0, 3.0}},
        {   // V1 extra points (no kinks, so no distance constraint applies)
            {1.0, 1.0, 1.0, 10.0, 28.0, 8.0 / 3.0},
            {0.0, 0.0, 0.0, 10.0, 28.0, 8.0 / 3.0},
            {cp, cp, 27.0, 10.0, 28.0, 8.0 / 3.0},
        },
        {   // V2/V3 extra points
            {1.0, 1.0, 1.0, 10.0, 28.0, 8.0 / 3.0},
            {0.0, 0.0, 0.0, 10.0, 28.0, 8.0 / 3.0},
            {cp, cp, 27.0, 10.0, 28.0, 8.0 / 3.0},
            {-11.2379, 10.3073, 7.2327, 9.69044, 21.1727, 2.83847},   // hard swing, FD-unresolved (see above)
        },
    };
}

}  // namespace

TEST_CASE("V1 finite difference: lorenz_rk4") {
    ::aad::verify::v1(make_spec("lorenz_rk4 N=32"), forward_n<32>(), adjoint_n<32>());
    ::aad::verify::v1(make_spec("lorenz_rk4 N=1"), forward_n<1>(), adjoint_n<1>());
}
TEST_CASE("V2 dot-product: lorenz_rk4") {
    ::aad::verify::v2(make_spec("lorenz_rk4 N=32"), forward_n<32>(), adjoint_n<32>());
    ::aad::verify::v2(make_spec("lorenz_rk4 N=1"), forward_n<1>(), adjoint_n<1>());
}
TEST_CASE("V3 contract: lorenz_rk4") {
    ::aad::verify::v3(make_spec("lorenz_rk4 N=32"), forward_n<32>(), adjoint_n<32>());
    ::aad::verify::v3(make_spec("lorenz_rk4 N=1"), forward_n<1>(), adjoint_n<1>());
}
