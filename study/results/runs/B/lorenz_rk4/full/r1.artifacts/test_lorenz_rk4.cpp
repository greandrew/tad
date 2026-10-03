// tests/adjoint/test_lorenz_rk4.cpp — V1/V2/V3 for lorenz_rk4 (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierB/lorenz_rk4.hpp"
#include "src/adjoint/lorenz_rk4_adj.hpp"

// lorenz_rk4<N>(x0, y0, z0, sigma, rho, beta): six differentiated scalars, arithmetic only, no branches, no kinks.
// Domain: initial states on and around the attractor, parameters around the classical (10, 28, 8/3); the RK4 step
// dt = 0.025 is well inside the stability region there. Cases: N = 32 (T = 0.8, the documented default), N = 4 and
// N = 1 (one iteration of the loop).
// Hand points: the classical start (1, 1, 1) at the classical parameters; the fixed point C+ = (sqrt(beta (rho - 1)),
// sqrt(beta (rho - 1)), rho - 1) = (6 sqrt 2, 6 sqrt 2, 27) at (10, 28, 8/3) up to rounding of 8/3; the origin (an
// exact fixed point, y = 0, derivatives w.r.t. the parameters vanish).

template <int N>
struct lorenz_case {
    static constexpr auto f = [](auto x0, auto y0, auto z0, auto sigma, auto rho, auto beta) {
        return lorenz_rk4<N>(x0, y0, z0, sigma, rho, beta);
    };
    static constexpr auto adj = [](auto& x0, auto& y0, auto& z0, auto& sigma, auto& rho, auto& beta, auto& y) {
        lorenz_rk4_adj<N>(x0, y0, z0, sigma, rho, beta, y);
    };
    static aad::verify::spec<6> make_spec(const char* name) {
        aad::verify::spec<6> s{name, {{-10, 10}, {-10, 10}, {10, 35}, {8, 12}, {20, 32}, {2, 3.5}}, {}, {}};
        const double b = 8.0 / 3.0;
        const double c = 8.48528137423857;   // sqrt(8/3 * 27) = 6 sqrt 2
        s.v1_points = {{1, 1, 1, 10, 28, b}, {c, c, 27, 10, 28, b}, {0, 0, 0, 10, 28, b}};
        s.v23_points = {{1, 1, 1, 10, 28, b}, {c, c, 27, 10, 28, b}, {0, 0, 0, 10, 28, b}};
        return s;
    }
};

using case_32 = lorenz_case<32>;
using case_4 = lorenz_case<4>;
using case_1 = lorenz_case<1>;
static const auto spec_32 = case_32::make_spec("lorenz_rk4 N32");
static const auto spec_4 = case_4::make_spec("lorenz_rk4 N4");
static const auto spec_1 = case_1::make_spec("lorenz_rk4 N1");

TEST_CASE("V1 finite difference: lorenz_rk4") {
    ::aad::verify::v1(spec_32, case_32::f, case_32::adj);
    ::aad::verify::v1(spec_4, case_4::f, case_4::adj);
    ::aad::verify::v1(spec_1, case_1::f, case_1::adj);
}
TEST_CASE("V2 dot-product: lorenz_rk4") {
    ::aad::verify::v2(spec_32, case_32::f, case_32::adj);
    ::aad::verify::v2(spec_4, case_4::f, case_4::adj);
    ::aad::verify::v2(spec_1, case_1::f, case_1::adj);
}
TEST_CASE("V3 contract: lorenz_rk4") {
    ::aad::verify::v3(spec_32, case_32::f, case_32::adj);
    ::aad::verify::v3(spec_4, case_4::f, case_4::adj);
    ::aad::verify::v3(spec_1, case_1::f, case_1::adj);
}
