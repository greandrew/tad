// tests/adjoint/test_lorenz_rk4.cpp — V1/V2/V3 for lorenz_rk4 (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierB/lorenz_rk4.hpp"
#include "src/adjoint/lorenz_rk4_adj.hpp"

#include <array>

// lorenz_rk4<N>(x0, y0, z0, sigma, rho, beta): arithmetic only, no branch and a fixed trip count, so there is no
// kink anywhere; the only constraint on the domain is RK4 stability at dt = 0.025 (|dt * lambda| well inside the
// stability region), which holds for the parameter ranges below.
// Random domain: initial state around the attractor, parameters around the classical (10, 28, 8/3).
// Hand-chosen points (V1 and V2/V3): the classical case from (1, 1, 1); the origin, a fixed point for every
// parameter set; the non-chaotic regime rho = 0.5 (decay to the origin); the equilibrium C+ = (sqrt(beta (rho - 1)),
// sqrt(beta (rho - 1)), rho - 1) of the classical parameters.
// Cases: N = 32 (the documented default, T = 0.8), N = 8, and N = 1 (one iteration of the loop).
// The macro AAD_VERIFY_ADJOINT cannot take a template argument, so the drivers are called directly.

template <int N>
struct lorenz_rk4_case {
    static constexpr auto f = [](auto... a) { return lorenz_rk4<N>(a...); };
    static constexpr auto adj = [](auto&... a) { lorenz_rk4_adj<N>(a...); };

    static aad::verify::spec<6> make_spec(const char* name) {
        aad::verify::spec<6> s{name, {{-10.0, 10.0}, {-10.0, 10.0}, {5.0, 35.0}, {8.0, 12.0}, {20.0, 32.0}, {2.0, 3.5}},
                               {}, {}};
        const double cp = 8.48528137423857;   // sqrt(8/3 * 27)
        const std::array<std::array<double, 6>, 4> hand{{
            {1.0, 1.0, 1.0, 10.0, 28.0, 8.0 / 3.0},     // classical
            {0.0, 0.0, 0.0, 10.0, 28.0, 8.0 / 3.0},     // origin (fixed point)
            {1.0, 2.0, 3.0, 10.0, 0.5, 8.0 / 3.0},      // rho < 1, non-chaotic
            {cp, cp, 27.0, 10.0, 28.0, 8.0 / 3.0},      // equilibrium C+
        }};
        for (const auto& p : hand) {
            s.v1_points.push_back(p);
            s.v23_points.push_back(p);
        }
        return s;
    }
};

using case_32 = lorenz_rk4_case<32>;
using case_8 = lorenz_rk4_case<8>;
using case_1 = lorenz_rk4_case<1>;
static const auto spec_32 = case_32::make_spec("lorenz_rk4 N32");
static const auto spec_8 = case_8::make_spec("lorenz_rk4 N8");
static const auto spec_1 = case_1::make_spec("lorenz_rk4 N1");

TEST_CASE("V1 finite difference: lorenz_rk4") {
    ::aad::verify::v1(spec_32, case_32::f, case_32::adj);
    ::aad::verify::v1(spec_8, case_8::f, case_8::adj);
    ::aad::verify::v1(spec_1, case_1::f, case_1::adj);
}
TEST_CASE("V2 dot-product: lorenz_rk4") {
    ::aad::verify::v2(spec_32, case_32::f, case_32::adj);
    ::aad::verify::v2(spec_8, case_8::f, case_8::adj);
    ::aad::verify::v2(spec_1, case_1::f, case_1::adj);
}
TEST_CASE("V3 contract: lorenz_rk4") {
    ::aad::verify::v3(spec_32, case_32::f, case_32::adj);
    ::aad::verify::v3(spec_8, case_8::f, case_8::adj);
    ::aad::verify::v3(spec_1, case_1::f, case_1::adj);
}
