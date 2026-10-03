// tests/adjoint/test_lorenz_rk4.cpp — V1/V2/V3 for lorenz_rk4 (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierB/lorenz_rk4.hpp"
#include "src/adjoint/lorenz_rk4_adj.hpp"

// lorenz_rk4<N>(x0, y0, z0, sigma, rho, beta): polynomial in all six arguments, no branches or kinks, so V1 points
// need no distance constraint. N is a template trip count, so each case wraps one instantiation.
// Case A, N = 32 (the documented default, T = 0.8): the chaotic regime around the classic sigma = 10, rho = 28,
// beta = 8/3, initial states of either sign. Extra points: the classic (1, 1, 1); the origin, a fixed point where
// x, y stay 0 exactly and only dz/dz0, dz/dbeta are nonzero; a state near the attractor's z peak; all-zero
// arguments (V2/V3 only: f = 0, gradient e_z0).
// Case B, N = 1: a single step, the smallest instantiation (one iteration of the loop).
// Case C, N = 32 with rho in [0.2, 0.9]: the subcritical regime, the state decays to the stable origin.

template <int N>
struct lorenz_rk4_case {
    static constexpr auto f = [](auto x0, auto y0, auto z0, auto sigma, auto rho, auto beta) {
        return lorenz_rk4<N>(x0, y0, z0, sigma, rho, beta);
    };
    static constexpr auto adj = [](auto&... a) { lorenz_rk4_adj<N>(a...); };
};

using case_a = lorenz_rk4_case<32>;
using case_b = lorenz_rk4_case<1>;
using case_c = lorenz_rk4_case<32>;

static const aad::verify::spec<6> spec_a{
    "lorenz_rk4 N32 chaotic",
    {{-10.0, 10.0}, {-10.0, 10.0}, {5.0, 35.0}, {8.0, 12.0}, {20.0, 32.0}, {2.0, 3.0}},
    {{1.0, 1.0, 1.0, 10.0, 28.0, 8.0 / 3.0},
     {0.0, 0.0, 0.0, 10.0, 28.0, 8.0 / 3.0},
     {-5.7, -8.4, 42.0, 10.0, 28.0, 8.0 / 3.0}},
    {{1.0, 1.0, 1.0, 10.0, 28.0, 8.0 / 3.0},
     {0.0, 0.0, 0.0, 10.0, 28.0, 8.0 / 3.0},
     {-5.7, -8.4, 42.0, 10.0, 28.0, 8.0 / 3.0},
     {0.0, 0.0, 0.0, 0.0, 0.0, 0.0}},
};
static const aad::verify::spec<6> spec_b{
    "lorenz_rk4 N1",
    {{-10.0, 10.0}, {-10.0, 10.0}, {5.0, 35.0}, {8.0, 12.0}, {20.0, 32.0}, {2.0, 3.0}},
    {{1.0, 1.0, 1.0, 10.0, 28.0, 8.0 / 3.0}, {0.0, 0.0, 0.0, 10.0, 28.0, 8.0 / 3.0}},
    {{1.0, 1.0, 1.0, 10.0, 28.0, 8.0 / 3.0}, {0.0, 0.0, 0.0, 0.0, 0.0, 0.0}},
};
static const aad::verify::spec<6> spec_c{
    "lorenz_rk4 N32 subcritical",
    {{-5.0, 5.0}, {-5.0, 5.0}, {-5.0, 5.0}, {8.0, 12.0}, {0.2, 0.9}, {2.0, 3.0}},
    {{2.0, -3.0, 4.0, 10.0, 0.5, 8.0 / 3.0}},
    {{2.0, -3.0, 4.0, 10.0, 0.5, 8.0 / 3.0}},
};

TEST_CASE("V1 finite difference: lorenz_rk4") {
    ::aad::verify::v1(spec_a, case_a::f, case_a::adj);
    ::aad::verify::v1(spec_b, case_b::f, case_b::adj);
    ::aad::verify::v1(spec_c, case_c::f, case_c::adj);
}
TEST_CASE("V2 dot-product: lorenz_rk4") {
    ::aad::verify::v2(spec_a, case_a::f, case_a::adj);
    ::aad::verify::v2(spec_b, case_b::f, case_b::adj);
    ::aad::verify::v2(spec_c, case_c::f, case_c::adj);
}
TEST_CASE("V3 contract: lorenz_rk4") {
    ::aad::verify::v3(spec_a, case_a::f, case_a::adj);
    ::aad::verify::v3(spec_b, case_b::f, case_b::adj);
    ::aad::verify::v3(spec_c, case_c::f, case_c::adj);
}
