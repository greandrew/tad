// tests/adjoint/test_lorenz_rk4.cpp — V1/V2/V3 for lorenz_rk4 (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierB/lorenz_rk4.hpp"
#include "src/adjoint/lorenz_rk4_adj.hpp"

// lorenz_rk4<N>(x0, y0, z0, sigma, rho, beta): polynomial in every argument, no branches, no kinks, no domain
// constraints. Random domains are the chaotic regime of the primal test: x0, y0 in [-15, 15], z0 in [5, 40],
// sigma in [8, 12], rho in [20, 35], beta in [2, 3.5]; N = 32 integrates to T = 0.8 (below two Lyapunov times).
// Hand points: the classic (1, 1, 1, 10, 28, 8/3); the fixed point at the origin (the state stays 0 but its
// derivatives with respect to x0, y0, z0 do not vanish); the x -> -x, y -> -y mirror pair of the primal test; a
// point on the z axis (x0 = y0 = 0: x, y stay 0, z decays, so d/dsigma = d/drho = 0); a point with large |x0|, |y0|.
// Cases: N = 32 (the default) and N = 1 (the smallest instantiation, one iteration of the loop).

constexpr double beta_c = 8.0 / 3.0;

template <int STEPS>
aad::verify::spec<6> lorenz_spec(const char* name) {
    aad::verify::spec<6> s{name, {{-15, 15}, {-15, 15}, {5, 40}, {8, 12}, {20, 35}, {2, 3.5}}, {}, {}};
    s.v1_points = {{1, 1, 1, 10, 28, beta_c},
                   {0, 0, 0, 10, 28, beta_c},
                   {5, -3, 20, 10, 28, beta_c},
                   {-5, 3, 20, 10, 28, beta_c},
                   {0, 0, 30, 10, 28, beta_c},
                   {-14, 14, 38, 11.5, 34, 3.2}};
    s.v23_points = s.v1_points;
    return s;
}

static const auto spec_32 = lorenz_spec<32>("lorenz_rk4 N32");
static const auto spec_1 = lorenz_spec<1>("lorenz_rk4 N1");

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
