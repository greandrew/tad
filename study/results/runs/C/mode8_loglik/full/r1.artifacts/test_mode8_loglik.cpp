// tests/adjoint/test_mode8_loglik.cpp — V1/V2/V3 for mode8_loglik (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierC/mode8_loglik.hpp"
#include "src/adjoint/mode8_loglik_adj.hpp"

// mode8_loglik(M, R, M_obs, sigma_M, R_obs, sigma_R) = -0.5 [((M - M_obs)/sigma_M)^2 + ((R - R_obs)/sigma_R)^2].
// M, R differentiated; the observations and uncertainties are data (R7), fixed per spec (sigma > 0).
// pow(u, 2) is smooth for every real u (no branch, no library kink), so the domain is unconstrained; each spec
// covers both signs of both residuals. Hand-chosen points: the maximum (M = M_obs, R = R_obs, residuals zero),
// the domain corners, and mixed-sign residuals.
namespace {

struct obs { double M_obs, sigma_M, R_obs, sigma_R; };

constexpr obs earth{1.0, 0.1, 1.0, 0.02};         // Earth-like planet, tight constraints
constexpr obs subnep{8.0, 1.5, 2.6, 0.15};        // sub-Neptune, loose constraints

const aad::verify::spec<2> spec_earth{
    "mode8_loglik Earth-like observation",
    {{0.5, 1.5}, {0.9, 1.1}},
    {{1.0, 1.0}, {0.5, 0.9}, {1.5, 1.1}, {0.7, 1.05}},
    {{1.0, 1.0}, {0.5, 0.9}, {1.5, 1.1}, {0.7, 1.05}},
};

const aad::verify::spec<2> spec_subnep{
    "mode8_loglik sub-Neptune observation",
    {{2.0, 20.0}, {1.5, 4.0}},
    {{8.0, 2.6}, {2.0, 1.5}, {20.0, 4.0}, {12.0, 1.8}},
    {{8.0, 2.6}, {2.0, 1.5}, {20.0, 4.0}, {12.0, 1.8}},
};

auto forward(obs o) {
    return [o](auto M, auto R) {
        using S = decltype(M);
        return mode8_loglik(M, R, S(o.M_obs), S(o.sigma_M), S(o.R_obs), S(o.sigma_R));
    };
}
auto adjoint(obs o) {
    return [o](aad::ad<double>& M, aad::ad<double>& R, aad::ad<double>& y) {
        mode8_loglik_adj(M, R, o.M_obs, o.sigma_M, o.R_obs, o.sigma_R, y);
    };
}

}  // namespace

TEST_CASE("V1 finite difference: mode8_loglik") {
    ::aad::verify::v1(spec_earth, forward(earth), adjoint(earth));
    ::aad::verify::v1(spec_subnep, forward(subnep), adjoint(subnep));
}
TEST_CASE("V2 dot-product: mode8_loglik") {
    ::aad::verify::v2(spec_earth, forward(earth), adjoint(earth));
    ::aad::verify::v2(spec_subnep, forward(subnep), adjoint(subnep));
}
TEST_CASE("V3 contract: mode8_loglik") {
    ::aad::verify::v3(spec_earth, forward(earth), adjoint(earth));
    ::aad::verify::v3(spec_subnep, forward(subnep), adjoint(subnep));
}
