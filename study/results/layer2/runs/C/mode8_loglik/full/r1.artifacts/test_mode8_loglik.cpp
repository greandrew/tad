// tests/adjoint/test_mode8_loglik.cpp — V1/V2/V3 for mode8_loglik (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierC/mode8_loglik.hpp"
#include "src/adjoint/mode8_loglik_adj.hpp"

// mode8_loglik(M, R, M_obs, sigma_M, R_obs, sigma_R) = -0.5 [((M - M_obs)/sigma_M)^2 + ((R - R_obs)/sigma_R)^2].
// Differentiated arguments: M, R (the driver's two arguments). M_obs, sigma_M, R_obs, sigma_R are R7
// constants, fixed per configuration inside the lambdas below (sigma > 0). Smooth everywhere: no
// branches, no kinks; pow(u, 2) with negative u is fine (partial 2 * pow(u, 1), no log).
// Two configurations: a super-Earth-like observation (M_obs = 5, sigma_M = 0.5, R_obs = 1.6,
// sigma_R = 0.1) and a tight Earth-like one (M_obs = 1, sigma_M = 0.05, R_obs = 1, sigma_R = 0.02),
// which gives large values and gradients. Domain M in [0.5, 10], R in [0.8, 2.5] puts the residuals of
// both signs in the random points. Hand-chosen points: the observation itself (value and gradient 0),
// residuals of opposite signs in M and R, and the domain corners.

namespace {
struct obs { double M_obs, sigma_M, R_obs, sigma_R; };

constexpr obs cfg_a{5.0, 0.5, 1.6, 0.1};
constexpr obs cfg_b{1.0, 0.05, 1.0, 0.02};

auto forward_at(obs o) {
    return [o](auto M, auto R) {
        using S = decltype(M);
        return mode8_loglik(M, R, S(o.M_obs), S(o.sigma_M), S(o.R_obs), S(o.sigma_R));
    };
}

auto adjoint_at(obs o) {
    return [o](aad::ad<double>& M, aad::ad<double>& R, aad::ad<double>& out) {
        mode8_loglik_adj(M, R, o.M_obs, o.sigma_M, o.R_obs, o.sigma_R, out);
    };
}

const aad::verify::spec<2> spec_a{
    "mode8_loglik",
    {{0.5, 10.0}, {0.8, 2.5}},
    {{5.0, 1.6}, {3.2, 2.1}, {7.5, 1.1}, {0.5, 0.8}, {10.0, 2.5}},   // V1 extra points (no kinks)
    {{5.0, 1.6}, {3.2, 2.1}, {7.5, 1.1}, {0.5, 0.8}, {10.0, 2.5}},   // V2/V3 extra points
};

const aad::verify::spec<2> spec_b{
    "mode8_loglik_tight",
    {{0.5, 10.0}, {0.8, 2.5}},
    {{1.0, 1.0}, {0.9, 1.05}, {1.2, 0.97}, {0.5, 0.8}, {10.0, 2.5}},
    {{1.0, 1.0}, {0.9, 1.05}, {1.2, 0.97}, {0.5, 0.8}, {10.0, 2.5}},
};
}  // namespace

TEST_CASE("V1 finite difference: mode8_loglik (M_obs=5, sigma_M=0.5, R_obs=1.6, sigma_R=0.1)") {
    ::aad::verify::v1(spec_a, forward_at(cfg_a), adjoint_at(cfg_a));
}
TEST_CASE("V2 dot-product: mode8_loglik (M_obs=5, sigma_M=0.5, R_obs=1.6, sigma_R=0.1)") {
    ::aad::verify::v2(spec_a, forward_at(cfg_a), adjoint_at(cfg_a));
}
TEST_CASE("V3 contract: mode8_loglik (M_obs=5, sigma_M=0.5, R_obs=1.6, sigma_R=0.1)") {
    ::aad::verify::v3(spec_a, forward_at(cfg_a), adjoint_at(cfg_a));
}
TEST_CASE("V1 finite difference: mode8_loglik (M_obs=1, sigma_M=0.05, R_obs=1, sigma_R=0.02)") {
    ::aad::verify::v1(spec_b, forward_at(cfg_b), adjoint_at(cfg_b));
}
TEST_CASE("V2 dot-product: mode8_loglik (M_obs=1, sigma_M=0.05, R_obs=1, sigma_R=0.02)") {
    ::aad::verify::v2(spec_b, forward_at(cfg_b), adjoint_at(cfg_b));
}
TEST_CASE("V3 contract: mode8_loglik (M_obs=1, sigma_M=0.05, R_obs=1, sigma_R=0.02)") {
    ::aad::verify::v3(spec_b, forward_at(cfg_b), adjoint_at(cfg_b));
}
