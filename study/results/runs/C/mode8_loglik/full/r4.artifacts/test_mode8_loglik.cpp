// tests/adjoint/test_mode8_loglik.cpp — V1/V2/V3 for mode8_loglik (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierC/mode8_loglik.hpp"
#include "src/adjoint/mode8_loglik_adj.hpp"

// mode8_loglik(M, R, M_obs, sigma_M, R_obs, sigma_R): M, R differentiated; the observations and their uncertainties
// are data (R7), so they are not driver arguments: each case fixes them in the wrapper lambdas below.
// The function is a quadratic in (M, R) with no branch or kink (pow(u, 2) is smooth at u = 0).
// Cases: an Earth-like observation with a loose mass constraint, and a tight TRAPPIST-1e-like observation.
// Domains are physical masses/radii around each observation (M > 0, R > 0). Hand-chosen points: the observation
// itself (M = M_obs, R = R_obs: maximum, zero gradient, pow base exactly 0) and the domain corners.
namespace {

struct obs {
    double M_obs, sigma_M, R_obs, sigma_R;
};

constexpr obs earth{1.0, 0.1, 1.0, 0.02};
constexpr obs trappist1e{0.692, 0.022, 0.920, 0.013};

const aad::verify::spec<2> spec_earth{
    "mode8_loglik Earth-like",
    {{0.5, 2.0}, {0.8, 1.3}},
    {{1.0, 1.0}, {0.5, 0.8}, {2.0, 1.3}, {1.0, 1.05}},
    {{1.0, 1.0}, {0.5, 0.8}, {2.0, 1.3}},
};

const aad::verify::spec<2> spec_trappist1e{
    "mode8_loglik TRAPPIST-1e-like",
    {{0.5, 0.9}, {0.85, 1.0}},
    {{0.692, 0.920}, {0.5, 0.85}, {0.9, 1.0}, {0.7, 0.93}},
    {{0.692, 0.920}, {0.5, 0.85}, {0.9, 1.0}},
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
    ::aad::verify::v1(spec_trappist1e, forward(trappist1e), adjoint(trappist1e));
}
TEST_CASE("V2 dot-product: mode8_loglik") {
    ::aad::verify::v2(spec_earth, forward(earth), adjoint(earth));
    ::aad::verify::v2(spec_trappist1e, forward(trappist1e), adjoint(trappist1e));
}
TEST_CASE("V3 contract: mode8_loglik") {
    ::aad::verify::v3(spec_earth, forward(earth), adjoint(earth));
    ::aad::verify::v3(spec_trappist1e, forward(trappist1e), adjoint(trappist1e));
}
