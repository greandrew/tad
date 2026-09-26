// tests/adjoint/test_mode8_loglik.cpp — V1/V2/V3 for mode8_loglik (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierC/mode8_loglik.hpp"
#include "src/adjoint/mode8_loglik_adj.hpp"

// mode8_loglik(M, R, M_obs, sigma_M, R_obs, sigma_R) = -0.5 [((M - M_obs)/sigma_M)^2 + ((R - R_obs)/sigma_R)^2].
// The differentiated arguments are M and R (arity 2); the observations and uncertainties are data (R7),
// so they are not driver arguments: each case fixes them in the wrapper lambdas below. The function is a
// quadratic in (M, R) everywhere: no branch, no kink. pow(u, 2) with a constant exponent is defined for
// u < 0 (partial 2u), so both signs of M - M_obs and R - R_obs are in the domain.
// Domain M in [0.1, 10] Earth masses, R in [0.3, 3] Earth radii (MAGRATHEA's rocky / water planets).
// Cases: an Earth-like observation with a tight radius error (large chi2 curvature, sigma_R = 0.02) and
// a sub-Neptune with a loose mass error. Hand-chosen points: exactly at the observation (gradient 0),
// and each residual zero separately; they go in both the V1 and V2/V3 lists.

namespace {

struct obs_case {
    const char* name;
    double M_obs, sigma_M, R_obs, sigma_R;
};

auto forward_at(const obs_case& c) {
    return [c](auto M, auto R) {
        using S = decltype(M);
        return mode8_loglik(M, R, S(c.M_obs), S(c.sigma_M), S(c.R_obs), S(c.sigma_R));
    };
}

auto adjoint_at(const obs_case& c) {
    return [c](auto& M, auto& R, auto& y) { mode8_loglik_adj(M, R, c.M_obs, c.sigma_M, c.R_obs, c.sigma_R, y); };
}

aad::verify::spec<2> make_spec(const obs_case& c) {
    aad::verify::spec<2> s{c.name, {{0.1, 10.0}, {0.3, 3.0}}, {}, {}};
    s.v1_points = {{c.M_obs, c.R_obs}, {c.M_obs, 0.5}, {7.5, c.R_obs}};
    s.v23_points = {{c.M_obs, c.R_obs}, {c.M_obs, 0.5}, {7.5, c.R_obs}};
    return s;
}

const obs_case cases[] = {
    {"mode8_loglik earth", 1.0, 0.1, 1.0, 0.02},
    {"mode8_loglik sub-neptune", 5.0, 0.8, 2.2, 0.1},
};

}  // namespace

TEST_CASE("V1 finite difference: mode8_loglik") {
    for (const auto& c : cases) ::aad::verify::v1(make_spec(c), forward_at(c), adjoint_at(c));
}
TEST_CASE("V2 dot-product: mode8_loglik") {
    for (const auto& c : cases) ::aad::verify::v2(make_spec(c), forward_at(c), adjoint_at(c));
}
TEST_CASE("V3 contract: mode8_loglik") {
    for (const auto& c : cases) ::aad::verify::v3(make_spec(c), forward_at(c), adjoint_at(c));
}
