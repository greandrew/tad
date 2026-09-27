// tests/adjoint/test_mode8_loglik.cpp — V1/V2/V3 for mode8_loglik (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierC/mode8_loglik.hpp"
#include "src/adjoint/mode8_loglik_adj.hpp"

// mode8_loglik(M, R, M_obs, sigma_M, R_obs, sigma_R) = -0.5 [((M - M_obs)/sigma_M)^2 + ((R - R_obs)/sigma_R)^2].
// The differentiated arguments are M and R; the observations and their uncertainties are data (R7), so
// they are not driver arguments: each case fixes them in the wrapper lambdas below. The function is a
// quadratic in (M, R): no branches or kinks. pow(u, 2) with u <= 0 is fine (constant exponent, no log).
// Domain: M in [0.1, 20] Earth masses, R in [0.3, 4] Earth radii (MAGRATHEA's planet range).
// Hand-chosen points: M = M_obs, R = R_obs (base of both pows 0, gradient 0); residuals of both signs.

namespace {

struct obs {
    const char* name;
    double M_obs, sigma_M, R_obs, sigma_R;
};

auto forward_at(obs c) {
    return [c](auto M, auto R) {
        using S = decltype(M);
        return mode8_loglik(M, R, S(c.M_obs), S(c.sigma_M), S(c.R_obs), S(c.sigma_R));
    };
}

auto adjoint_at(obs c) {
    return [c](aad::ad<double>& M, aad::ad<double>& R, aad::ad<double>& y) {
        mode8_loglik_adj(M, R, c.M_obs, c.sigma_M, c.R_obs, c.sigma_R, y);
    };
}

aad::verify::spec<2> make_spec(const obs& c) {
    aad::verify::spec<2> s{c.name, {{0.1, 20.0}, {0.3, 4.0}}, {}, {}};
    const std::vector<std::array<double, 2>> pts = {
        {c.M_obs, c.R_obs},                               // zero residuals, zero gradient
        {c.M_obs - 0.05, c.R_obs + 0.3},                  // M below, R above the observation
        {c.M_obs + 3.0, c.R_obs - 0.2},                   // M above, R below
    };
    s.v1_points = pts;
    s.v23_points = pts;
    return s;
}

constexpr obs cases[] = {
    {"mode8_loglik earth", 1.0, 0.1, 1.0, 0.02},
    {"mode8_loglik super-earth", 5.0, 0.5, 1.6, 0.1},
    {"mode8_loglik mini-neptune", 8.2, 1.3, 2.4, 0.15},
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
