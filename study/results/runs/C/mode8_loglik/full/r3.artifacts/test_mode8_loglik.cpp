// tests/adjoint/test_mode8_loglik.cpp — V1/V2/V3 for mode8_loglik (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierC/mode8_loglik.hpp"
#include "src/adjoint/mode8_loglik_adj.hpp"

// mode8_loglik(M, R, M_obs, sigma_M, R_obs, sigma_R) = -0.5 [((M - M_obs)/sigma_M)^2 + ((R - R_obs)/sigma_R)^2].
// Driver arguments are (M, R); the observations and uncertainties are R7 constants fixed per case in the wrapper
// lambdas (sigma > 0). The function is a smooth quadratic: no branch, no kink (pow(u, 2) is regular at u = 0 and
// for u < 0). Cases: an Earth-like observation, a super-Earth with loose uncertainties, and a tight TRAPPIST-1e-like
// observation. Hand-chosen points (V1 and V2/V3 alike): M == M_obs and/or R == R_obs exactly (zero residual, zero
// gradient component), points on either side of the observation, and ~4-5 sigma tails.

namespace {

struct obs_case {
    const char* name;
    double M_obs, sigma_M, R_obs, sigma_R;
    aad::verify::range dM, dR;
};

auto forward_at(const obs_case& c) {
    return [c](auto M, auto R) {
        using S = decltype(M);
        return mode8_loglik(M, R, S(c.M_obs), S(c.sigma_M), S(c.R_obs), S(c.sigma_R));
    };
}

auto adjoint_at(const obs_case& c) {
    return [c](aad::ad<double>& M, aad::ad<double>& R, aad::ad<double>& y) {
        mode8_loglik_adj(M, R, c.M_obs, c.sigma_M, c.R_obs, c.sigma_R, y);
    };
}

aad::verify::spec<2> make_spec(const obs_case& c) {
    const std::vector<std::array<double, 2>> hand = {
        {c.M_obs, c.R_obs},                                         // both residuals zero
        {c.M_obs, c.R_obs + 2.0 * c.sigma_R},                       // mass residual zero
        {c.M_obs - 1.5 * c.sigma_M, c.R_obs},                       // radius residual zero
        {c.M_obs + 4.0 * c.sigma_M, c.R_obs - 4.0 * c.sigma_R},     // tails, opposite signs
        {c.M_obs - 0.3 * c.sigma_M, c.R_obs + 0.7 * c.sigma_R},     // near the peak
    };
    return aad::verify::spec<2>{c.name, {c.dM, c.dR}, hand, hand};
}

const obs_case cases[] = {
    {"mode8_loglik Earth-like", 1.0, 0.1, 1.0, 0.05, {0.5, 1.5}, {0.8, 1.2}},
    {"mode8_loglik super-Earth", 6.26, 0.86, 1.69, 0.12, {2.0, 10.0}, {1.2, 2.2}},
    {"mode8_loglik tight", 0.692, 0.022, 0.920, 0.013, {0.6, 0.8}, {0.85, 1.0}},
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
