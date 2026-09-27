// tests/adjoint/test_mode8_loglik.cpp — V1/V2/V3 for mode8_loglik (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierC/mode8_loglik.hpp"
#include "src/adjoint/mode8_loglik_adj.hpp"

#include <array>
#include <type_traits>

// mode8_loglik(M, R, M_obs, sigma_M, R_obs, sigma_R) = -0.5 [((M - M_obs)/sigma_M)^2 + ((R - R_obs)/sigma_R)^2].
// The differentiated arguments are M and R; the observations and their uncertainties are data (R7), so
// they are not driver arguments: each case fixes them in the wrapper lambdas below. pow(u, 2) with a
// constant exponent is a polynomial in u (partial 2*u, valid for u < 0), so there are no kinks.
// Domain M in [0.3, 12] Earth masses, R in [0.5, 2.5] Earth radii (sigma > 0 fixed per case).
// Hand-chosen points: M = M_obs, R = R_obs (maximum, zero gradient); M above / R below the observation;
// M below / R above; both go in the V1 and V2/V3 lists.

namespace {

struct obs_case {
    const char* name;
    double M_obs, sigma_M, R_obs, sigma_R;
};

auto forward_at(const obs_case& c) {
    return [c](auto M, auto R) {
        using S = std::common_type_t<decltype(M), decltype(R)>;
        return mode8_loglik(S(M), S(R), S(c.M_obs), S(c.sigma_M), S(c.R_obs), S(c.sigma_R));
    };
}

auto adjoint_at(const obs_case& c) {
    return [c](aad::ad<double>& M, aad::ad<double>& R, aad::ad<double>& out) {
        mode8_loglik_adj(M, R, c.M_obs, c.sigma_M, c.R_obs, c.sigma_R, out);
    };
}

aad::verify::spec<2> make_spec(const obs_case& c) {
    const std::array<double, 2> at_obs{c.M_obs, c.R_obs};
    const std::array<double, 2> m_hi_r_lo{c.M_obs + 3.0 * c.sigma_M, c.R_obs - 2.0 * c.sigma_R};
    const std::array<double, 2> m_lo_r_hi{c.M_obs - 1.5 * c.sigma_M, c.R_obs + 4.0 * c.sigma_R};
    return aad::verify::spec<2>{
        c.name,
        {{0.3, 12.0}, {0.5, 2.5}},
        {at_obs, m_hi_r_lo, m_lo_r_hi},   // V1 extra points (no kinks)
        {at_obs, m_hi_r_lo, m_lo_r_hi},   // V2/V3 extra points
    };
}

constexpr obs_case cases[] = {
    {"mode8_loglik Earth-like", 1.0, 0.1, 1.0, 0.02},
    {"mode8_loglik super-Earth", 6.5, 0.8, 1.7, 0.06},
    {"mode8_loglik wide sigma", 3.0, 2.0, 1.4, 0.5},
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
