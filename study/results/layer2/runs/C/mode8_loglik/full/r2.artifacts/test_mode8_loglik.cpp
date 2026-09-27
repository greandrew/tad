// tests/adjoint/test_mode8_loglik.cpp — V1/V2/V3 for mode8_loglik (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierC/mode8_loglik.hpp"
#include "src/adjoint/mode8_loglik_adj.hpp"

// mode8_loglik(M, R, M_obs, sigma_M, R_obs, sigma_R) = -0.5 [((M - M_obs)/sigma_M)^2 + ((R - R_obs)/sigma_R)^2].
// The differentiated arguments are M and R (driver arity 2); the observations and uncertainties are
// data (R7), fixed per case in the wrapper lambdas below. Smooth quadratic, no branches or kinks;
// pow(u, 2) with u < 0 is finite (partial 2u), so residuals of either sign are in the domain.
// Hand-chosen points per case: the maximum (M = M_obs, R = R_obs, gradient 0), both residuals
// negative, both positive, and mixed signs at the domain corners.

namespace {

struct obs {
    const char* name;
    double M_obs, sigma_M, R_obs, sigma_R;
    double M_lo, M_hi, R_lo, R_hi;
};

auto forward_at(const obs& c) {
    return [c](auto M, auto R) {
        using S = decltype(M);
        return mode8_loglik(M, R, S(c.M_obs), S(c.sigma_M), S(c.R_obs), S(c.sigma_R));
    };
}

auto adjoint_at(const obs& c) {
    return [c](aad::ad<double>& M, aad::ad<double>& R, aad::ad<double>& y) {
        mode8_loglik_adj(M, R, c.M_obs, c.sigma_M, c.R_obs, c.sigma_R, y);
    };
}

aad::verify::spec<2> make_spec(const obs& c) {
    aad::verify::spec<2> s{c.name, {{c.M_lo, c.M_hi}, {c.R_lo, c.R_hi}}, {}, {}};
    const std::vector<std::array<double, 2>> pts = {
        {c.M_obs, c.R_obs},   // maximum: gradient 0
        {c.M_lo, c.R_lo},     // both residuals negative
        {c.M_hi, c.R_hi},     // both residuals positive
        {c.M_lo, c.R_hi},     // mixed signs
        {c.M_hi, c.R_lo},
    };
    s.v1_points = pts;
    s.v23_points = pts;
    return s;
}

// Earth-like, super-Earth and sub-Earth observations (masses in M_earth, radii in R_earth).
const obs cases[] = {
    {"mode8_loglik earth", 1.0, 0.1, 1.0, 0.02, 0.6, 1.4, 0.92, 1.08},
    {"mode8_loglik super-earth", 5.0, 0.6, 1.6, 0.05, 3.0, 7.0, 1.4, 1.8},
    {"mode8_loglik sub-earth", 0.1, 0.02, 0.5, 0.03, 0.05, 0.16, 0.42, 0.6},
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
