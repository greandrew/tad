// tests/adjoint/test_mode8_loglik.cpp — V1/V2/V3 for mode8_loglik (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierC/mode8_loglik.hpp"
#include "src/adjoint/mode8_loglik_adj.hpp"

// mode8_loglik(M, R, M_obs, sigma_M, R_obs, sigma_R): M, R differentiated; the observations are data (R7), so they
// are not driver arguments: each case fixes them in the wrapper lambdas below. The function is a quadratic in (M, R)
// with no branch and no kink. Domain: masses 0.1-20 Earth masses, radii 0.5-4 Earth radii. Hand-chosen points: the
// observation itself (residuals and gradient zero), one sigma off in each argument, and the domain corners; all go in
// both the V1 and the V2/V3 lists. Cases: an Earth-like and a sub-Neptune observation set (sigma > 0).
namespace {

struct obs {
    const char* name;
    double M_obs, sigma_M, R_obs, sigma_R;
};

constexpr obs cases[] = {
    {"mode8_loglik Earth-like", 1.0, 0.1, 1.0, 0.05},
    {"mode8_loglik sub-Neptune", 8.0, 1.5, 2.5, 0.2},
};

auto forward_at(const obs& o) {
    return [o](auto M, auto R) {
        using S = decltype(M);
        return mode8_loglik(M, R, S(o.M_obs), S(o.sigma_M), S(o.R_obs), S(o.sigma_R));
    };
}
auto adjoint_at(const obs& o) {
    return [o](aad::ad<double>& M, aad::ad<double>& R, aad::ad<double>& y) {
        mode8_loglik_adj(M, R, o.M_obs, o.sigma_M, o.R_obs, o.sigma_R, y);
    };
}

aad::verify::spec<2> make_spec(const obs& o) {
    const std::vector<std::array<double, 2>> pts = {
        {o.M_obs, o.R_obs},
        {o.M_obs + o.sigma_M, o.R_obs},
        {o.M_obs, o.R_obs - o.sigma_R},
        {0.1, 0.5},
        {20.0, 4.0},
    };
    return aad::verify::spec<2>{o.name, {{0.1, 20.0}, {0.5, 4.0}}, pts, pts};
}

}  // namespace

TEST_CASE("V1 finite difference: mode8_loglik") {
    for (const auto& o : cases) ::aad::verify::v1(make_spec(o), forward_at(o), adjoint_at(o));
}
TEST_CASE("V2 dot-product: mode8_loglik") {
    for (const auto& o : cases) ::aad::verify::v2(make_spec(o), forward_at(o), adjoint_at(o));
}
TEST_CASE("V3 contract: mode8_loglik") {
    for (const auto& o : cases) ::aad::verify::v3(make_spec(o), forward_at(o), adjoint_at(o));
}
