// tests/adjoint/test_mode8_loglik.cpp — V1/V2/V3 for mode8_loglik (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierC/mode8_loglik.hpp"
#include "src/adjoint/mode8_loglik_adj.hpp"

#include <array>
#include <type_traits>
#include <vector>

// mode8_loglik(M, R, M_obs, sigma_M, R_obs, sigma_R) = -1/2 [((M - M_obs)/sigma_M)^2 + ((R - R_obs)/sigma_R)^2].
// Driver arguments: (M, R); the observations and uncertainties are data (R7), fixed per case.
// No branches, loops or library kinks: pow(u, 2) with a constant exponent is smooth for every real u
// (partial 2u, finite at u = 0 and for u < 0). Hand points: residuals of both signs (V1), and the
// maximum-likelihood point M == M_obs, R == R_obs where both partials vanish (V1 and V2/V3).

namespace {

constexpr int N = 2;
using pt = std::array<double, N>;

auto forward_at(double M_obs, double sigma_M, double R_obs, double sigma_R) {
    return [=](auto... x) {
        static_assert(sizeof...(x) == N);
        using S = std::common_type_t<decltype(x)...>;
        const S a[N] = {x...};
        return mode8_loglik(a[0], a[1], S(M_obs), S(sigma_M), S(R_obs), S(sigma_R));
    };
}

auto adjoint_at(double M_obs, double sigma_M, double R_obs, double sigma_R) {
    return [=](auto&... a) {
        static_assert(sizeof...(a) == N + 1);
        static_assert((std::is_same_v<std::remove_reference_t<decltype(a)>, aad::ad<double>> && ...));
        aad::ad<double>* p[N + 1] = {&a...};
        mode8_loglik_adj(*p[0], *p[1], M_obs, sigma_M, R_obs, sigma_R, *p[N]);
    };
}

struct loglik_case {
    const char* name;
    double M_obs, sigma_M, R_obs, sigma_R;
    std::array<aad::verify::range, N> domain;
    std::vector<pt> v1;
    std::vector<pt> v23;
};

aad::verify::spec<N> make_spec(const loglik_case& c) {
    aad::verify::spec<N> s{c.name, {}, c.v1, c.v23};
    for (int i = 0; i < N; ++i) s.domain[i] = c.domain[i];
    return s;
}

std::vector<loglik_case> cases() {
    return {
        // Earth-like observation, tight radius uncertainty; the domain straddles both observations.
        {"mode8_loglik earth-like", 1.0, 0.1, 1.0, 0.02,
         {{{0.5, 2.0}, {0.8, 1.2}}},
         {
             {0.9, 1.05},    // M below, R above the observation
             {1.3, 0.97},    // M above, R below
             {1.0, 1.0},     // maximum-likelihood point: both partials zero
         },
         {
             {1.0, 1.0},     // exact zero residuals
             {1.0, 0.85},    // one zero residual
             {0.5, 1.2},     // domain corner
         }},
        // Sub-Neptune observation, larger uncertainties.
        {"mode8_loglik sub-neptune", 5.2, 0.8, 1.6, 0.1,
         {{{1.0, 15.0}, {1.0, 3.0}}},
         {
             {3.0, 2.4},
             {9.5, 1.2},
         },
         {
             {5.2, 1.6},     // exact zero residuals
             {15.0, 1.0},    // domain corner
         }},
    };
}

}  // namespace

TEST_CASE("V1 finite difference: mode8_loglik") {
    for (const auto& c : cases())
        ::aad::verify::v1(make_spec(c), forward_at(c.M_obs, c.sigma_M, c.R_obs, c.sigma_R),
                          adjoint_at(c.M_obs, c.sigma_M, c.R_obs, c.sigma_R));
}
TEST_CASE("V2 dot-product: mode8_loglik") {
    for (const auto& c : cases())
        ::aad::verify::v2(make_spec(c), forward_at(c.M_obs, c.sigma_M, c.R_obs, c.sigma_R),
                          adjoint_at(c.M_obs, c.sigma_M, c.R_obs, c.sigma_R));
}
TEST_CASE("V3 contract: mode8_loglik") {
    for (const auto& c : cases())
        ::aad::verify::v3(make_spec(c), forward_at(c.M_obs, c.sigma_M, c.R_obs, c.sigma_R),
                          adjoint_at(c.M_obs, c.sigma_M, c.R_obs, c.sigma_R));
}
