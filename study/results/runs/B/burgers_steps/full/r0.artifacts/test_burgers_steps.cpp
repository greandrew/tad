// tests/adjoint/test_burgers_steps.cpp — V1/V2/V3 for burgers_steps (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierB/burgers_steps.hpp"
#include "src/adjoint/burgers_steps_adj.hpp"

#include <array>
#include <cmath>
#include <cstddef>
#include <tuple>

// burgers_steps<N, M>(u0[M]): N Murman-Roe upwind steps on M periodic cells, returns sum of squares of the final state.
// N and M are template parameters, so AAD_VERIFY_ADJOINT (which pastes NAME##_adj) cannot name the instantiation; the
// drivers are called directly with wrappers that pack the M flat arguments into u0 (as in test_gmm_loglik.cpp).
// Kinks: the flux select at a = (u[i] + u[i+1]) / 2 = 0, at every interface of every step. Domain [-1, 1] (stable,
// CFL <= 0.5; h = eps^(1/3) ~ 6e-6). The random points mix signs, so branches differ between interfaces and steps
// (not a kink); their predicate margins are not checked separately — a central difference straddling a flip would
// show as a V1 mismatch. Hand points: smooth all-positive state (left arm everywhere, a >= 0.2 by the scheme's
// maximum principle), its negative (right arm everywhere), a step between signs (both arms, a moving shock) in V1
// and V2/V3; alternating +-0.5 (every interface exactly on the tie, at every step for even M) and the zero state
// (every predicate a = 0) in V2/V3 only.
// Cases: N = 12, M = 8 (main); N = 1, M = 2 (one step, the wrap-around neighbour is the only other cell);
// N = 1, M = 1 (smallest instantiation: the cell is its own neighbour, the peeled J loop runs zero times).

template <int N, int M>
struct burgers_case {
    static constexpr std::size_t K = std::size_t(M);

    static constexpr auto f = [](auto... a) {
        static_assert(sizeof...(a) == K);
        using S = std::tuple_element_t<0, std::tuple<decltype(a)...>>;
        const S u0[M] = {a...};
        return burgers_steps<N, M>(u0);
    };

    // Adjoint: pack into ad<double> u0[M] (struct copies carry .v and .a both ways; test code only).
    static constexpr auto adj = [](auto&... a) {
        static_assert(sizeof...(a) == K + 1);
        aad::ad<double>* p[] = {&a...};
        aad::ad<double> u0[M];
        for (int i = 0; i < M; ++i) u0[i] = *p[i];
        burgers_steps_adj<N, M>(u0, *p[K]);
        for (int i = 0; i < M; ++i) *p[i] = u0[i];
    };

    static std::array<double, K> smooth(double sign) {
        std::array<double, K> p{};
        for (int i = 0; i < M; ++i) p[i] = sign * (0.5 + 0.3 * std::sin(6.283185307179586 * double(i) / double(M)));
        return p;
    }
    static std::array<double, K> step() {
        std::array<double, K> p{};
        for (int i = 0; i < M; ++i) p[i] = (2 * i < M) ? 0.8 : -0.6;
        return p;
    }
    static std::array<double, K> alternating() {
        std::array<double, K> p{};
        for (int i = 0; i < M; ++i) p[i] = (i % 2 == 0) ? 0.5 : -0.5;
        return p;
    }

    static aad::verify::spec<K> make_spec(const char* name) {
        aad::verify::spec<K> s{name, {}, {}, {}};
        for (std::size_t i = 0; i < K; ++i) s.domain[i] = {-1.0, 1.0};
        s.v1_points = {smooth(1.0), smooth(-1.0), step()};
        s.v23_points = {smooth(1.0), smooth(-1.0), step(), alternating(), std::array<double, K>{}};
        return s;
    }
};

using case_a = burgers_case<12, 8>;
using case_b = burgers_case<1, 2>;
using case_c = burgers_case<1, 1>;
static const auto spec_a = case_a::make_spec("burgers_steps N12 M8");
static const auto spec_b = case_b::make_spec("burgers_steps N1 M2");
static const auto spec_c = case_c::make_spec("burgers_steps N1 M1");

TEST_CASE("V1 finite difference: burgers_steps") {
    ::aad::verify::v1(spec_a, case_a::f, case_a::adj);
    ::aad::verify::v1(spec_b, case_b::f, case_b::adj);
    ::aad::verify::v1(spec_c, case_c::f, case_c::adj);
}
TEST_CASE("V2 dot-product: burgers_steps") {
    ::aad::verify::v2(spec_a, case_a::f, case_a::adj);
    ::aad::verify::v2(spec_b, case_b::f, case_b::adj);
    ::aad::verify::v2(spec_c, case_c::f, case_c::adj);
}
TEST_CASE("V3 contract: burgers_steps") {
    ::aad::verify::v3(spec_a, case_a::f, case_a::adj);
    ::aad::verify::v3(spec_b, case_b::f, case_b::adj);
    ::aad::verify::v3(spec_c, case_c::f, case_c::adj);
}
