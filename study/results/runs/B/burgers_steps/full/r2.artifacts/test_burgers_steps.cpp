// tests/adjoint/test_burgers_steps.cpp — V1/V2/V3 for burgers_steps (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierB/burgers_steps.hpp"
#include "src/adjoint/burgers_steps_adj.hpp"

#include <array>
#include <type_traits>

// burgers_steps<N, M>(u0[M]) = sum_i (u_i^N)^2 after N Murman-Roe upwind steps, lambda = 0.5. The M initial
// cells are flattened into the driver's argument list. The only kink is the upwind switch a = (u_i + u_ip)/2 = 0
// at any interface and any step (the flux is continuous there). Domains are chosen so that every predicate stays
// far (>= 0.015, h ~ 6e-6) from 0 at every random point:
//  - sign-definite states [0.1, 1] / [-1, -0.1]: with lambda |f'| <= 0.5 the one-sided update is monotone, so
//    u stays in the initial range and |a| >= 0.1 at every step (all if-arms / all else-arms);
//  - N=2 M=4 mixed: u0 in [0.7,0.75], u1 in [0.3,0.45], u2 in [-0.7,-0.55], u3 in [-1,-0.8] gives the arm pattern
//    (+,-,-,-) at both steps with |a| >= 0.015 (a1' uses u1'+u2' = u1+u2+(u0^2-u3^2)/4 <= -0.119);
//  - M=2: both interfaces join the same two cells, so a is the conserved mean; M=1: F - F = 0, u is constant.
// Hand-chosen V1 points: (0.8,0.4,-0.6,-0.9) for N=2 M=4 (|a| >= 0.028 at both steps), (-0.8,0.3) for M=2
// (a = -0.25, else-arm), -0.6 for M=1 (else-arm). V2/V3 points sit exactly on the kink: alternating +-0.5
// (a = 0 at every interface and step: stationary, tie takes the if-arm) and all zeros.

namespace {

template <int N, int M>
auto forward() {
    return [](auto... x) {
        static_assert(sizeof...(x) == M);
        using S = std::common_type_t<decltype(x)...>;
        const S a[M] = {x...};
        return burgers_steps<N, M>(a);
    };
}

// Adjoint: the driver passes M ad<double>& initial cells then the ad<double>& output; pack the cells into the
// array parameter and unpack afterwards (struct copies carry .v and .a both ways; test code only).
template <int N, int M>
auto adjoint() {
    return [](auto&... a) {
        static_assert(sizeof...(a) == M + 1);
        static_assert((std::is_same_v<std::remove_reference_t<decltype(a)>, aad::ad<double>> && ...));
        aad::ad<double>* p[M + 1] = {&a...};
        aad::ad<double> u0[M];
        for (int i = 0; i < M; ++i) u0[i] = *p[i];
        burgers_steps_adj<N, M>(u0, *p[M]);
        for (int i = 0; i < M; ++i) *p[i] = u0[i];
    };
}

template <int M>
std::array<double, M> alternating() {
    std::array<double, M> x{};
    for (int i = 0; i < M; ++i) x[i] = (i % 2 == 0) ? 0.5 : -0.5;
    return x;
}

template <int M>
aad::verify::spec<M> uniform_spec(const char* name, aad::verify::range r, std::vector<std::array<double, M>> v1,
                                  std::vector<std::array<double, M>> v23) {
    aad::verify::spec<M> s{name, {}, v1, v23};
    for (int i = 0; i < M; ++i) s.domain[i] = r;
    return s;
}

const auto spec_pos_6_8 = uniform_spec<8>("burgers_steps N=6 M=8 positive", {0.1, 1.0}, {},
                                          {alternating<8>(), std::array<double, 8>{}});
const auto spec_neg_6_8 = uniform_spec<8>("burgers_steps N=6 M=8 negative", {-1.0, -0.1}, {}, {});
const aad::verify::spec<4> spec_mix_2_4{"burgers_steps N=2 M=4 mixed",
                                        {{0.7, 0.75}, {0.3, 0.45}, {-0.7, -0.55}, {-1.0, -0.8}},
                                        {{0.8, 0.4, -0.6, -0.9}},
                                        {{0.8, 0.4, -0.6, -0.9}, alternating<4>()}};
const aad::verify::spec<2> spec_3_2{"burgers_steps N=3 M=2",
                                    {{0.2, 1.0}, {-0.1, 0.1}},
                                    {{-0.8, 0.3}},
                                    {{-0.8, 0.3}, alternating<2>(), {0.0, 0.0}}};
const auto spec_2_1 = uniform_spec<1>("burgers_steps N=2 M=1", {0.1, 1.0}, {{-0.6}}, {{-0.6}, {0.0}});

}  // namespace

TEST_CASE("V1 finite difference: burgers_steps") {
    ::aad::verify::v1(spec_pos_6_8, forward<6, 8>(), adjoint<6, 8>());
    ::aad::verify::v1(spec_neg_6_8, forward<6, 8>(), adjoint<6, 8>());
    ::aad::verify::v1(spec_mix_2_4, forward<2, 4>(), adjoint<2, 4>());
    ::aad::verify::v1(spec_3_2, forward<3, 2>(), adjoint<3, 2>());
    ::aad::verify::v1(spec_2_1, forward<2, 1>(), adjoint<2, 1>());
}
TEST_CASE("V2 dot-product: burgers_steps") {
    ::aad::verify::v2(spec_pos_6_8, forward<6, 8>(), adjoint<6, 8>());
    ::aad::verify::v2(spec_neg_6_8, forward<6, 8>(), adjoint<6, 8>());
    ::aad::verify::v2(spec_mix_2_4, forward<2, 4>(), adjoint<2, 4>());
    ::aad::verify::v2(spec_3_2, forward<3, 2>(), adjoint<3, 2>());
    ::aad::verify::v2(spec_2_1, forward<2, 1>(), adjoint<2, 1>());
}
TEST_CASE("V3 contract: burgers_steps") {
    ::aad::verify::v3(spec_pos_6_8, forward<6, 8>(), adjoint<6, 8>());
    ::aad::verify::v3(spec_neg_6_8, forward<6, 8>(), adjoint<6, 8>());
    ::aad::verify::v3(spec_mix_2_4, forward<2, 4>(), adjoint<2, 4>());
    ::aad::verify::v3(spec_3_2, forward<3, 2>(), adjoint<3, 2>());
    ::aad::verify::v3(spec_2_1, forward<2, 1>(), adjoint<2, 1>());
}
