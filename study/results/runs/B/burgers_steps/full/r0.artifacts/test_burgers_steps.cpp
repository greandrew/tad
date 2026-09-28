// tests/adjoint/test_burgers_steps.cpp — V1/V2/V3 for burgers_steps (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierB/burgers_steps.hpp"
#include "src/adjoint/burgers_steps_adj.hpp"

#include <array>
#include <cstddef>
#include <type_traits>

// burgers_steps<N, M>(u0[M]) -> J: the M cells of u0 are the differentiated arguments, flattened in order.
// Kinks: the upwind predicate a = (u_i + u_{i+1})/2 >= 0 at every step n and interface i (flux continuous, derivative
// kinked). The scheme is monotone for |u| <= 1 (CFL 0.5): each partial of u^{n+1} w.r.t. u^n lies in [0, 1] and the
// columns sum to 1, so a perturbation of one u0_i by h moves every a by at most h (h = eps^(1/3) * 1 ~ 6.1e-6 on these
// domains), and V1 needs |a| >= 10h ~ 6.1e-5 at every step and interface.
//  "positive"  u0 in [0.2, 1]: the maximum principle keeps u in [0.2, 1], so a >= 0.2 everywhere (then-arm only).
//  "negative"  u0 in [-1, -0.2]: likewise a <= -0.2 everywhere (else-arm only).
//  "mixed"     u0 in [-1, 1]: both arms, shocks and transonic rarefactions. min |a| over every step, interface and V1
//              point (random and hand-chosen), computed when the test was written: <8,6> 1.6e-3 (272 h), <1,2> 1.6e-2,
//              <1,1> 9.3e-2. At <40,16> a mixed start relaxes onto steady shocks and sonic points (min |a| down to
//              3e-13 at the random points), so that case runs V2/V3 only; its V1 uses the one-signed domains.
// Hand-chosen V1 points: a right-moving shock (1 | 0.3) and a left-moving one (-0.3 | -1) on one arm each; in the
// <8,6> mixed spec a shock 1 | -0.5 (moving right) with a transonic rarefaction -0.5 | 1 at the periodic seam.
// V2/V3 exactly on the kink: alternating +-0.5 and the stationary shock 1 | -1 are steady states with a == 0 at every
// step on the interfaces concerned (the recorded branch is the then-arm, a >= 0); u0 == 0 has a == 0 everywhere.
// Instantiations: <8, 6> (the main case), <1, 1> (ip == im == i: the flux difference cancels), <1, 2> (ip == im),
// <40, 16> (long chain, shocks form and interact).

template <int N, int M>
struct burgers_case {
    static constexpr auto f = [](auto... a) {
        static_assert(sizeof...(a) == M);
        using S = std::common_type_t<decltype(a)...>;
        const S u0[M] = {a...};
        return burgers_steps<N, M>(u0);
    };
    // Adjoint: pack the flat slots into u0[] (struct copies carry .v and .a both ways; test code only).
    static constexpr auto adj = [](auto&... a) {
        static_assert(sizeof...(a) == M + 1);
        aad::ad<double>* p[] = {&a...};
        aad::ad<double> u0[M];
        for (int i = 0; i < M; ++i) u0[i] = *p[i];
        burgers_steps_adj<N, M>(u0, *p[M]);
        for (int i = 0; i < M; ++i) *p[i] = u0[i];
    };
};

template <std::size_t M>
std::array<double, M> halves(double left, double right) {   // cells 0 .. M/2-1 = left, the rest = right
    std::array<double, M> x{};
    for (std::size_t i = 0; i < M; ++i) x[i] = i < M / 2 ? left : right;
    return x;
}
template <std::size_t M>
std::array<double, M> alternating(double v) {
    std::array<double, M> x{};
    for (std::size_t i = 0; i < M; ++i) x[i] = i % 2 == 0 ? v : -v;
    return x;
}

template <std::size_t M>
aad::verify::spec<M> make_spec(const char* name, double lo, double hi, std::vector<std::array<double, M>> v1,
                                std::vector<std::array<double, M>> v23) {
    aad::verify::spec<M> s{name, {}, std::move(v1), std::move(v23)};
    for (std::size_t i = 0; i < M; ++i) s.domain[i] = {lo, hi};
    return s;
}

using C86 = burgers_case<8, 6>;
using C11 = burgers_case<1, 1>;
using C12 = burgers_case<1, 2>;
using C4016 = burgers_case<40, 16>;

static const auto spec_pos = make_spec<6>("burgers_steps<8,6> positive", 0.2, 1.0,
                                          {halves<6>(1.0, 0.3)}, {halves<6>(1.0, 0.3)});
static const auto spec_neg = make_spec<6>("burgers_steps<8,6> negative", -1.0, -0.2,
                                          {halves<6>(-0.3, -1.0)}, {halves<6>(-0.3, -1.0)});
static const auto spec_mix = make_spec<6>("burgers_steps<8,6> mixed", -1.0, 1.0,
                                          {halves<6>(1.0, -0.5)},
                                          {halves<6>(1.0, -0.5), alternating<6>(0.5), halves<6>(1.0, -1.0),
                                           std::array<double, 6>{}});
static const auto spec_11 = make_spec<1>("burgers_steps<1,1>", -1.0, 1.0,
                                         {{0.5}, {-0.5}}, {{0.0}, {0.5}, {-0.5}});
static const auto spec_12 = make_spec<2>("burgers_steps<1,2>", -1.0, 1.0,
                                         {{1.0, -0.5}, {-0.5, 1.0}}, {{0.5, -0.5}, {-0.5, 0.5}, {0.0, 0.0}});
static const auto spec_4016_pos = make_spec<16>("burgers_steps<40,16> positive", 0.2, 1.0,
                                                {halves<16>(1.0, 0.3)}, {halves<16>(1.0, 0.3)});
static const auto spec_4016_neg = make_spec<16>("burgers_steps<40,16> negative", -1.0, -0.2,
                                                {halves<16>(-0.3, -1.0)}, {halves<16>(-0.3, -1.0)});
static const auto spec_4016_mix = make_spec<16>("burgers_steps<40,16> mixed", -1.0, 1.0,   // V2/V3 only (see top)
                                                {},
                                                {halves<16>(1.0, -0.5), alternating<16>(0.5), halves<16>(1.0, -1.0)});

TEST_CASE("V1 finite difference: burgers_steps") {
    ::aad::verify::v1(spec_pos, C86::f, C86::adj);
    ::aad::verify::v1(spec_neg, C86::f, C86::adj);
    ::aad::verify::v1(spec_mix, C86::f, C86::adj);
    ::aad::verify::v1(spec_11, C11::f, C11::adj);
    ::aad::verify::v1(spec_12, C12::f, C12::adj);
    ::aad::verify::v1(spec_4016_pos, C4016::f, C4016::adj);
    ::aad::verify::v1(spec_4016_neg, C4016::f, C4016::adj);
}
TEST_CASE("V2 dot-product: burgers_steps") {
    ::aad::verify::v2(spec_pos, C86::f, C86::adj);
    ::aad::verify::v2(spec_neg, C86::f, C86::adj);
    ::aad::verify::v2(spec_mix, C86::f, C86::adj);
    ::aad::verify::v2(spec_11, C11::f, C11::adj);
    ::aad::verify::v2(spec_12, C12::f, C12::adj);
    ::aad::verify::v2(spec_4016_pos, C4016::f, C4016::adj);
    ::aad::verify::v2(spec_4016_neg, C4016::f, C4016::adj);
    ::aad::verify::v2(spec_4016_mix, C4016::f, C4016::adj);
}
TEST_CASE("V3 contract: burgers_steps") {
    ::aad::verify::v3(spec_pos, C86::f, C86::adj);
    ::aad::verify::v3(spec_neg, C86::f, C86::adj);
    ::aad::verify::v3(spec_mix, C86::f, C86::adj);
    ::aad::verify::v3(spec_11, C11::f, C11::adj);
    ::aad::verify::v3(spec_12, C12::f, C12::adj);
    ::aad::verify::v3(spec_4016_pos, C4016::f, C4016::adj);
    ::aad::verify::v3(spec_4016_neg, C4016::f, C4016::adj);
    ::aad::verify::v3(spec_4016_mix, C4016::f, C4016::adj);
}
