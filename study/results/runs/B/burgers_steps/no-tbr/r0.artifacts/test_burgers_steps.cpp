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

// burgers_steps<N, M>(u0[M]): the M cells of u0 are the differentiated arguments, flattened in order.
// Kinks: the upwind decision a = (u_i + u_{i+1})/2 >= 0 at every interface of every step.
// Random points: domain [0.2, 0.8] (right-moving) or [-0.8, -0.2] (left-moving). The scheme is monotone there
// (coefficients 1 -+ u/2 and |u|/2 are positive for |u| <= 1), so u stays in the initial range and |a| >= 0.2 at every
// step: one arm throughout, far from the kink (10h ~ 5e-5).
// Hand-chosen V1 points (min |a| over all steps and interfaces, computed when the test was written; both arms occur):
//   M = 6, N = 8: p6a 9.3e-2, p6b 2.0e-2, p6c 2.5e-2, p6d 2.1e-2;
//   M = 16, N = 20: p16sin 4.2e-3, p16cos 1.9e-2;
//   period-2 patterns (M = 2, and M = 6 repeated): a = half the conserved pair sum, constant: {0.6, -0.2} gives
//   a = 0.2 (left arm, mixed-sign values), {-0.7, 0.3} gives a = -0.2 (right arm).
//   M = 1: a = u0, F[0] - F[0] = 0, so the function is u0^2 on either arm; {-0.5} takes the else arm.
// V2/V3 points on a kink: {0.5, -0.5} patterns (a = 0 exactly at every interface of every step, the state is
// stationary), all zeros, {0.3, -0.3, 0.6, -0.6, 0.2, -0.2} (a = 0 at three interfaces of step 0), p16a (a = 0
// exactly at some interface), p16b (min |a| 1.9e-4, too close for V1).

template <int N, int M>
struct burgers_case {
    static constexpr std::size_t K = std::size_t(M);
    using pt = std::array<double, K>;

    static constexpr auto f = [](auto... a) {
        static_assert(sizeof...(a) == K);
        using S = std::tuple_element_t<0, std::tuple<decltype(a)...>>;
        const S u0[M] = {a...};
        return burgers_steps<N>(u0);
    };

    // Adjoint: pack the leaves into the array (struct copies carry .v and .a both ways; test code only).
    static constexpr auto adj = [](auto&... a) {
        static_assert(sizeof...(a) == K + 1);
        aad::ad<double>* p[] = {&a...};
        aad::ad<double> u0[M];
        for (int i = 0; i < M; ++i) u0[i] = *p[i];
        burgers_steps_adj<N>(u0, *p[K]);
        for (int i = 0; i < M; ++i) *p[i] = u0[i];
    };

    static pt period2(double x, double y) {
        pt p{};
        for (std::size_t i = 0; i < K; ++i) p[i] = i % 2 == 0 ? x : y;
        return p;
    }

    static aad::verify::spec<K> make_spec(const char* name, double lo, double hi) {
        aad::verify::spec<K> s{name, {}, {}, {}};
        for (std::size_t i = 0; i < K; ++i) s.domain[i] = {lo, hi};
        return s;
    }
};

using C86 = burgers_case<8, 6>;
using C2016 = burgers_case<20, 16>;
using C11 = burgers_case<1, 1>;
using C32 = burgers_case<3, 2>;

static aad::verify::spec<6> spec86_right() {
    auto s = C86::make_spec("burgers_steps<8,6> right-moving", 0.2, 0.8);
    s.v1_points = {{0.7, 0.4, -0.2, -0.6, 0.1, 0.5},
                   {-0.9, 0.3, 0.8, -0.1, -0.5, 0.6},
                   {0.8, 0.6, -0.1, -0.7, -0.5, 0.3},
                   {-0.6, -0.3, 0.2, 0.7, 0.4, -0.2},
                   C86::period2(0.6, -0.2),
                   C86::period2(-0.7, 0.3)};
    s.v23_points = {C86::period2(0.5, -0.5),
                    C86::period2(0.0, 0.0),
                    {0.3, -0.3, 0.6, -0.6, 0.2, -0.2},
                    {0.7, 0.4, -0.2, -0.6, 0.1, 0.5}};
    return s;
}
static aad::verify::spec<16> spec2016_right() {
    auto s = C2016::make_spec("burgers_steps<20,16> right-moving", 0.2, 0.8);
    C2016::pt sn{}, cs{};
    for (int i = 0; i < 16; ++i) sn[i] = 0.6 * std::sin(6.283185307179586 * (i + 0.3) / 16) + 0.15;
    for (int i = 0; i < 16; ++i) cs[i] = 0.7 * std::cos(6.283185307179586 * (i + 0.2) / 16) - 0.1;
    s.v1_points = {sn, cs};
    s.v23_points = {{0.9, 0.7, 0.5, 0.3, -0.1, -0.4, -0.7, -0.8, -0.6, -0.2, 0.2, 0.6, 0.8, 0.4, -0.3, -0.5},
                    {-0.8, -0.5, 0.3, 0.7, 0.9, 0.4, -0.2, -0.6, 0.5, 0.8, -0.3, -0.7, 0.2, 0.6, -0.4, -0.9},
                    C2016::period2(0.5, -0.5),
                    sn};
    return s;
}
static aad::verify::spec<1> spec11() {
    auto s = C11::make_spec("burgers_steps<1,1>", 0.2, 0.8);
    s.v1_points = {{-0.5}};
    s.v23_points = {{0.0}, {-0.5}};
    return s;
}
static aad::verify::spec<2> spec32() {
    auto s = C32::make_spec("burgers_steps<3,2>", 0.2, 0.8);
    s.v1_points = {{0.6, -0.2}, {-0.7, 0.3}};
    s.v23_points = {{0.5, -0.5}, {0.0, 0.0}, {0.6, -0.2}};
    return s;
}

static const auto s86r = spec86_right();
static const auto s86l = C86::make_spec("burgers_steps<8,6> left-moving", -0.8, -0.2);
static const auto s2016r = spec2016_right();
static const auto s2016l = C2016::make_spec("burgers_steps<20,16> left-moving", -0.8, -0.2);
static const auto s11 = spec11();
static const auto s32 = spec32();

TEST_CASE("V1 finite difference: burgers_steps") {
    ::aad::verify::v1(s86r, C86::f, C86::adj);
    ::aad::verify::v1(s86l, C86::f, C86::adj);
    ::aad::verify::v1(s2016r, C2016::f, C2016::adj);
    ::aad::verify::v1(s2016l, C2016::f, C2016::adj);
    ::aad::verify::v1(s11, C11::f, C11::adj);
    ::aad::verify::v1(s32, C32::f, C32::adj);
}
TEST_CASE("V2 dot-product: burgers_steps") {
    ::aad::verify::v2(s86r, C86::f, C86::adj);
    ::aad::verify::v2(s86l, C86::f, C86::adj);
    ::aad::verify::v2(s2016r, C2016::f, C2016::adj);
    ::aad::verify::v2(s2016l, C2016::f, C2016::adj);
    ::aad::verify::v2(s11, C11::f, C11::adj);
    ::aad::verify::v2(s32, C32::f, C32::adj);
}
TEST_CASE("V3 contract: burgers_steps") {
    ::aad::verify::v3(s86r, C86::f, C86::adj);
    ::aad::verify::v3(s86l, C86::f, C86::adj);
    ::aad::verify::v3(s2016r, C2016::f, C2016::adj);
    ::aad::verify::v3(s2016l, C2016::f, C2016::adj);
    ::aad::verify::v3(s11, C11::f, C11::adj);
    ::aad::verify::v3(s32, C32::f, C32::adj);
}
