// tests/adjoint/test_burgers_steps.cpp — V1/V2/V3 for burgers_steps (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierB/burgers_steps.hpp"
#include "src/adjoint/burgers_steps_adj.hpp"

#include <array>
#include <type_traits>

// burgers_steps<N, M>(u0[M]) = sum_i (u_i^N)^2 after N Murman-Roe upwind steps on M periodic cells. The M
// initial values are flattened into the driver's argument list; the wrappers below pack them into the array.
// Kinks: the flux select at a = (u_i + u_{i+1})/2 = 0 (value continuous, derivative kinked). V1 domains keep
// every predicate of every step >= 0.04 from 0 (10h ~ 6e-5):
// - N=16 M=8, one-signed domains [0.1, 1] and [-1, -0.1]: all speeds of one sign, the scheme is plain upwind
//   with lambda |u| <= 0.5 (monotone), so the max principle keeps |a| >= 0.1 (then arm / else arm throughout).
//   Mixed-sign long runs are avoided on purpose: Murman-Roe transonic expansions converge to a = 0.
// - N=2 M=4, u0,u1 in [0.7, 1], u2,u3 in [-0.5, -0.2]: mixed arms; by hand a01 >= 0.64, a12 >= 0.1,
//   a23 <= -0.08, a30 >= 0.04 over both steps. Hand points (0.4,0.4,-0.8,-0.8) and (0.8,0.8,-0.4,-0.4):
//   shock / expansion interfaces on both arms, margin >= 0.14 over both steps.
// - N=1 M=3 (smallest multi-cell case), u0 in [0.7, 1], u1,u2 in [-0.5, -0.2]: a01, a20 in [0.1, 0.4] (then),
//   a12 <= -0.2 (else). Hand points a01 = +-1e-3 (~160h) on each side of the kink.
// - N=3 M=1 (ip = im = i, the update is the identity): a = u; hand points -0.5 and +-1e-3 (~165h).
// V2/V3 points sit exactly on the kink: alternating +-0.5 (a = 0 at every interface, every step), a steady
// shock (+0.5 | -0.5, a = 0 at both jumps), and the zero state.

namespace {

template <int N, int M>
auto forward_fn() {
    return [](auto... x) {
        static_assert(sizeof...(x) == M);
        using S = std::common_type_t<decltype(x)...>;
        const S a[M] = {x...};
        return burgers_steps<N, M>(a);
    };
}

// The driver passes M ad<double>& initial values then the ad<double>& output; pack the values into the array
// parameter and unpack afterwards (struct copies carry .v and .a both ways; test code only).
template <int N, int M>
auto adjoint_fn() {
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

using A8 = std::array<double, 8>;
using A4 = std::array<double, 4>;
using A3 = std::array<double, 3>;
using A1 = std::array<double, 1>;

const A8 alt8{0.5, -0.5, 0.5, -0.5, 0.5, -0.5, 0.5, -0.5};
const A8 shock8{0.5, 0.5, 0.5, 0.5, -0.5, -0.5, -0.5, -0.5};
const A8 zero8{};

const aad::verify::spec<8> pos_16_8{
    "burgers_steps N=16 M=8 u>0",
    {{0.1, 1.0}, {0.1, 1.0}, {0.1, 1.0}, {0.1, 1.0}, {0.1, 1.0}, {0.1, 1.0}, {0.1, 1.0}, {0.1, 1.0}},
    {A8{0.3, 0.5, 0.7, 0.9, 0.8, 0.6, 0.4, 0.2}},
    {A8{0.3, 0.5, 0.7, 0.9, 0.8, 0.6, 0.4, 0.2}, alt8, shock8, zero8},
};
const aad::verify::spec<8> neg_16_8{
    "burgers_steps N=16 M=8 u<0",
    {{-1.0, -0.1}, {-1.0, -0.1}, {-1.0, -0.1}, {-1.0, -0.1}, {-1.0, -0.1}, {-1.0, -0.1}, {-1.0, -0.1}, {-1.0, -0.1}},
    {A8{-0.3, -0.5, -0.7, -0.9, -0.8, -0.6, -0.4, -0.2}},
    {A8{-0.3, -0.5, -0.7, -0.9, -0.8, -0.6, -0.4, -0.2}, alt8, shock8, zero8},
};
const aad::verify::spec<4> mix_2_4{
    "burgers_steps N=2 M=4 mixed",
    {{0.7, 1.0}, {0.7, 1.0}, {-0.5, -0.2}, {-0.5, -0.2}},
    {A4{0.4, 0.4, -0.8, -0.8}, A4{0.8, 0.8, -0.4, -0.4}},
    {A4{0.4, 0.4, -0.8, -0.8}, A4{0.8, 0.8, -0.4, -0.4}, A4{0.5, -0.5, 0.5, -0.5}, A4{0.5, 0.5, -0.5, -0.5}, A4{}},
};
const aad::verify::spec<3> mix_1_3{
    "burgers_steps N=1 M=3",
    {{0.7, 1.0}, {-0.5, -0.2}, {-0.5, -0.2}},
    {A3{0.5, -0.498, -0.3}, A3{0.5, -0.502, -0.3}},
    {A3{0.5, -0.498, -0.3}, A3{0.5, -0.502, -0.3}, A3{0.5, -0.5, 0.5}, A3{}},
};
const aad::verify::spec<1> one_3_1{
    "burgers_steps N=3 M=1",
    {{0.1, 1.0}},
    {A1{-0.5}, A1{1e-3}, A1{-1e-3}},
    {A1{-0.5}, A1{1e-3}, A1{-1e-3}, A1{0.0}},
};

}  // namespace

TEST_CASE("V1 finite difference: burgers_steps") {
    ::aad::verify::v1(pos_16_8, forward_fn<16, 8>(), adjoint_fn<16, 8>());
    ::aad::verify::v1(neg_16_8, forward_fn<16, 8>(), adjoint_fn<16, 8>());
    ::aad::verify::v1(mix_2_4, forward_fn<2, 4>(), adjoint_fn<2, 4>());
    ::aad::verify::v1(mix_1_3, forward_fn<1, 3>(), adjoint_fn<1, 3>());
    ::aad::verify::v1(one_3_1, forward_fn<3, 1>(), adjoint_fn<3, 1>());
}
TEST_CASE("V2 dot-product: burgers_steps") {
    ::aad::verify::v2(pos_16_8, forward_fn<16, 8>(), adjoint_fn<16, 8>());
    ::aad::verify::v2(neg_16_8, forward_fn<16, 8>(), adjoint_fn<16, 8>());
    ::aad::verify::v2(mix_2_4, forward_fn<2, 4>(), adjoint_fn<2, 4>());
    ::aad::verify::v2(mix_1_3, forward_fn<1, 3>(), adjoint_fn<1, 3>());
    ::aad::verify::v2(one_3_1, forward_fn<3, 1>(), adjoint_fn<3, 1>());
}
TEST_CASE("V3 contract: burgers_steps") {
    ::aad::verify::v3(pos_16_8, forward_fn<16, 8>(), adjoint_fn<16, 8>());
    ::aad::verify::v3(neg_16_8, forward_fn<16, 8>(), adjoint_fn<16, 8>());
    ::aad::verify::v3(mix_2_4, forward_fn<2, 4>(), adjoint_fn<2, 4>());
    ::aad::verify::v3(mix_1_3, forward_fn<1, 3>(), adjoint_fn<1, 3>());
    ::aad::verify::v3(one_3_1, forward_fn<3, 1>(), adjoint_fn<3, 1>());
}
