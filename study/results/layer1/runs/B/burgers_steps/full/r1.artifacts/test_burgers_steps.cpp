// tests/adjoint/test_burgers_steps.cpp — V1/V2/V3 for burgers_steps (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierB/burgers_steps.hpp"
#include "src/adjoint/burgers_steps_adj.hpp"

#include <array>
#include <type_traits>

// burgers_steps<N, M>(u0[M]) = sum_i (u_i^N)^2 after N upwind steps on M periodic cells. The M initial
// values are the differentiated arguments (flattened into the driver's argument list). Domain u0_i in
// [-1, 1] (the stability range, CFL <= 0.5). The flux has a derivative kink where a = (u_i + u_{i+1})/2
// crosses 0 at any step; the random points do not sit on one (V1 reports every point/component).
// Hand-chosen V1 points: all-positive and all-negative states (each upwind step is a convex combination,
// so every a keeps the sign with margin >= 0.3 >> 10h: one arm everywhere), plus a shock and a rarefaction
// (both arms, |a| >= 0.05 at step 0). V2/V3 points sit exactly on the kink: a = 0 at step 0
// (u_i = -u_{i+1}) and the zero state (a = 0 everywhere). Cases: N=4 M=6 (main), N=8 M=8 (longer run),
// N=3 M=2 (ip == im: both neighbours are the same cell), N=2 M=1 (ip == im == i: F - F cancels).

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

// Adjoint: the driver passes M ad<double>& initial values then the ad<double>& output; pack the
// inputs into the array parameter and unpack afterwards (struct copies carry .v and .a both ways;
// test code only).
template <int N, int M>
auto adjoint() {
    return [](auto&... a) {
        static_assert(sizeof...(a) == M + 1);
        static_assert((std::is_same_v<std::remove_reference_t<decltype(a)>, aad::ad<double>> && ...));
        aad::ad<double>* p[M + 1] = {&a...};
        aad::ad<double> x[M];
        for (int i = 0; i < M; ++i) x[i] = *p[i];
        burgers_steps_adj<N, M>(x, *p[M]);
        for (int i = 0; i < M; ++i) *p[i] = x[i];
    };
}

template <int M>
aad::verify::spec<M> make_spec(const char* name, std::vector<std::array<double, M>> v1,
                               std::vector<std::array<double, M>> v23) {
    aad::verify::spec<M> s{name, {}, {}, {}};
    for (int i = 0; i < M; ++i) s.domain[i] = {-1.0, 1.0};
    s.v1_points = v1;
    s.v23_points = v23;
    return s;
}

const auto spec_4_6 = make_spec<6>("burgers_steps N=4 M=6",
    {{0.9, 0.7, 0.5, 0.3, 0.6, 0.8}, {-0.9, -0.7, -0.5, -0.3, -0.6, -0.8},
     {0.8, 0.6, 0.3, -0.2, -0.5, -0.9}, {-0.8, -0.6, -0.3, 0.2, 0.5, 0.9}},
    {{0.5, -0.5, 0.25, 0.75, -0.3, 0.1}, {0.0, 0.0, 0.0, 0.0, 0.0, 0.0}});
const auto spec_8_8 = make_spec<8>("burgers_steps N=8 M=8",
    {{0.9, 0.8, 0.7, 0.6, -0.1, -0.3, -0.5, -0.7}, {-0.9, -0.8, -0.7, -0.6, 0.1, 0.3, 0.5, 0.7}},
    {{0.4, -0.4, 0.4, -0.4, 0.4, -0.4, 0.4, -0.4}});
const auto spec_3_2 = make_spec<2>("burgers_steps N=3 M=2",
    {{0.7, 0.4}, {-0.7, -0.4}, {0.7, -0.3}, {-0.7, 0.3}},
    {{0.5, -0.5}, {0.0, 0.0}});
const auto spec_2_1 = make_spec<1>("burgers_steps N=2 M=1",
    {{0.6}, {-0.6}},
    {{0.0}});

}  // namespace

TEST_CASE("V1 finite difference: burgers_steps") {
    ::aad::verify::v1(spec_4_6, forward<4, 6>(), adjoint<4, 6>());
    ::aad::verify::v1(spec_8_8, forward<8, 8>(), adjoint<8, 8>());
    ::aad::verify::v1(spec_3_2, forward<3, 2>(), adjoint<3, 2>());
    ::aad::verify::v1(spec_2_1, forward<2, 1>(), adjoint<2, 1>());
}
TEST_CASE("V2 dot-product: burgers_steps") {
    ::aad::verify::v2(spec_4_6, forward<4, 6>(), adjoint<4, 6>());
    ::aad::verify::v2(spec_8_8, forward<8, 8>(), adjoint<8, 8>());
    ::aad::verify::v2(spec_3_2, forward<3, 2>(), adjoint<3, 2>());
    ::aad::verify::v2(spec_2_1, forward<2, 1>(), adjoint<2, 1>());
}
TEST_CASE("V3 contract: burgers_steps") {
    ::aad::verify::v3(spec_4_6, forward<4, 6>(), adjoint<4, 6>());
    ::aad::verify::v3(spec_8_8, forward<8, 8>(), adjoint<8, 8>());
    ::aad::verify::v3(spec_3_2, forward<3, 2>(), adjoint<3, 2>());
    ::aad::verify::v3(spec_2_1, forward<2, 1>(), adjoint<2, 1>());
}
