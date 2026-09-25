// tests/adjoint/test_ode_rk4_step.cpp — V1/V2/V3 for ode_rk4_step (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/gradbench/ode_rk4_step.hpp"
#include "src/adjoint/ode_rk4_step_adj.hpp"

#include <type_traits>

// ode_rk4_step<N>(y[N], x[N], h): state function, y is N in-out slots, x N pure inputs, h an R7 constant
// (not differentiated, so it is not a driver argument: each instantiation fixes it). The `_io` drivers take a
// flat argument list: arguments 0..N-1 are y (io mask true), N..2N-1 are x; the lambdas below pack them into
// C arrays for the call and unpack afterwards.
// The step is a polynomial in (y, x) for fixed h: no branches, no kinks, no domain restrictions. Domains are
// [-2, 2] for every slot (the GradBench primal starts from y = 0 with x of order 1).
// Two instantiations: N = 4, h = 0.5 (loop runs over i = 1..3, every loop-carried stage exercised) and
// N = 1, h = 2 (loop not entered; GradBench's single step h = 2/s with s = 1).
// Hand-chosen points: the GradBench start y = 0 with x = (1, 2, 3, 4), and a mixed-sign point; they serve as
// both V1 and V2/V3 points.

template <int N, class S>
constexpr S step_h() { return N == 1 ? S(2.0) : S(0.5); }

// Forward on double / dual<double>: pack the flat slots into y[N], x[N], call, unpack y.
template <int N>
constexpr auto ode_flat = [](auto&... a) {
    static_assert(sizeof...(a) == 2 * N);
    using S = std::common_type_t<std::remove_reference_t<decltype(a)>...>;
    S* p[2 * N] = {&a...};
    S y[N];
    S x[N];
    for (int i = 0; i < N; ++i) { y[i] = *p[i]; x[i] = *p[N + i]; }
    ode_rk4_step<N>(y, x, step_h<N, S>());
    for (int i = 0; i < N; ++i) *p[i] = y[i];
};

// Adjoint: the same packing on ad<double> (struct copies carry .v and .a both ways; test code only).
template <int N>
constexpr auto ode_adj_flat = [](auto&... a) {
    static_assert(sizeof...(a) == 2 * N);
    static_assert((std::is_same_v<std::remove_reference_t<decltype(a)>, aad::ad<double>> && ...));
    aad::ad<double>* p[2 * N] = {&a...};
    aad::ad<double> y[N];
    aad::ad<double> x[N];
    for (int i = 0; i < N; ++i) { y[i] = *p[i]; x[i] = *p[N + i]; }
    ode_rk4_step_adj<N>(y, x, step_h<N, double>());
    for (int i = 0; i < N; ++i) { *p[i] = y[i]; *p[N + i] = x[i]; }
};

static const aad::verify::io_spec<8> ode_rk4_step_n4_spec{
    "ode_rk4_step_n4",
    {true, true, true, true, false, false, false, false},
    {{-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}},
    {   // V1 extra points
        {0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 4.0},          // GradBench start y = 0
        {1.5, -0.7, 0.3, -1.9, -1.2, 0.8, -1.7, 1.1},      // mixed signs
    },
    {   // V2/V3 extra points
        {0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 4.0},
        {1.5, -0.7, 0.3, -1.9, -1.2, 0.8, -1.7, 1.1},
    },
};

static const aad::verify::io_spec<2> ode_rk4_step_n1_spec{
    "ode_rk4_step_n1",
    {true, false},
    {{-2.0, 2.0}, {-2.0, 2.0}},
    {{0.0, 1.0}, {1.5, -1.2}},
    {{0.0, 1.0}, {1.5, -1.2}},
};

TEST_CASE("V1 finite difference: ode_rk4_step (N = 4)") {
    ::aad::verify::v1_io(ode_rk4_step_n4_spec, ode_flat<4>, ode_adj_flat<4>);
}
TEST_CASE("V2 dot-product: ode_rk4_step (N = 4)") {
    ::aad::verify::v2_io(ode_rk4_step_n4_spec, ode_flat<4>, ode_adj_flat<4>);
}
TEST_CASE("V3 contract: ode_rk4_step (N = 4)") {
    ::aad::verify::v3_io(ode_rk4_step_n4_spec, ode_flat<4>, ode_adj_flat<4>);
}
TEST_CASE("V1 finite difference: ode_rk4_step (N = 1)") {
    ::aad::verify::v1_io(ode_rk4_step_n1_spec, ode_flat<1>, ode_adj_flat<1>);
}
TEST_CASE("V2 dot-product: ode_rk4_step (N = 1)") {
    ::aad::verify::v2_io(ode_rk4_step_n1_spec, ode_flat<1>, ode_adj_flat<1>);
}
TEST_CASE("V3 contract: ode_rk4_step (N = 1)") {
    ::aad::verify::v3_io(ode_rk4_step_n1_spec, ode_flat<1>, ode_adj_flat<1>);
}
