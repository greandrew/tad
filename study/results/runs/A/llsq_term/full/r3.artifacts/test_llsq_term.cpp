// tests/adjoint/test_llsq_term.cpp — V1/V2/V3 for llsq_term (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/gradbench/llsq_term.hpp"
#include "src/adjoint/llsq_term_adj.hpp"

#include <array>
#include <type_traits>

// llsq_term<M>(x[M], t) = 0.5 (sign(t) - sum_j x_j t^j)^2 with t data (R7, not differentiated). The scalar
// drivers treat every flat argument as differentiated, so the flat argument list is x_0..x_{M-1} only
// and t is held fixed per run (captured by the lambdas below). The branch depends on t alone, so the
// function is a smooth quadratic in x for every fixed t: there is no kink in the differentiated
// arguments, and every t below is a valid V1 and V2/V3 case. The t list exercises all three arms
// (t > 0: 1, 0.5; t < 0: -0.5, -1; t == 0: else arm, s = 0) and the ends of GradBench's grid
// t_i = -1 + 2i/(n-1).
// Two sizes: M = 5 (small) and M = 128 (the size bench/gradbench/aad/llsq.cpp is compiled for).
// Domain x_j in [-1, 1]; extra points: x = 0 (r = s) and, for M = 5, x = (+-1, 0, ...) (r = 0 at t = +-1:
// the stationary point of the quadratic, all adjoints 0).
static constexpr double llsq_t[] = {1.0, 0.5, 0.0, -0.5, -1.0};

template <int M>
aad::verify::spec<M> llsq_term_spec(const char* name) {
    aad::verify::spec<M> s{name, {}, {}, {}};
    for (int j = 0; j < M; ++j) s.domain[j] = {-1.0, 1.0};
    std::array<double, M> zero{};
    s.v1_points.push_back(zero);
    s.v23_points.push_back(zero);
    if constexpr (M == 5) {
        s.v1_points.push_back({1.0, 0.0, 0.0, 0.0, 0.0});
        s.v1_points.push_back({-1.0, 0.0, 0.0, 0.0, 0.0});
        s.v23_points.push_back({1.0, 0.0, 0.0, 0.0, 0.0});
        s.v23_points.push_back({-1.0, 0.0, 0.0, 0.0, 0.0});
    }
    return s;
}
static const auto llsq_term_spec5   = llsq_term_spec<5>("llsq_term M=5");
static const auto llsq_term_spec128 = llsq_term_spec<128>("llsq_term M=128");

// Forward on double / dual<double>: pack the flat x_j into the array parameter; t enters as S(t).
template <int M>
auto llsq_term_flat(double t) {
    return [t](auto... x) {
        static_assert(sizeof...(x) == M);
        using S = std::common_type_t<decltype(x)...>;
        const S a[M] = {x...};
        return llsq_term<M>(a, S(t));
    };
}

// Adjoint: M ad<double>& inputs then the ad<double>& output; the inputs are packed into an array
// (struct copies carry .v and .a both ways; test code only), the output is passed through.
template <int M>
auto llsq_term_adj_flat(double t) {
    return [t](auto&... a) {
        static_assert(sizeof...(a) == M + 1);
        static_assert((std::is_same_v<std::remove_reference_t<decltype(a)>, aad::ad<double>> && ...));
        aad::ad<double>* p[] = {&a...};
        aad::ad<double> xs[M];
        for (int j = 0; j < M; ++j) xs[j] = *p[j];
        llsq_term_adj<M>(xs, t, *p[M]);
        for (int j = 0; j < M; ++j) *p[j] = xs[j];
    };
}

TEST_CASE("V1 finite difference: llsq_term") {
    for (double t : llsq_t) {
        INFO("t=" << t);
        ::aad::verify::v1(llsq_term_spec5, llsq_term_flat<5>(t), llsq_term_adj_flat<5>(t));
        ::aad::verify::v1(llsq_term_spec128, llsq_term_flat<128>(t), llsq_term_adj_flat<128>(t));
    }
}
TEST_CASE("V2 dot-product: llsq_term") {
    for (double t : llsq_t) {
        INFO("t=" << t);
        ::aad::verify::v2(llsq_term_spec5, llsq_term_flat<5>(t), llsq_term_adj_flat<5>(t));
        ::aad::verify::v2(llsq_term_spec128, llsq_term_flat<128>(t), llsq_term_adj_flat<128>(t));
    }
}
TEST_CASE("V3 contract: llsq_term") {
    for (double t : llsq_t) {
        INFO("t=" << t);
        ::aad::verify::v3(llsq_term_spec5, llsq_term_flat<5>(t), llsq_term_adj_flat<5>(t));
        ::aad::verify::v3(llsq_term_spec128, llsq_term_flat<128>(t), llsq_term_adj_flat<128>(t));
    }
}
