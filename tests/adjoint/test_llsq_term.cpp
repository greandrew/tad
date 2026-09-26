// tests/adjoint/test_llsq_term.cpp — V1/V2/V3 for llsq_term (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/gradbench/llsq_term.hpp"
#include "src/adjoint/llsq_term_adj.hpp"

#include <array>
#include <type_traits>

// llsq_term<M>(x[M], t) = 0.5 (sign(t) - sum_j x_j t^j)^2. The differentiated arguments are the M
// coefficients x (flattened into the driver's argument list); t is data (R7), so it is not a driver
// argument: each case fixes t in the wrapper lambdas below. The sign branch depends on t only, so it is
// not a kink in x; the function is a polynomial in x everywhere. The cases cover every arm:
// t > 0 (s = +1), t < 0 (s = -1), t == 0 (s = 0; p[j] = 0 for j >= 1), and the GradBench grid
// endpoints t = -1, +1. M = 5 is the main case; M = 1 is the shortest loop.
// Domain x_j in [-2, 2]; hand-chosen points: all-zero coefficients (r = s), and x = (1, 0, ...), whose
// residual and gradient vanish at t = 1 (sum x_j = 1); both go in the V1 and V2/V3 lists.

namespace {

template <int M>
struct llsq_case {
    const char* name;
    double t;
};

template <int M>
auto forward_at(double t) {
    return [t](auto... x) {
        static_assert(sizeof...(x) == M);
        using S = std::common_type_t<decltype(x)...>;
        const S a[M] = {x...};
        return llsq_term<M>(a, S(t));
    };
}

// Adjoint: the driver passes M ad<double>& coefficients then the ad<double>& output; pack the
// coefficients into the array parameter and unpack afterwards (struct copies carry .v and .a both
// ways; test code only).
template <int M>
auto adjoint_at(double t) {
    return [t](auto&... a) {
        static_assert(sizeof...(a) == M + 1);
        static_assert((std::is_same_v<std::remove_reference_t<decltype(a)>, aad::ad<double>> && ...));
        aad::ad<double>* p[M + 1] = {&a...};
        aad::ad<double> x[M];
        for (int i = 0; i < M; ++i) x[i] = *p[i];
        llsq_term_adj<M>(x, t, *p[M]);
        for (int i = 0; i < M; ++i) *p[i] = x[i];
    };
}

template <int M>
aad::verify::spec<M> make_spec(const char* name) {
    aad::verify::spec<M> s{name, {}, {}, {}};
    for (int i = 0; i < M; ++i) s.domain[i] = {-2.0, 2.0};
    std::array<double, M> zero{};
    std::array<double, M> fit{};   // sum x_j = 1: residual 0 at t = 1
    fit[0] = 1.0;
    s.v1_points = {zero, fit};
    s.v23_points = {zero, fit};
    return s;
}

constexpr llsq_case<5> cases5[] = {
    {"llsq_term M=5 t=-1", -1.0},
    {"llsq_term M=5 t=-0.35", -0.35},
    {"llsq_term M=5 t=0", 0.0},
    {"llsq_term M=5 t=0.6", 0.6},
    {"llsq_term M=5 t=1", 1.0},
};
constexpr llsq_case<1> cases1[] = {
    {"llsq_term M=1 t=-0.5", -0.5},
    {"llsq_term M=1 t=0", 0.0},
    {"llsq_term M=1 t=0.5", 0.5},
};

}  // namespace

TEST_CASE("V1 finite difference: llsq_term") {
    for (const auto& c : cases5) ::aad::verify::v1(make_spec<5>(c.name), forward_at<5>(c.t), adjoint_at<5>(c.t));
    for (const auto& c : cases1) ::aad::verify::v1(make_spec<1>(c.name), forward_at<1>(c.t), adjoint_at<1>(c.t));
}
TEST_CASE("V2 dot-product: llsq_term") {
    for (const auto& c : cases5) ::aad::verify::v2(make_spec<5>(c.name), forward_at<5>(c.t), adjoint_at<5>(c.t));
    for (const auto& c : cases1) ::aad::verify::v2(make_spec<1>(c.name), forward_at<1>(c.t), adjoint_at<1>(c.t));
}
TEST_CASE("V3 contract: llsq_term") {
    for (const auto& c : cases5) ::aad::verify::v3(make_spec<5>(c.name), forward_at<5>(c.t), adjoint_at<5>(c.t));
    for (const auto& c : cases1) ::aad::verify::v3(make_spec<1>(c.name), forward_at<1>(c.t), adjoint_at<1>(c.t));
}
