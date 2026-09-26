// tests/adjoint/test_llsq_term.cpp — V1/V2/V3 for llsq_term (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/gradbench/llsq_term.hpp"
#include "src/adjoint/llsq_term_adj.hpp"

#include <cstddef>
#include <type_traits>

// llsq_term<M>(x[M], t) = 0.5 * (sign(t) - sum_j x_j t^j)^2. x is the differentiated array input (flattened
// into the driver's M arguments); t is data (R7, plain T in the adjoint, no adjoint slot), so it is held fixed
// per spec by the lambdas below and never finite-differenced. The only branch is on t, so for fixed t the
// function is a polynomial in x: no kink in any differentiated argument, and V1 may use every arm directly.
// t values cover the three arms of sign(t) (t > 0, t < 0, t == 0) and the GradBench grid ends t = +-1.
// Domain x_j in [-2, 2]; hand-chosen points: x = 0 (residual = sign(t)) and a point with a large residual.
// M = 4 is the main case; M = 1 checks the single-iteration loop.

template <int M>
static void run_all(const char* v, const aad::verify::spec<M>& s, double t) {
    auto f = [t](auto... xs) {
        using S = std::common_type_t<decltype(xs)...>;
        const S x[M] = {xs...};
        return llsq_term<M>(x, S(t));
    };
    // Adjoint: first M flat slots are x, the last is the output (struct copies carry .v and .a both ways; test code only).
    auto a = [t](auto&... slots) {
        static_assert(sizeof...(slots) == std::size_t(M) + 1);
        aad::ad<double>* ps[] = {&slots...};
        aad::ad<double> x[M];
        for (int j = 0; j < M; ++j) x[j] = *ps[j];
        llsq_term_adj<M>(x, t, *ps[M]);
        for (int j = 0; j < M; ++j) *ps[j] = x[j];
    };
    INFO("t = " << t);
    if (v[1] == '1') aad::verify::v1(s, f, a);
    if (v[1] == '2') aad::verify::v2(s, f, a);
    if (v[1] == '3') aad::verify::v3(s, f, a);
}

static const aad::verify::spec<4> spec4_pos{
    "llsq_term M=4 t=0.6", {{-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}},
    {{0.0, 0.0, 0.0, 0.0}, {2.0, -2.0, 2.0, -2.0}}, {{0.0, 0.0, 0.0, 0.0}, {2.0, -2.0, 2.0, -2.0}}};
static const aad::verify::spec<4> spec4_neg{
    "llsq_term M=4 t=-0.35", {{-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}},
    {{0.0, 0.0, 0.0, 0.0}, {2.0, -2.0, 2.0, -2.0}}, {{0.0, 0.0, 0.0, 0.0}, {2.0, -2.0, 2.0, -2.0}}};
static const aad::verify::spec<4> spec4_zero{
    "llsq_term M=4 t=0", {{-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}},
    {{0.0, 0.0, 0.0, 0.0}, {2.0, -2.0, 2.0, -2.0}}, {{0.0, 0.0, 0.0, 0.0}, {2.0, -2.0, 2.0, -2.0}}};
static const aad::verify::spec<4> spec4_one{
    "llsq_term M=4 t=1", {{-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}},
    {{0.0, 0.0, 0.0, 0.0}, {2.0, -2.0, 2.0, -2.0}}, {{0.0, 0.0, 0.0, 0.0}, {2.0, -2.0, 2.0, -2.0}}};
static const aad::verify::spec<4> spec4_mone{
    "llsq_term M=4 t=-1", {{-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}},
    {{0.0, 0.0, 0.0, 0.0}, {2.0, -2.0, 2.0, -2.0}}, {{0.0, 0.0, 0.0, 0.0}, {2.0, -2.0, 2.0, -2.0}}};
static const aad::verify::spec<1> spec1_pos{"llsq_term M=1 t=0.6", {{-2.0, 2.0}}, {{0.0}, {2.0}}, {{0.0}, {2.0}}};
static const aad::verify::spec<1> spec1_zero{"llsq_term M=1 t=0", {{-2.0, 2.0}}, {{0.0}, {-2.0}}, {{0.0}, {-2.0}}};

static void run(const char* v) {
    run_all<4>(v, spec4_pos, 0.6);
    run_all<4>(v, spec4_neg, -0.35);
    run_all<4>(v, spec4_zero, 0.0);
    run_all<4>(v, spec4_one, 1.0);
    run_all<4>(v, spec4_mone, -1.0);
    run_all<1>(v, spec1_pos, 0.6);
    run_all<1>(v, spec1_zero, 0.0);
}

TEST_CASE("V1 finite difference: llsq_term") { run("V1"); }
TEST_CASE("V2 dot-product: llsq_term") { run("V2"); }
TEST_CASE("V3 contract: llsq_term") { run("V3"); }
