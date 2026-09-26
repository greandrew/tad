// tests/adjoint/test_llsq_term.cpp — V1/V2/V3 for llsq_term (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/gradbench/llsq_term.hpp"
#include "src/adjoint/llsq_term_adj.hpp"

#include <type_traits>

// llsq_term<M>(x[M], t) = 0.5 (sign(t) - sum_j x_j t^j)^2. The coefficients x_0..x_{M-1} are the
// harness arguments (flattened array input); t is data (R7), not differentiated, so it is not a
// harness argument: each spec fixes t (captured by the wrappers below, a dual with zero tangent in
// V2). The branches are on t only, so there is no kink in x: the function is a quadratic in x.
// Fixed t values exercise all three arms of the sign: t > 0 (s = 1), t < 0 (s = -1), t == 0 (s = 0),
// including the GradBench grid ends t = -1, 1. M = 4 is the main case, M = 1 the shortest loop.
// Hand-chosen points: x = 0 (r = s) and a point where the residual vanishes (zero gradient).

template <int M>
struct llsq_at {   // forward on double / dual<double>: pack the M flat coefficients, call at fixed t
    double t;
    template <class... S>
    auto operator()(S... x) const {
        static_assert(sizeof...(x) == M);
        using V = std::common_type_t<S...>;
        V a[M] = {x...};
        return llsq_term<M>(a, V(t));
    }
};

template <int M>
struct llsq_adj_at {   // adjoint: pack M ad<double>& into the array (struct copies: test code only), call, unpack
    double t;
    template <class... A>
    void operator()(A&... args) const {
        static_assert(sizeof...(args) == M + 1);
        aad::ad<double>* p[] = {&args...};
        aad::ad<double> a[M];
        for (int i = 0; i < M; ++i) a[i] = *p[i];
        llsq_term_adj<M>(a, t, *p[M]);
        for (int i = 0; i < M; ++i) *p[i] = a[i];
    }
};

static const aad::verify::spec<4> llsq4_tpos1{
    "llsq_term M=4 t=1",
    {{-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}},
    {{0.0, 0.0, 0.0, 0.0}, {1.0, 0.0, 0.0, 0.0}, {0.5, -0.25, 0.5, 0.25}},   // V1: x = 0; residual 0 (1-1); residual 0 (1-1)
    {{0.0, 0.0, 0.0, 0.0}, {1.0, 0.0, 0.0, 0.0}, {0.5, -0.25, 0.5, 0.25}},
};
static const aad::verify::spec<4> llsq4_tpos{
    "llsq_term M=4 t=0.35",
    {{-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}},
    {{0.0, 0.0, 0.0, 0.0}, {1.0, 0.0, 0.0, 0.0}},
    {{0.0, 0.0, 0.0, 0.0}, {1.0, 0.0, 0.0, 0.0}},
};
static const aad::verify::spec<4> llsq4_tzero{
    "llsq_term M=4 t=0",
    {{-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}},
    {{0.0, 0.0, 0.0, 0.0}, {0.0, 1.5, -1.0, 0.5}},   // x_0 = 0: residual 0 (s = 0, only x_0 enters)
    {{0.0, 0.0, 0.0, 0.0}, {0.0, 1.5, -1.0, 0.5}},
};
static const aad::verify::spec<4> llsq4_tneg{
    "llsq_term M=4 t=-0.6",
    {{-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}},
    {{0.0, 0.0, 0.0, 0.0}, {-1.0, 0.0, 0.0, 0.0}},
    {{0.0, 0.0, 0.0, 0.0}, {-1.0, 0.0, 0.0, 0.0}},
};
static const aad::verify::spec<4> llsq4_tneg1{
    "llsq_term M=4 t=-1",
    {{-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}},
    {{0.0, 0.0, 0.0, 0.0}, {-1.0, 0.0, 0.0, 0.0}},
    {{0.0, 0.0, 0.0, 0.0}, {-1.0, 0.0, 0.0, 0.0}},
};
static const aad::verify::spec<1> llsq1_tpos{
    "llsq_term M=1 t=0.8",
    {{-2.0, 2.0}},
    {{0.0}, {1.0}},
    {{0.0}, {1.0}},
};
static const aad::verify::spec<1> llsq1_tneg{
    "llsq_term M=1 t=-0.8",
    {{-2.0, 2.0}},
    {{0.0}, {-1.0}},
    {{0.0}, {-1.0}},
};

TEST_CASE("V1 finite difference: llsq_term") {
    ::aad::verify::v1(llsq4_tpos1, llsq_at<4>{1.0}, llsq_adj_at<4>{1.0});
    ::aad::verify::v1(llsq4_tpos, llsq_at<4>{0.35}, llsq_adj_at<4>{0.35});
    ::aad::verify::v1(llsq4_tzero, llsq_at<4>{0.0}, llsq_adj_at<4>{0.0});
    ::aad::verify::v1(llsq4_tneg, llsq_at<4>{-0.6}, llsq_adj_at<4>{-0.6});
    ::aad::verify::v1(llsq4_tneg1, llsq_at<4>{-1.0}, llsq_adj_at<4>{-1.0});
    ::aad::verify::v1(llsq1_tpos, llsq_at<1>{0.8}, llsq_adj_at<1>{0.8});
    ::aad::verify::v1(llsq1_tneg, llsq_at<1>{-0.8}, llsq_adj_at<1>{-0.8});
}
TEST_CASE("V2 dot-product: llsq_term") {
    ::aad::verify::v2(llsq4_tpos1, llsq_at<4>{1.0}, llsq_adj_at<4>{1.0});
    ::aad::verify::v2(llsq4_tpos, llsq_at<4>{0.35}, llsq_adj_at<4>{0.35});
    ::aad::verify::v2(llsq4_tzero, llsq_at<4>{0.0}, llsq_adj_at<4>{0.0});
    ::aad::verify::v2(llsq4_tneg, llsq_at<4>{-0.6}, llsq_adj_at<4>{-0.6});
    ::aad::verify::v2(llsq4_tneg1, llsq_at<4>{-1.0}, llsq_adj_at<4>{-1.0});
    ::aad::verify::v2(llsq1_tpos, llsq_at<1>{0.8}, llsq_adj_at<1>{0.8});
    ::aad::verify::v2(llsq1_tneg, llsq_at<1>{-0.8}, llsq_adj_at<1>{-0.8});
}
TEST_CASE("V3 contract: llsq_term") {
    ::aad::verify::v3(llsq4_tpos1, llsq_at<4>{1.0}, llsq_adj_at<4>{1.0});
    ::aad::verify::v3(llsq4_tpos, llsq_at<4>{0.35}, llsq_adj_at<4>{0.35});
    ::aad::verify::v3(llsq4_tzero, llsq_at<4>{0.0}, llsq_adj_at<4>{0.0});
    ::aad::verify::v3(llsq4_tneg, llsq_at<4>{-0.6}, llsq_adj_at<4>{-0.6});
    ::aad::verify::v3(llsq4_tneg1, llsq_at<4>{-1.0}, llsq_adj_at<4>{-1.0});
    ::aad::verify::v3(llsq1_tpos, llsq_at<1>{0.8}, llsq_adj_at<1>{0.8});
    ::aad::verify::v3(llsq1_tneg, llsq_at<1>{-0.8}, llsq_adj_at<1>{-0.8});
}
