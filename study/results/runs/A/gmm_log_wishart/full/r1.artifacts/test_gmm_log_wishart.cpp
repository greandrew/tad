// tests/adjoint/test_gmm_log_wishart.cpp — V1/V2/V3 for gmm_log_wishart (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/gradbench/gmm_log_wishart.hpp"
#include "src/adjoint/gmm_log_wishart_adj.hpp"

#include <cstddef>
#include <type_traits>

// gmm_log_wishart<D, K>(k, q[K*D], l[K*L], gamma, m): D = 3, K = 2, so L = 3. The differentiated
// arguments are the two input arrays, flattened into 12 driver arguments: 0-5 are q (row-major K x D),
// 6-11 are l (row-major K x L). k, gamma, m are R7 constants captured by the wrappers below; two cases,
// k = 1 (second row, m = 2, gamma = 1.3) and k = 0 (first row, m = 0 so the sum-of-q term vanishes,
// gamma = 0.7). Entries outside row k are not read: V1 checks their adjoint is 0 against fd = 0.
// Smooth everywhere: exp, squares, and a constant log(gamma / sqrt 2) with gamma > 0; no branches, no
// kinks, no index aliasing (one index parameter). Domain q in [-1.5, 1] keeps exp(q)^2 in [0.05, 7.4].
namespace {
constexpr int gD = 3;
constexpr int gK = 2;
constexpr int gL = gD * (gD - 1) / 2;
constexpr std::size_t gN = gK * gD + gK * gL;

auto make_f(int k, double gamma, int m) {
    return [=](auto... x) {
        using S = std::common_type_t<decltype(x)...>;
        const S all[gN] = {x...};
        S q[gK * gD];
        S l[gK * gL];
        for (int i = 0; i < gK * gD; ++i) q[i] = all[i];
        for (int i = 0; i < gK * gL; ++i) l[i] = all[gK * gD + i];
        return gmm_log_wishart<gD, gK>(k, q, l, S(gamma), m);
    };
}

// Adjoint: pack the 12 flat ad<double> into the two array parameters (struct copies carry .v and .a
// both ways; test code only), call with the trailing output, unpack.
auto make_adj(int k, double gamma, int m) {
    return [=](auto&... a) {
        static_assert(sizeof...(a) == gN + 1);
        aad::ad<double>* p[] = {&a...};
        aad::ad<double> q[gK * gD];
        aad::ad<double> l[gK * gL];
        for (int i = 0; i < gK * gD; ++i) q[i] = *p[i];
        for (int i = 0; i < gK * gL; ++i) l[i] = *p[gK * gD + i];
        gmm_log_wishart_adj<gD, gK>(k, q, l, gamma, m, *p[gN]);
        for (int i = 0; i < gK * gD; ++i) *p[i] = q[i];
        for (int i = 0; i < gK * gL; ++i) *p[gK * gD + i] = l[i];
    };
}

const aad::verify::spec<gN> spec_k1{
    "gmm_log_wishart_k1",
    {{-1.5, 1.0}, {-1.5, 1.0}, {-1.5, 1.0}, {-1.5, 1.0}, {-1.5, 1.0}, {-1.5, 1.0},
     {-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}},
};
const aad::verify::spec<gN> spec_k0{
    "gmm_log_wishart_k0",
    {{-1.5, 1.0}, {-1.5, 1.0}, {-1.5, 1.0}, {-1.5, 1.0}, {-1.5, 1.0}, {-1.5, 1.0},
     {-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}},
};
}  // namespace

TEST_CASE("V1 finite difference: gmm_log_wishart k=1") {
    ::aad::verify::v1(spec_k1, make_f(1, 1.3, 2), make_adj(1, 1.3, 2));
}
TEST_CASE("V2 dot-product: gmm_log_wishart k=1") {
    ::aad::verify::v2(spec_k1, make_f(1, 1.3, 2), make_adj(1, 1.3, 2));
}
TEST_CASE("V3 contract: gmm_log_wishart k=1") {
    ::aad::verify::v3(spec_k1, make_f(1, 1.3, 2), make_adj(1, 1.3, 2));
}
TEST_CASE("V1 finite difference: gmm_log_wishart k=0") {
    ::aad::verify::v1(spec_k0, make_f(0, 0.7, 0), make_adj(0, 0.7, 0));
}
TEST_CASE("V2 dot-product: gmm_log_wishart k=0") {
    ::aad::verify::v2(spec_k0, make_f(0, 0.7, 0), make_adj(0, 0.7, 0));
}
TEST_CASE("V3 contract: gmm_log_wishart k=0") {
    ::aad::verify::v3(spec_k0, make_f(0, 0.7, 0), make_adj(0, 0.7, 0));
}
