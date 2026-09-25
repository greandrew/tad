// tests/adjoint/test_gmm_beta.cpp — V1/V2/V3 for gmm_beta (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/gradbench/gmm_beta.hpp"
#include "src/adjoint/gmm_beta_adj.hpp"

#include <array>
#include <cstddef>
#include <type_traits>

// gmm_beta<D, K>(k, alpha[K], mu[K*D], q[K*D], l[K*L], x[D]), L = D(D-1)/2: a scalar-return function of
// four pure-input arrays. k (component index) and x (data point) are not differentiated (R7), so each case
// fixes them and the scalar drivers see the flattened differentiated inputs
//   [alpha 0..K-1 | mu 0..K*D-1 | q 0..K*D-1 | l 0..K*L-1]   (N = K + 2KD + KL arguments).
// Every row other than k is read by nothing, so its adjoint must stay 0 (checked by V1 against fd = 0).
// Smooth everywhere: no branches, no kinks, only exp(q) (q in [-0.5, 0.5]) — no hand points are required;
// two are added per case: "centred" (mu row k = x, so d = 0 and every z = 0: d/dl = 0, d/dmu = 0, d/dq = 1) and
// "extreme" (every parameter at a domain corner: largest residual, largest |z|).
// Cases: D=2 K=1 (single l entry), D=3 K=2 k=1 (row offset in every array), D=4 K=3 k=0 and k=2 (full inner loop,
// column offsets j(2D-j-1)/2 for j = 0..2). The only index parameter is k; there is no pair to alias.

template <int D, int K>
struct gmm_beta_case {
    static constexpr int L = D * (D - 1) / 2;
    static constexpr std::size_t N = std::size_t(K + 2 * K * D + K * L);
    int k;
    double x[D];

    template <class S>
    S forward(const S* v) const {
        S alpha[K], mu[K * D], q[K * D], l[K * L], xs[D];
        std::size_t n = 0;
        for (auto& e : alpha) e = v[n++];
        for (auto& e : mu) e = v[n++];
        for (auto& e : q) e = v[n++];
        for (auto& e : l) e = v[n++];
        for (int j = 0; j < D; ++j) xs[j] = S(x[j]);
        return gmm_beta<D, K>(k, alpha, mu, q, l, xs);
    }

    // Packs the N input ad<double>s into the array parameters (struct copies carry .v and .a both ways; test code
    // only), calls the adjoint with p[N] as the output, unpacks.
    void adjoint(aad::ad<double>* const* p) const {
        aad::ad<double> alpha[K], mu[K * D], q[K * D], l[K * L];
        std::size_t n = 0;
        for (auto& e : alpha) e = *p[n++];
        for (auto& e : mu) e = *p[n++];
        for (auto& e : q) e = *p[n++];
        for (auto& e : l) e = *p[n++];
        gmm_beta_adj<D, K>(k, alpha, mu, q, l, x, *p[N]);
        n = 0;
        for (auto& e : alpha) *p[n++] = e;
        for (auto& e : mu) *p[n++] = e;
        for (auto& e : q) *p[n++] = e;
        for (auto& e : l) *p[n++] = e;
    }

    auto f() const {
        return [c = *this](auto... a) {
            static_assert(sizeof...(a) == N);
            using S = std::common_type_t<decltype(a)...>;
            const S v[] = {a...};
            return c.forward(v);
        };
    }
    auto adj() const {
        return [c = *this](auto&... a) {
            static_assert(sizeof...(a) == N + 1);
            static_assert((std::is_same_v<std::remove_reference_t<decltype(a)>, aad::ad<double>> && ...));
            aad::ad<double>* const p[] = {&a...};
            c.adjoint(p);
        };
    }

    // Domains: alpha [-1, 1], mu [-1.5, 1.5] (covers every x below), q [-0.5, 0.5] (exp(q) in [0.61, 1.65]),
    // l [-1, 1]. The hand points are listed for V1 and V2/V3 alike (no kinks).
    aad::verify::spec<N> spec(const char* name) const {
        aad::verify::spec<N> s{name, {}, {}, {}};
        std::array<double, N> centred{}, extreme{};
        std::size_t n = 0;
        for (int i = 0; i < K; ++i, ++n) { s.domain[n] = {-1.0, 1.0}; centred[n] = 0.0; extreme[n] = 1.0; }
        for (int i = 0; i < K * D; ++i, ++n) {
            s.domain[n] = {-1.5, 1.5};
            centred[n] = (i / D == k) ? x[i % D] : 0.0;
            extreme[n] = -1.5;
        }
        for (int i = 0; i < K * D; ++i, ++n) { s.domain[n] = {-0.5, 0.5}; centred[n] = 0.0; extreme[n] = 0.5; }
        for (int i = 0; i < K * L; ++i, ++n) { s.domain[n] = {-1.0, 1.0}; centred[n] = 0.3; extreme[n] = 1.0; }
        s.v1_points  = {centred, extreme};
        s.v23_points = {centred, extreme};
        return s;
    }
};

static const gmm_beta_case<2, 1> case_d2k1{0, {0.4, -0.3}};
static const gmm_beta_case<3, 2> case_d3k2{1, {0.3, -0.7, 1.1}};
static const gmm_beta_case<4, 3> case_d4k3_k0{0, {0.5, -0.2, 0.9, -1.1}};
static const gmm_beta_case<4, 3> case_d4k3_k2{2, {0.5, -0.2, 0.9, -1.1}};

static const auto spec_d2k1    = case_d2k1.spec("gmm_beta D2 K1 k0");
static const auto spec_d3k2    = case_d3k2.spec("gmm_beta D3 K2 k1");
static const auto spec_d4k3_k0 = case_d4k3_k0.spec("gmm_beta D4 K3 k0");
static const auto spec_d4k3_k2 = case_d4k3_k2.spec("gmm_beta D4 K3 k2");

TEST_CASE("V1 finite difference: gmm_beta") {
    ::aad::verify::v1(spec_d2k1, case_d2k1.f(), case_d2k1.adj());
    ::aad::verify::v1(spec_d3k2, case_d3k2.f(), case_d3k2.adj());
    ::aad::verify::v1(spec_d4k3_k0, case_d4k3_k0.f(), case_d4k3_k0.adj());
    ::aad::verify::v1(spec_d4k3_k2, case_d4k3_k2.f(), case_d4k3_k2.adj());
}
TEST_CASE("V2 dot-product: gmm_beta") {
    ::aad::verify::v2(spec_d2k1, case_d2k1.f(), case_d2k1.adj());
    ::aad::verify::v2(spec_d3k2, case_d3k2.f(), case_d3k2.adj());
    ::aad::verify::v2(spec_d4k3_k0, case_d4k3_k0.f(), case_d4k3_k0.adj());
    ::aad::verify::v2(spec_d4k3_k2, case_d4k3_k2.f(), case_d4k3_k2.adj());
}
TEST_CASE("V3 contract: gmm_beta") {
    ::aad::verify::v3(spec_d2k1, case_d2k1.f(), case_d2k1.adj());
    ::aad::verify::v3(spec_d3k2, case_d3k2.f(), case_d3k2.adj());
    ::aad::verify::v3(spec_d4k3_k0, case_d4k3_k0.f(), case_d4k3_k0.adj());
    ::aad::verify::v3(spec_d4k3_k2, case_d4k3_k2.f(), case_d4k3_k2.adj());
}
