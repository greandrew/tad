// tests/adjoint/test_gmm_loglik.cpp — V1/V2/V3 for gmm_loglik (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/gradbench/gmm_loglik.hpp"
#include "src/adjoint/gmm_loglik_adj.hpp"

#include <array>
#include <cstddef>
#include <tuple>

// gmm_loglik<D, K>(alpha[K], mu[K*D], q[K*D], l[K*L], x[D]), L = D(D-1)/2: the differentiated arguments are
// the four parameter arrays; x (data point) is R7 and held fixed per case. The scalar-return drivers take a
// flat argument list, so the arrays are flattened in the order alpha, mu, q, l (N = K + 2KD + KL arguments).
// Math: exp, log (arguments of log are sums of exp >= 1, since the max term contributes exp(0)), max.
// max is piecewise (tie -> first argument) in both the beta and the alpha logsumexp; the objective itself is
// smooth across a tie (the max cancels), but the adjoint routes through the selected arm, so ties are tested:
// hand-chosen points with all K rows identical (beta[0] == ... == beta[K-1] and alpha all equal, exact ties)
// go in V2/V3; V1 gets alpha[1] = alpha[0] +- 1e-3 with the other rows identical, which moves both beta[1]
// and alpha[1] by 1e-3 (~165h for h = eps^{1/3} * 1) off the tie on each side.
// Cases: D = 3, K = 2; D = 4, K = 3; D = 2, K = 1 (max loop empty, logsumexp of one term).

constexpr double gmm_x(int j) { return 0.1 + 0.4 * double(j + 1) * ((j % 2 == 0) ? 1.0 : -1.0); }   // in [-1.5, 1.5]

template <int D, int K>
struct gmm_loglik_case {
    static constexpr int L = D * (D - 1) / 2;
    static constexpr std::size_t N = std::size_t(K + 2 * K * D + K * L);

    // Forward on double / dual<double>: pack the flat arguments into the arrays, call.
    static constexpr auto f = [](auto... a) {
        static_assert(sizeof...(a) == N);
        using S = std::tuple_element_t<0, std::tuple<decltype(a)...>>;
        const std::array<S, N> all{a...};
        S alpha[K], mu[K * D], q[K * D], l[K * L], x[D];
        std::size_t n = 0;
        for (auto& v : alpha) v = all[n++];
        for (auto& v : mu) v = all[n++];
        for (auto& v : q) v = all[n++];
        for (auto& v : l) v = all[n++];
        for (int j = 0; j < D; ++j) x[j] = S(gmm_x(j));
        return gmm_loglik<D, K>(alpha, mu, q, l, x);
    };

    // Adjoint: the same packing on ad<double> (struct copies carry .v and .a both ways; test code only).
    static constexpr auto adj = [](auto&... a) {
        static_assert(sizeof...(a) == N + 1);
        aad::ad<double>* p[] = {&a...};
        aad::ad<double> alpha[K], mu[K * D], q[K * D], l[K * L];
        double x[D];
        std::size_t n = 0;
        for (auto& v : alpha) v = *p[n++];
        for (auto& v : mu) v = *p[n++];
        for (auto& v : q) v = *p[n++];
        for (auto& v : l) v = *p[n++];
        for (int j = 0; j < D; ++j) x[j] = gmm_x(j);
        gmm_loglik_adj<D, K>(alpha, mu, q, l, x, *p[N]);
        n = 0;
        for (auto& v : alpha) *p[n++] = v;
        for (auto& v : mu) *p[n++] = v;
        for (auto& v : q) *p[n++] = v;
        for (auto& v : l) *p[n++] = v;
    };

    // All K rows identical: alpha 0.3, mu row = (0.2, -0.4, 0.6, ...), q row 0.1*(j+1) - 0.2, l row 0.15*(t+1) - 0.3.
    static std::array<double, N> identical_rows(double alpha1_offset) {
        std::array<double, N> p{};
        std::size_t n = 0;
        for (int k = 0; k < K; ++k) p[n++] = 0.3;
        for (int k = 0; k < K; ++k)
            for (int j = 0; j < D; ++j) p[n++] = 0.2 * double(j + 1) * ((j % 2 == 0) ? 1.0 : -1.0);
        for (int k = 0; k < K; ++k)
            for (int j = 0; j < D; ++j) p[n++] = 0.1 * double(j + 1) - 0.2;
        for (int k = 0; k < K; ++k)
            for (int t = 0; t < L; ++t) p[n++] = 0.15 * double(t + 1) - 0.3;
        if (K >= 2) p[1] += alpha1_offset;
        return p;
    }

    static aad::verify::spec<N> make_spec(const char* name) {
        aad::verify::spec<N> s{name, {}, {}, {}};
        std::size_t n = 0;
        for (int i = 0; i < K; ++i) s.domain[n++] = {-1.0, 1.0};       // alpha
        for (int i = 0; i < K * D; ++i) s.domain[n++] = {-1.5, 1.5};   // mu
        for (int i = 0; i < K * D; ++i) s.domain[n++] = {-1.0, 1.0};   // q
        for (int i = 0; i < K * L; ++i) s.domain[n++] = {-1.0, 1.0};   // l
        if (K >= 2) {
            s.v1_points.push_back(identical_rows(1e-3));    // alpha[1], beta[1] above the tie
            s.v1_points.push_back(identical_rows(-1e-3));   // alpha[1], beta[1] below the tie
        }
        s.v23_points.push_back(identical_rows(0.0));        // exact ties in both max loops
        return s;
    }
};

using case_a = gmm_loglik_case<3, 2>;
using case_b = gmm_loglik_case<4, 3>;
using case_c = gmm_loglik_case<2, 1>;
static const auto spec_a = case_a::make_spec("gmm_loglik D3 K2");
static const auto spec_b = case_b::make_spec("gmm_loglik D4 K3");
static const auto spec_c = case_c::make_spec("gmm_loglik D2 K1");

TEST_CASE("V1 finite difference: gmm_loglik") {
    ::aad::verify::v1(spec_a, case_a::f, case_a::adj);
    ::aad::verify::v1(spec_b, case_b::f, case_b::adj);
    ::aad::verify::v1(spec_c, case_c::f, case_c::adj);
}
TEST_CASE("V2 dot-product: gmm_loglik") {
    ::aad::verify::v2(spec_a, case_a::f, case_a::adj);
    ::aad::verify::v2(spec_b, case_b::f, case_b::adj);
    ::aad::verify::v2(spec_c, case_c::f, case_c::adj);
}
TEST_CASE("V3 contract: gmm_loglik") {
    ::aad::verify::v3(spec_a, case_a::f, case_a::adj);
    ::aad::verify::v3(spec_b, case_b::f, case_b::adj);
    ::aad::verify::v3(spec_c, case_c::f, case_c::adj);
}
