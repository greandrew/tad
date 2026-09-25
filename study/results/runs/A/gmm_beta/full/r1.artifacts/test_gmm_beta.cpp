// tests/adjoint/test_gmm_beta.cpp — V1/V2/V3 for gmm_beta (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/gradbench/gmm_beta.hpp"
#include "src/adjoint/gmm_beta_adj.hpp"

#include <array>
#include <type_traits>

// gmm_beta<D, K>(k, alpha[K], mu[K*D], q[K*D], l[K*L], x[D]) with D = 3, K = 2, L = 3. The drivers take a
// flat list of differentiated scalars, so the four parameter arrays are flattened: arguments 0-1 alpha,
// 2-7 mu, 8-13 q, 14-19 l (20 inputs). k (index) and x (data) are R7: not differentiated, fixed per test
// below. The index k is the only index parameter and there is no pair of indices that could alias; both
// k = 0 and k = K - 1 are tested (the row-k offsets of mu, q and l differ), and V1 checks that the
// other row's parameters get a zero adjoint.
// Smooth on the whole domain: no branches, no kinks; exp(q) with q in [-1, 1] stays in [0.37, 2.7].
// Hand-chosen points: all parameters zero (Q = I, d = x), and the extreme corner (q = 1 so the diagonal is
// largest, mu and l at the domain ends); all serve as V1 and V2/V3 points.
namespace {
constexpr int gD = 3;
constexpr int gK = 2;
constexpr int gL = gD * (gD - 1) / 2;
constexpr int gN = gK + 2 * gK * gD + gK * gL;
constexpr double gx[gD] = {0.7, -1.3, 0.4};

aad::verify::spec<gN> make_spec(const char* name) {
    aad::verify::spec<gN> s{name, {}, {}, {}};
    for (int i = 0; i < gK; ++i) s.domain[i] = {-1.0, 1.0};                               // alpha
    for (int i = gK; i < gK + gK * gD; ++i) s.domain[i] = {-2.0, 2.0};                    // mu
    for (int i = gK + gK * gD; i < gK + 2 * gK * gD; ++i) s.domain[i] = {-1.0, 1.0};      // q
    for (int i = gK + 2 * gK * gD; i < gN; ++i) s.domain[i] = {-1.0, 1.0};                // l
    std::array<double, gN> zero{};
    std::array<double, gN> corner{};
    for (int i = 0; i < gK; ++i) corner[i] = 1.0;
    for (int i = gK; i < gK + gK * gD; ++i) corner[i] = (i % 2 == 0) ? 2.0 : -2.0;
    for (int i = gK + gK * gD; i < gK + 2 * gK * gD; ++i) corner[i] = 1.0;
    for (int i = gK + 2 * gK * gD; i < gN; ++i) corner[i] = (i % 2 == 0) ? -1.0 : 1.0;
    s.v1_points  = {zero, corner};
    s.v23_points = {zero, corner};
    return s;
}

const aad::verify::spec<gN> spec_k0 = make_spec("gmm_beta_k0");
const aad::verify::spec<gN> spec_k1 = make_spec("gmm_beta_k1");

// Forward on double / dual<double>: unpack the flat arguments into the parameter arrays.
struct gmm_beta_flat {
    int k;
    template <class... A>
    auto operator()(A... a) const {
        static_assert(sizeof...(a) == gN);
        using S = std::common_type_t<A...>;
        const S v[gN] = {a...};
        S alpha[gK], mu[gK * gD], q[gK * gD], l[gK * gL], x[gD];
        int p = 0;
        for (auto& e : alpha) e = v[p++];
        for (auto& e : mu) e = v[p++];
        for (auto& e : q) e = v[p++];
        for (auto& e : l) e = v[p++];
        for (int j = 0; j < gD; ++j) x[j] = S(gx[j]);
        return gmm_beta<gD, gK>(k, alpha, mu, q, l, x);
    }
};

// Adjoint: the same packing on ad<double> (struct copies carry .v and .a both ways; test code only).
// The last argument is the output.
struct gmm_beta_adj_flat {
    int k;
    template <class... A>
    void operator()(A&... a) const {
        static_assert(sizeof...(a) == gN + 1);
        aad::ad<double>* v[gN + 1] = {&a...};
        aad::ad<double> alpha[gK], mu[gK * gD], q[gK * gD], l[gK * gL];
        int p = 0;
        for (auto& e : alpha) e = *v[p++];
        for (auto& e : mu) e = *v[p++];
        for (auto& e : q) e = *v[p++];
        for (auto& e : l) e = *v[p++];
        gmm_beta_adj<gD, gK>(k, alpha, mu, q, l, gx, *v[gN]);
        p = 0;
        for (auto& e : alpha) *v[p++] = e;
        for (auto& e : mu) *v[p++] = e;
        for (auto& e : q) *v[p++] = e;
        for (auto& e : l) *v[p++] = e;
    }
};
}  // namespace

TEST_CASE("V1 finite difference: gmm_beta (k = 0)") { ::aad::verify::v1(spec_k0, gmm_beta_flat{0}, gmm_beta_adj_flat{0}); }
TEST_CASE("V2 dot-product: gmm_beta (k = 0)") { ::aad::verify::v2(spec_k0, gmm_beta_flat{0}, gmm_beta_adj_flat{0}); }
TEST_CASE("V3 contract: gmm_beta (k = 0)") { ::aad::verify::v3(spec_k0, gmm_beta_flat{0}, gmm_beta_adj_flat{0}); }
TEST_CASE("V1 finite difference: gmm_beta (k = K-1)") { ::aad::verify::v1(spec_k1, gmm_beta_flat{gK - 1}, gmm_beta_adj_flat{gK - 1}); }
TEST_CASE("V2 dot-product: gmm_beta (k = K-1)") { ::aad::verify::v2(spec_k1, gmm_beta_flat{gK - 1}, gmm_beta_adj_flat{gK - 1}); }
TEST_CASE("V3 contract: gmm_beta (k = K-1)") { ::aad::verify::v3(spec_k1, gmm_beta_flat{gK - 1}, gmm_beta_adj_flat{gK - 1}); }
