// tests/adjoint/test_stencil_inplace.cpp — V1/V2/V3 for stencil_inplace (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierB/stencil_inplace.hpp"
#include "src/adjoint/stencil_inplace_adj.hpp"

#include <array>
#include <cmath>
#include <cstddef>
#include <type_traits>

// stencil_inplace<K, n>(u[n*n], west[n], east[n], south[n], north[n], f[n*n]): a state function. The `_io` drivers
// take a flat argument list: u (n*n in-out slots, io mask true), then west, east, south, north (n each) and f (n*n),
// all pure inputs. The lambdas pack them into C arrays for the call and unpack afterwards.
// The template parameters K and n prevent AAD_VERIFY_ADJOINT_IO (it pastes NAME##_adj), so the drivers are called
// directly with wrapper lambdas.
// The function is linear in every argument; its branches select a neighbour by loop index only (c > 0, c < n-1,
// r > 0, r < n-1), never by value, so there are no kinks and every point takes the same path. Domain: u and the
// boundaries in [-1, 1], f in [-5, 5]. Hand-chosen points: a smooth profile (V1 and V2/V3) and the zero state (V2/V3).
// Instantiations: K=1, n=1 (every neighbour is a boundary: only the else arms), K=3, n=3 and K=5, n=4 (both arms).

template <int K, int n>
struct stencil_inplace_case {
    static constexpr std::size_t N = std::size_t(2 * n * n + 4 * n);

    // Forward on double / long double / dual: pack the flat slots into the array parameters, call, unpack u.
    static constexpr auto f = [](auto& a0, auto&... rest) {
        static_assert(sizeof...(rest) + 1 == N);
        using S = std::remove_reference_t<decltype(a0)>;
        S* p[N] = {&a0, &rest...};
        S u[n * n], west[n], east[n], south[n], north[n], rhs[n * n];
        for (int i = 0; i < n * n; ++i) u[i] = *p[i];
        for (int i = 0; i < n; ++i) west[i] = *p[n * n + i];
        for (int i = 0; i < n; ++i) east[i] = *p[n * n + n + i];
        for (int i = 0; i < n; ++i) south[i] = *p[n * n + 2 * n + i];
        for (int i = 0; i < n; ++i) north[i] = *p[n * n + 3 * n + i];
        for (int i = 0; i < n * n; ++i) rhs[i] = *p[n * n + 4 * n + i];
        stencil_inplace<K, n>(u, west, east, south, north, rhs);
        for (int i = 0; i < n * n; ++i) *p[i] = u[i];
    };

    // Adjoint: the same packing on ad<double> (struct copies carry .v and .a both ways; test code only).
    static constexpr auto adj = [](aad::ad<double>& a0, auto&... rest) {
        static_assert(sizeof...(rest) + 1 == N);
        static_assert((std::is_same_v<std::remove_reference_t<decltype(rest)>, aad::ad<double>> && ...));
        aad::ad<double>* p[N] = {&a0, &rest...};
        aad::ad<double> u[n * n], west[n], east[n], south[n], north[n], rhs[n * n];
        for (int i = 0; i < n * n; ++i) u[i] = *p[i];
        for (int i = 0; i < n; ++i) west[i] = *p[n * n + i];
        for (int i = 0; i < n; ++i) east[i] = *p[n * n + n + i];
        for (int i = 0; i < n; ++i) south[i] = *p[n * n + 2 * n + i];
        for (int i = 0; i < n; ++i) north[i] = *p[n * n + 3 * n + i];
        for (int i = 0; i < n * n; ++i) rhs[i] = *p[n * n + 4 * n + i];
        stencil_inplace_adj<K, n>(u, west, east, south, north, rhs);
        for (int i = 0; i < n * n; ++i) *p[i] = u[i];
        for (int i = 0; i < n; ++i) *p[n * n + i] = west[i];
        for (int i = 0; i < n; ++i) *p[n * n + n + i] = east[i];
        for (int i = 0; i < n; ++i) *p[n * n + 2 * n + i] = south[i];
        for (int i = 0; i < n; ++i) *p[n * n + 3 * n + i] = north[i];
        for (int i = 0; i < n * n; ++i) *p[n * n + 4 * n + i] = rhs[i];
    };

    // Smooth profile: u a product of sines, boundaries a mix of signs, f a constant source.
    static std::array<double, N> profile() {
        std::array<double, N> x{};
        for (int r = 0; r < n; ++r)
            for (int c = 0; c < n; ++c) x[std::size_t(r * n + c)] = 0.8 * std::sin(1.3 * (r + 1)) * std::cos(0.7 * (c + 1));
        for (int i = 0; i < n; ++i) {
            x[std::size_t(n * n + i)] = 0.5;
            x[std::size_t(n * n + n + i)] = -0.3;
            x[std::size_t(n * n + 2 * n + i)] = 0.9 * std::sin(0.5 * (i + 1));
            x[std::size_t(n * n + 3 * n + i)] = -0.6 + 0.1 * i;
        }
        for (int i = 0; i < n * n; ++i) x[std::size_t(n * n + 4 * n + i)] = 2.0;
        return x;
    }

    static aad::verify::io_spec<N> make_spec(const char* name) {
        aad::verify::io_spec<N> s{name, {}, {}, {}, {}};
        for (std::size_t i = 0; i < N; ++i) {
            s.io[i] = (i < std::size_t(n * n));
            s.domain[i] = (i < std::size_t(n * n + 4 * n)) ? aad::verify::range{-1.0, 1.0} : aad::verify::range{-5.0, 5.0};
        }
        s.v1_points.push_back(profile());
        s.v23_points.push_back(profile());
        s.v23_points.push_back(std::array<double, N>{});
        return s;
    }
};

using case_1_1 = stencil_inplace_case<1, 1>;
using case_3_3 = stencil_inplace_case<3, 3>;
using case_5_4 = stencil_inplace_case<5, 4>;
static const auto spec_1_1 = case_1_1::make_spec("stencil_inplace K1 n1");
static const auto spec_3_3 = case_3_3::make_spec("stencil_inplace K3 n3");
static const auto spec_5_4 = case_5_4::make_spec("stencil_inplace K5 n4");

TEST_CASE("V1 finite difference: stencil_inplace") {
    ::aad::verify::v1_io(spec_1_1, case_1_1::f, case_1_1::adj);
    ::aad::verify::v1_io(spec_3_3, case_3_3::f, case_3_3::adj);
    ::aad::verify::v1_io(spec_5_4, case_5_4::f, case_5_4::adj);
}
TEST_CASE("V2 dot-product: stencil_inplace") {
    ::aad::verify::v2_io(spec_1_1, case_1_1::f, case_1_1::adj);
    ::aad::verify::v2_io(spec_3_3, case_3_3::f, case_3_3::adj);
    ::aad::verify::v2_io(spec_5_4, case_5_4::f, case_5_4::adj);
}
TEST_CASE("V3 contract: stencil_inplace") {
    ::aad::verify::v3_io(spec_1_1, case_1_1::f, case_1_1::adj);
    ::aad::verify::v3_io(spec_3_3, case_3_3::f, case_3_3::adj);
    ::aad::verify::v3_io(spec_5_4, case_5_4::f, case_5_4::adj);
}
