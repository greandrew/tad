// tests/adjoint/test_stencil_inplace.cpp — V1/V2/V3 for stencil_inplace (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierB/stencil_inplace.hpp"
#include "src/adjoint/stencil_inplace_adj.hpp"

#include <array>
#include <cstddef>
#include <type_traits>

// stencil_inplace<K, n>(u[n*n], west[n], east[n], south[n], north[n], f[n*n]): a state function. The `_io` drivers take
// a flat argument list: arguments 0 .. n*n-1 are the in-out grid u (io mask true), then west, east, south, north (n
// each) and f (n*n), all pure inputs; the lambdas pack them into C arrays for the call and unpack afterwards.
// The function is linear in every argument and has no value-dependent branch (the neighbour selects depend on the
// cell indices only), so there is no kink: the domains only set magnitudes (grid and boundaries in [-2, 2],
// right-hand side in [-20, 20] so that h^2 f is comparable with u). Hand points: the zero state, a constant state
// with f = 0 (a fixed point of the sweep), and a checkerboard; they go in V1 and V2/V3 alike.
// Indices are not parameters, so there is no aliasing case. Cases: <3,3>, <2,4>, <4,2> and the smallest <1,1>
// (every neighbour on the boundary, one iteration of every loop).

template <int K, int n>
struct stencil_inplace_case {
    static constexpr std::size_t NU = std::size_t(n * n);
    static constexpr std::size_t N = 2 * NU + 4 * std::size_t(n);

    // Forward on double / dual<double> / long double: pack the flat slots into the array parameters, call, unpack u.
    static constexpr auto f = [](auto& a0, auto&... rest) {
        static_assert(sizeof...(rest) + 1 == N);
        using S = std::remove_reference_t<decltype(a0)>;
        S* p[N] = {&a0, &rest...};
        S u[n * n], w[n], e[n], s[n], no[n], rhs[n * n];
        for (int i = 0; i < n * n; ++i) u[i] = *p[i];
        for (int i = 0; i < n; ++i) w[i] = *p[NU + i];
        for (int i = 0; i < n; ++i) e[i] = *p[NU + n + i];
        for (int i = 0; i < n; ++i) s[i] = *p[NU + 2 * n + i];
        for (int i = 0; i < n; ++i) no[i] = *p[NU + 3 * n + i];
        for (int i = 0; i < n * n; ++i) rhs[i] = *p[NU + 4 * n + i];
        stencil_inplace<K, n>(u, w, e, s, no, rhs);
        for (int i = 0; i < n * n; ++i) *p[i] = u[i];
    };

    // Adjoint: the same packing on ad<double> (struct copies carry .v and .a both ways; test code only).
    static constexpr auto adj = [](aad::ad<double>& a0, auto&... rest) {
        static_assert(sizeof...(rest) + 1 == N);
        static_assert((std::is_same_v<std::remove_reference_t<decltype(rest)>, aad::ad<double>> && ...));
        aad::ad<double>* p[N] = {&a0, &rest...};
        aad::ad<double> u[n * n], w[n], e[n], s[n], no[n], rhs[n * n];
        for (int i = 0; i < n * n; ++i) u[i] = *p[i];
        for (int i = 0; i < n; ++i) w[i] = *p[NU + i];
        for (int i = 0; i < n; ++i) e[i] = *p[NU + n + i];
        for (int i = 0; i < n; ++i) s[i] = *p[NU + 2 * n + i];
        for (int i = 0; i < n; ++i) no[i] = *p[NU + 3 * n + i];
        for (int i = 0; i < n * n; ++i) rhs[i] = *p[NU + 4 * n + i];
        stencil_inplace_adj<K, n>(u, w, e, s, no, rhs);
        for (int i = 0; i < n * n; ++i) *p[i] = u[i];
        for (int i = 0; i < n; ++i) *p[NU + i] = w[i];
        for (int i = 0; i < n; ++i) *p[NU + n + i] = e[i];
        for (int i = 0; i < n; ++i) *p[NU + 2 * n + i] = s[i];
        for (int i = 0; i < n; ++i) *p[NU + 3 * n + i] = no[i];
        for (int i = 0; i < n * n; ++i) *p[NU + 4 * n + i] = rhs[i];
    };

    static aad::verify::io_spec<N> make_spec(const char* name) {
        aad::verify::io_spec<N> sp{name, {}, {}, {}, {}};
        for (std::size_t i = 0; i < N; ++i) {
            sp.io[i] = i < NU;
            sp.domain[i] = (i < NU + 4 * std::size_t(n)) ? aad::verify::range{-2.0, 2.0} : aad::verify::range{-20.0, 20.0};
        }
        std::array<double, N> zero{};
        std::array<double, N> fixed{};   // u = boundaries = 1, f = 0: the sweep's fixed point
        for (std::size_t i = 0; i < NU + 4 * std::size_t(n); ++i) fixed[i] = 1.0;
        std::array<double, N> checker{};
        for (std::size_t i = 0; i < N; ++i) checker[i] = (i % 2 == 0) ? 1.5 : -1.5;
        for (std::size_t i = NU + 4 * std::size_t(n); i < N; ++i) checker[i] *= 10.0;
        sp.v1_points = {zero, fixed, checker};
        sp.v23_points = {zero, fixed, checker};
        return sp;
    }
};

using case_33 = stencil_inplace_case<3, 3>;
using case_24 = stencil_inplace_case<2, 4>;
using case_42 = stencil_inplace_case<4, 2>;
using case_11 = stencil_inplace_case<1, 1>;
static const auto spec_33 = case_33::make_spec("stencil_inplace K3 n3");
static const auto spec_24 = case_24::make_spec("stencil_inplace K2 n4");
static const auto spec_42 = case_42::make_spec("stencil_inplace K4 n2");
static const auto spec_11 = case_11::make_spec("stencil_inplace K1 n1");

TEST_CASE("V1 finite difference: stencil_inplace") {
    ::aad::verify::v1_io(spec_33, case_33::f, case_33::adj);
    ::aad::verify::v1_io(spec_24, case_24::f, case_24::adj);
    ::aad::verify::v1_io(spec_42, case_42::f, case_42::adj);
    ::aad::verify::v1_io(spec_11, case_11::f, case_11::adj);
}
TEST_CASE("V2 dot-product: stencil_inplace") {
    ::aad::verify::v2_io(spec_33, case_33::f, case_33::adj);
    ::aad::verify::v2_io(spec_24, case_24::f, case_24::adj);
    ::aad::verify::v2_io(spec_42, case_42::f, case_42::adj);
    ::aad::verify::v2_io(spec_11, case_11::f, case_11::adj);
}
TEST_CASE("V3 contract: stencil_inplace") {
    ::aad::verify::v3_io(spec_33, case_33::f, case_33::adj);
    ::aad::verify::v3_io(spec_24, case_24::f, case_24::adj);
    ::aad::verify::v3_io(spec_42, case_42::f, case_42::adj);
    ::aad::verify::v3_io(spec_11, case_11::f, case_11::adj);
}
