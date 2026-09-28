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

// stencil_inplace<K, n>(u[n*n], west[n], east[n], south[n], north[n], f[n*n]): a state function. The `_io` drivers
// take a flat argument list: slots 0 .. n*n-1 are the in-out grid u (io mask true), then west, east, south, north
// (n each) and f (n*n), all pure inputs; the lambdas pack them into C arrays and unpack afterwards.
// The function is linear in all arguments and its only selects test the control integers r, c (grid edges), so it
// has no value branches and no kinks: every point is valid for V1, V2 and V3 alike.
// Domain: grid and boundary values in [-1, 1], right-hand side f in [-10, 10] (h2 * f comparable to the stencil sum).
// Hand-chosen points: the zero state; the discrete harmonic fixed point (u = boundaries = 1, f = 0: every sweep
// returns 1); a hot west wall with a unit source (u = 0, west = 1, rest 0, f = 1).
// Cases: K = 3 sweeps on n = 4 (interior cells with all four neighbours in the grid), K = 2 on n = 3, and the
// smallest instantiation K = 1, n = 1 (every neighbour read from the boundary).

template <int K, int n>
struct stencil_inplace_case {
    static constexpr std::size_t NN = std::size_t(n * n);
    static constexpr std::size_t N = 2 * NN + 4 * std::size_t(n);

    // Forward on double / long double / dual<double>: pack the flat slots into the arrays, call, unpack u.
    static constexpr auto f = [](auto& a0, auto&... rest) {
        static_assert(sizeof...(rest) + 1 == N);
        using S = std::remove_reference_t<decltype(a0)>;
        S* p[N] = {&a0, &rest...};
        S u[n * n], w[n], e[n], s[n], no[n], rhs[n * n];
        for (int i = 0; i < n * n; ++i) u[i] = *p[i];
        for (int i = 0; i < n; ++i) w[i] = *p[NN + i];
        for (int i = 0; i < n; ++i) e[i] = *p[NN + n + i];
        for (int i = 0; i < n; ++i) s[i] = *p[NN + 2 * n + i];
        for (int i = 0; i < n; ++i) no[i] = *p[NN + 3 * n + i];
        for (int i = 0; i < n * n; ++i) rhs[i] = *p[NN + 4 * n + i];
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
        for (int i = 0; i < n; ++i) w[i] = *p[NN + i];
        for (int i = 0; i < n; ++i) e[i] = *p[NN + n + i];
        for (int i = 0; i < n; ++i) s[i] = *p[NN + 2 * n + i];
        for (int i = 0; i < n; ++i) no[i] = *p[NN + 3 * n + i];
        for (int i = 0; i < n * n; ++i) rhs[i] = *p[NN + 4 * n + i];
        stencil_inplace_adj<K, n>(u, w, e, s, no, rhs);
        for (int i = 0; i < n * n; ++i) *p[i] = u[i];
        for (int i = 0; i < n; ++i) *p[NN + i] = w[i];
        for (int i = 0; i < n; ++i) *p[NN + n + i] = e[i];
        for (int i = 0; i < n; ++i) *p[NN + 2 * n + i] = s[i];
        for (int i = 0; i < n; ++i) *p[NN + 3 * n + i] = no[i];
        for (int i = 0; i < n * n; ++i) *p[NN + 4 * n + i] = rhs[i];
    };

    // Flat point: grid value, the four boundary values, right-hand side value.
    static std::array<double, N> point(double uv, double wv, double ev, double sv, double nv, double fv) {
        std::array<double, N> x{};
        for (std::size_t i = 0; i < NN; ++i) x[i] = uv;
        for (std::size_t i = 0; i < std::size_t(n); ++i) {
            x[NN + i] = wv;
            x[NN + n + i] = ev;
            x[NN + 2 * n + i] = sv;
            x[NN + 3 * n + i] = nv;
        }
        for (std::size_t i = 0; i < NN; ++i) x[NN + 4 * n + i] = fv;
        return x;
    }

    static aad::verify::io_spec<N> make_spec(const char* name) {
        aad::verify::io_spec<N> sp{name, {}, {}, {}, {}};
        for (std::size_t i = 0; i < N; ++i) {
            sp.io[i] = i < NN;
            sp.domain[i] = (i < NN + 4 * std::size_t(n)) ? aad::verify::range{-1.0, 1.0} : aad::verify::range{-10.0, 10.0};
        }
        const std::array<double, N> zero = point(0, 0, 0, 0, 0, 0);
        const std::array<double, N> harmonic = point(1, 1, 1, 1, 1, 0);
        const std::array<double, N> hot_west = point(0, 1, 0, 0, 0, 1);
        sp.v1_points = {zero, harmonic, hot_west};
        sp.v23_points = {zero, harmonic, hot_west};
        return sp;
    }
};

using case_a = stencil_inplace_case<3, 4>;
using case_b = stencil_inplace_case<2, 3>;
using case_c = stencil_inplace_case<1, 1>;
static const auto spec_a = case_a::make_spec("stencil_inplace K3 n4");
static const auto spec_b = case_b::make_spec("stencil_inplace K2 n3");
static const auto spec_c = case_c::make_spec("stencil_inplace K1 n1");

TEST_CASE("V1 finite difference: stencil_inplace") {
    ::aad::verify::v1_io(spec_a, case_a::f, case_a::adj);
    ::aad::verify::v1_io(spec_b, case_b::f, case_b::adj);
    ::aad::verify::v1_io(spec_c, case_c::f, case_c::adj);
}
TEST_CASE("V2 dot-product: stencil_inplace") {
    ::aad::verify::v2_io(spec_a, case_a::f, case_a::adj);
    ::aad::verify::v2_io(spec_b, case_b::f, case_b::adj);
    ::aad::verify::v2_io(spec_c, case_c::f, case_c::adj);
}
TEST_CASE("V3 contract: stencil_inplace") {
    ::aad::verify::v3_io(spec_a, case_a::f, case_a::adj);
    ::aad::verify::v3_io(spec_b, case_b::f, case_b::adj);
    ::aad::verify::v3_io(spec_c, case_c::f, case_c::adj);
}
