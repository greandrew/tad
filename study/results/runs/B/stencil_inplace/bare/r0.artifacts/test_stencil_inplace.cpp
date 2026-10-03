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

// stencil_inplace<K, n>(u[n*n], west[n], east[n], south[n], north[n], f[n*n]): K in-place Gauss-Seidel sweeps of
// the 5-point Laplacian. State function: u is the in-out array, the boundary edges and f pure inputs. The `_io`
// drivers take a flat argument list: u[0..n*n-1] (io mask true), then west, east, south, north, f (io false); the
// pack below copies them into the C arrays for the call and back afterwards.
// The map is affine in every argument: no branches on values, no kinks, no domain constraints. Domains as in the
// primal test: u and the boundary in [-1, 1], f in [-10, 10].
// Hand-chosen points: the zero grid, and the discrete solution of Delta q = 4 for q = x^2 + y^2 (a fixed point of
// the sweep, since the 5-point Laplacian is exact on quadratics).
// Cases: 4 sweeps on a 4x4 grid (every neighbour kind at interior cells), 2 sweeps on 3x3, and 1 sweep on 1x1
// (every neighbour from the boundary, one iteration of every loop).

template <int K, int n>
struct stencil_case {
    static constexpr std::size_t NN = std::size_t(n) * std::size_t(n);
    static constexpr std::size_t N = 2 * NN + 4 * std::size_t(n);

    // Pack the flat slots into the arrays, call, unpack (struct copies carry .v and .a both ways; test code only).
    template <class S, class... A>
    static void pack(S& a0, A&... a) {
        static_assert(sizeof...(a) + 1 == N);
        static_assert((std::is_same_v<S, A> && ...));
        S* p[N] = {&a0, &a...};
        S u[n * n], w[n], e[n], s[n], no[n], f[n * n];
        for (int k = 0; k < n * n; ++k) { u[k] = *p[k]; f[k] = *p[NN + 4 * n + k]; }
        for (int i = 0; i < n; ++i) {
            w[i] = *p[NN + i];
            e[i] = *p[NN + n + i];
            s[i] = *p[NN + 2 * n + i];
            no[i] = *p[NN + 3 * n + i];
        }
        if constexpr (std::is_same_v<S, aad::ad<double>>) {
            stencil_inplace_adj<K, n>(u, w, e, s, no, f);
        } else {
            stencil_inplace<K, n>(u, w, e, s, no, f);
        }
        for (int k = 0; k < n * n; ++k) { *p[k] = u[k]; *p[NN + 4 * n + k] = f[k]; }
        for (int i = 0; i < n; ++i) {
            *p[NN + i] = w[i];
            *p[NN + n + i] = e[i];
            *p[NN + 2 * n + i] = s[i];
            *p[NN + 3 * n + i] = no[i];
        }
    }

    static constexpr auto fwd = [](auto&... a) { pack(a...); };   // double / long double / dual<...>
    static constexpr auto adj = [](auto&... a) { pack(a...); };   // ad<double>

    static std::array<double, N> quadratic() {
        std::array<double, N> x{};
        const double h = 1.0 / (n + 1);
        auto q = [&](int r, int c) { const double X = (c + 1) * h, Y = (r + 1) * h; return X * X + Y * Y; };
        for (int k = 0; k < n * n; ++k) { x[std::size_t(k)] = q(k / n, k % n); x[NN + 4 * n + k] = 4.0; }
        for (int i = 0; i < n; ++i) {
            x[NN + i] = q(i, -1);
            x[NN + n + i] = q(i, n);
            x[NN + 2 * n + i] = q(-1, i);
            x[NN + 3 * n + i] = q(n, i);
        }
        return x;
    }

    static aad::verify::io_spec<N> make_spec(const char* name) {
        aad::verify::io_spec<N> sp{name, {}, {}, {}, {}};
        for (std::size_t i = 0; i < N; ++i) {
            sp.io[i] = i < NN;
            sp.domain[i] = (i >= NN + 4 * std::size_t(n)) ? aad::verify::range{-10.0, 10.0}
                                                          : aad::verify::range{-1.0, 1.0};
        }
        sp.v1_points = {std::array<double, N>{}, quadratic()};
        sp.v23_points = {std::array<double, N>{}, quadratic()};
        return sp;
    }
};

using case_44 = stencil_case<4, 4>;
using case_23 = stencil_case<2, 3>;
using case_11 = stencil_case<1, 1>;
static const auto spec_44 = case_44::make_spec("stencil_inplace K4 n4");
static const auto spec_23 = case_23::make_spec("stencil_inplace K2 n3");
static const auto spec_11 = case_11::make_spec("stencil_inplace K1 n1");

TEST_CASE("V1 finite difference: stencil_inplace") {
    ::aad::verify::v1_io(spec_44, case_44::fwd, case_44::adj);
    ::aad::verify::v1_io(spec_23, case_23::fwd, case_23::adj);
    ::aad::verify::v1_io(spec_11, case_11::fwd, case_11::adj);
}
TEST_CASE("V2 dot-product: stencil_inplace") {
    ::aad::verify::v2_io(spec_44, case_44::fwd, case_44::adj);
    ::aad::verify::v2_io(spec_23, case_23::fwd, case_23::adj);
    ::aad::verify::v2_io(spec_11, case_11::fwd, case_11::adj);
}
TEST_CASE("V3 contract: stencil_inplace") {
    ::aad::verify::v3_io(spec_44, case_44::fwd, case_44::adj);
    ::aad::verify::v3_io(spec_23, case_23::fwd, case_23::adj);
    ::aad::verify::v3_io(spec_11, case_11::fwd, case_11::adj);
}
