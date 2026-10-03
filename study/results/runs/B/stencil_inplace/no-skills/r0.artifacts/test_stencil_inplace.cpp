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

// stencil_inplace<K, n>(u[n*n], west[n], east[n], south[n], north[n], f[n*n]): K in-place Gauss-Seidel sweeps.
// State function with an in-out array u (every cell read before it is written) and five pure-input arrays. The `_io`
// drivers take a flat argument list: u[0..n*n-1] (io mask true), then west, east, south, north (n each), then f
// (n*n); the pack below copies them into the C arrays for the call and back afterwards.
// Linear in every argument: no branches on values, no kinks, no domain constraints. Domains: u and the boundaries in
// [-1, 1], f in [-10, 10]. Hand-chosen points: the discrete solution for q(x, y) = x^2 + y^2 (f = 4, boundary from q;
// a fixed point of the sweep), the zero state with that boundary and source, and all-zero arguments.
// Cases: K = 3 on a 3x3 interior (every neighbour select both ways, the centre cell interior-only), K = 1 on 1x1
// (every neighbour from the boundary, one iteration of every loop), K = 4 on 4x4.

template <int K, int n>
struct stencil_case {
    static constexpr std::size_t NU = std::size_t(n * n);
    static constexpr std::size_t N = 2 * NU + 4 * std::size_t(n);

    // Pack the flat slots into the arrays, call, unpack (struct copies carry .v and .a both ways; test code only).
    template <class S, class... A>
    static void pack(S& a0, A&... a) {
        static_assert(sizeof...(a) + 1 == N);
        static_assert((std::is_same_v<S, A> && ...));
        S* p[N] = {&a0, &a...};
        S u[n * n], w[n], e[n], s[n], no[n], f[n * n];
        for (int k = 0; k < n * n; ++k) { u[k] = *p[k]; f[k] = *p[NU + 4 * n + k]; }
        for (int i = 0; i < n; ++i) {
            w[i] = *p[NU + i]; e[i] = *p[NU + n + i]; s[i] = *p[NU + 2 * n + i]; no[i] = *p[NU + 3 * n + i];
        }
        if constexpr (std::is_same_v<S, aad::ad<double>>) {
            stencil_inplace_adj<K, n>(u, w, e, s, no, f);
        } else {
            stencil_inplace<K, n>(u, w, e, s, no, f);
        }
        for (int k = 0; k < n * n; ++k) { *p[k] = u[k]; *p[NU + 4 * n + k] = f[k]; }
        for (int i = 0; i < n; ++i) {
            *p[NU + i] = w[i]; *p[NU + n + i] = e[i]; *p[NU + 2 * n + i] = s[i]; *p[NU + 3 * n + i] = no[i];
        }
    }

    // Flat arguments for q(x, y) = x^2 + y^2 at x = (c+1)h, y = (r+1)h; u_from_q false starts the state at zero.
    static std::array<double, N> quadratic(bool u_from_q) {
        const double h = 1.0 / (n + 1);
        auto q = [&](int r, int c) { const double x = (c + 1) * h, y = (r + 1) * h; return x * x + y * y; };
        std::array<double, N> a{};
        for (int k = 0; k < n * n; ++k) { a[std::size_t(k)] = u_from_q ? q(k / n, k % n) : 0.0; a[NU + 4 * n + k] = 4.0; }
        for (int i = 0; i < n; ++i) {
            a[NU + i] = q(i, -1); a[NU + n + i] = q(i, n); a[NU + 2 * n + i] = q(-1, i); a[NU + 3 * n + i] = q(n, i);
        }
        return a;
    }

    static aad::verify::io_spec<N> make_spec(const char* name) {
        aad::verify::io_spec<N> sp{name, {}, {}, {}, {}};
        for (std::size_t i = 0; i < N; ++i) {
            sp.io[i] = i < NU;
            sp.domain[i] = (i >= NU + 4 * n) ? aad::verify::range{-10.0, 10.0} : aad::verify::range{-1.0, 1.0};
        }
        sp.v1_points = {quadratic(true), quadratic(false)};
        sp.v23_points = {quadratic(true), quadratic(false), std::array<double, N>{}};
        return sp;
    }
};

using case_33 = stencil_case<3, 3>;
using case_11 = stencil_case<1, 1>;
using case_44 = stencil_case<4, 4>;
static const auto spec_33 = case_33::make_spec("stencil_inplace K3 n3");
static const auto spec_11 = case_11::make_spec("stencil_inplace K1 n1");
static const auto spec_44 = case_44::make_spec("stencil_inplace K4 n4");

static constexpr auto f_33 = [](auto&... a) { case_33::pack(a...); };
static constexpr auto f_11 = [](auto&... a) { case_11::pack(a...); };
static constexpr auto f_44 = [](auto&... a) { case_44::pack(a...); };

TEST_CASE("V1 finite difference: stencil_inplace") {
    ::aad::verify::v1_io(spec_33, f_33, f_33);
    ::aad::verify::v1_io(spec_11, f_11, f_11);
    ::aad::verify::v1_io(spec_44, f_44, f_44);
}
TEST_CASE("V2 dot-product: stencil_inplace") {
    ::aad::verify::v2_io(spec_33, f_33, f_33);
    ::aad::verify::v2_io(spec_11, f_11, f_11);
    ::aad::verify::v2_io(spec_44, f_44, f_44);
}
TEST_CASE("V3 contract: stencil_inplace") {
    ::aad::verify::v3_io(spec_33, f_33, f_33);
    ::aad::verify::v3_io(spec_11, f_11, f_11);
    ::aad::verify::v3_io(spec_44, f_44, f_44);
}
