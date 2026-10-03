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

// stencil_inplace<K, n>(u[n*n], west[n], east[n], south[n], north[n], f[n*n]): K in-place Gauss-Seidel sweeps of the
// 5-point Laplacian. State function: u is an array of in-out slots, the four boundary edges and f are pure inputs.
// The `_io` drivers take a flat argument list: slots 0..n*n-1 are u (io mask true), then west, east, south, north
// (n each), then f (n*n); the pack helper below rebuilds the C arrays for the call and unpacks afterwards.
// The function is linear in every argument: the only selects are on the cell indices (boundary vs interior
// neighbour), never on values, so there are no kinks and no domain constraints. Domain: u and the edges in [-1, 1],
// f in [-10, 10] (h^2 f is then comparable to the neighbour values). Hand-chosen points (V1 and V2/V3): a pure
// boundary problem (west edge 1, everything else 0) and a Poisson problem (u = 0.5 checkerboard, edges 0, f = 8);
// V2/V3 also the zero point. Indices are not parameters, so there is no aliasing case.
// Cases: K = 3 on a 3x3 grid, K = 2 on a 4x4 grid, and the smallest instantiation K = 1, n = 1 (every neighbour
// read from the boundary, one iteration of every loop).

template <int K, int n>
struct stencil_case {
    static constexpr std::size_t N = std::size_t(2 * n * n + 4 * n);

    // Pack the flat slots into the six arrays, call, unpack (struct copies carry .v and .a both ways; test code only).
    template <class S, class... A>
    static void pack(S& a0, A&... a) {
        static_assert(sizeof...(a) + 1 == N);
        static_assert((std::is_same_v<S, A> && ...));
        S* p[N] = {&a0, &a...};
        S u[n * n];
        S west[n];
        S east[n];
        S south[n];
        S north[n];
        S f[n * n];
        for (int i = 0; i < n * n; ++i) u[i] = *p[i];
        for (int i = 0; i < n; ++i) {
            west[i] = *p[n * n + i];
            east[i] = *p[n * n + n + i];
            south[i] = *p[n * n + 2 * n + i];
            north[i] = *p[n * n + 3 * n + i];
        }
        for (int i = 0; i < n * n; ++i) f[i] = *p[n * n + 4 * n + i];
        if constexpr (std::is_same_v<S, aad::ad<double>>) {
            stencil_inplace_adj<K, n>(u, west, east, south, north, f);
        } else {
            stencil_inplace<K, n>(u, west, east, south, north, f);
        }
        for (int i = 0; i < n * n; ++i) *p[i] = u[i];
        for (int i = 0; i < n; ++i) {
            *p[n * n + i] = west[i];
            *p[n * n + n + i] = east[i];
            *p[n * n + 2 * n + i] = south[i];
            *p[n * n + 3 * n + i] = north[i];
        }
        for (int i = 0; i < n * n; ++i) *p[n * n + 4 * n + i] = f[i];
    }

    static constexpr auto fwd = [](auto&... a) { pack(a...); };   // double / dual<double>
    static constexpr auto adj = [](auto&... a) { pack(a...); };   // ad<double>

    static aad::verify::io_spec<N> make_spec(const char* name) {
        aad::verify::io_spec<N> s{name, {}, {}, {}, {}};
        std::array<double, N> boundary{};   // west edge 1, all else 0
        std::array<double, N> poisson{};    // u = 0.5 checkerboard, edges 0, f = 8
        for (std::size_t i = 0; i < N; ++i) {
            const bool in_u = i < std::size_t(n * n);
            const bool in_f = i >= std::size_t(n * n + 4 * n);
            s.io[i] = in_u;
            s.domain[i] = in_f ? aad::verify::range{-10.0, 10.0} : aad::verify::range{-1.0, 1.0};
            if (i >= std::size_t(n * n) && i < std::size_t(n * n + n)) boundary[i] = 1.0;
            if (in_u) poisson[i] = (i % 2 == 0) ? 0.5 : -0.5;
            if (in_f) poisson[i] = 8.0;
        }
        s.v1_points = {boundary, poisson};
        s.v23_points = {boundary, poisson, std::array<double, N>{}};
        return s;
    }
};

using case_33 = stencil_case<3, 3>;
using case_24 = stencil_case<2, 4>;
using case_11 = stencil_case<1, 1>;
static const auto spec_33 = case_33::make_spec("stencil_inplace K3 n3");
static const auto spec_24 = case_24::make_spec("stencil_inplace K2 n4");
static const auto spec_11 = case_11::make_spec("stencil_inplace K1 n1");

TEST_CASE("V1 finite difference: stencil_inplace") {
    ::aad::verify::v1_io(spec_33, case_33::fwd, case_33::adj);
    ::aad::verify::v1_io(spec_24, case_24::fwd, case_24::adj);
    ::aad::verify::v1_io(spec_11, case_11::fwd, case_11::adj);
}
TEST_CASE("V2 dot-product: stencil_inplace") {
    ::aad::verify::v2_io(spec_33, case_33::fwd, case_33::adj);
    ::aad::verify::v2_io(spec_24, case_24::fwd, case_24::adj);
    ::aad::verify::v2_io(spec_11, case_11::fwd, case_11::adj);
}
TEST_CASE("V3 contract: stencil_inplace") {
    ::aad::verify::v3_io(spec_33, case_33::fwd, case_33::adj);
    ::aad::verify::v3_io(spec_24, case_24::fwd, case_24::adj);
    ::aad::verify::v3_io(spec_11, case_11::fwd, case_11::adj);
}
