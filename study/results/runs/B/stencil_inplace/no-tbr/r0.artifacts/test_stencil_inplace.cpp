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
// 5-point Laplacian. State function: the `_io` drivers take a flat argument list, u (in-out, mask true) first, then
// west, east, south, north, f (pure inputs); the pack below moves them into the C arrays and back.
// The function is linear in all arguments: no branches on values, no kinks, no domain constraints. Domain [-1, 1]
// for every argument. Hand-chosen points: zero initial guess with unit boundaries and f = 0 (relaxation towards the
// harmonic solution 1), and a mixed-sign state with a nonzero right-hand side. Cases: K = 2 on a 3x3 interior,
// K = 3 on a 4x4 interior, and K = 1 on a 1x1 interior (one iteration of every loop, every neighbour a boundary).
// No index parameters, so no aliasing case.

namespace {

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
        S u[n * n];
        S west[n];
        S east[n];
        S south[n];
        S north[n];
        S f[n * n];
        for (int i = 0; i < n * n; ++i) u[i] = *p[i];
        for (int i = 0; i < n; ++i) {
            west[i] = *p[NU + i];
            east[i] = *p[NU + n + i];
            south[i] = *p[NU + 2 * n + i];
            north[i] = *p[NU + 3 * n + i];
        }
        for (int i = 0; i < n * n; ++i) f[i] = *p[NU + 4 * n + i];
        if constexpr (std::is_same_v<S, aad::ad<double>>) {
            stencil_inplace_adj<K, n>(u, west, east, south, north, f);
        } else {
            stencil_inplace<K, n>(u, west, east, south, north, f);
        }
        for (int i = 0; i < n * n; ++i) *p[i] = u[i];
        for (int i = 0; i < n; ++i) {
            *p[NU + i] = west[i];
            *p[NU + n + i] = east[i];
            *p[NU + 2 * n + i] = south[i];
            *p[NU + 3 * n + i] = north[i];
        }
        for (int i = 0; i < n * n; ++i) *p[NU + 4 * n + i] = f[i];
    }

    static constexpr auto fwd = [](auto&... a) { pack(a...); };   // double / long double / dual<double>
    static constexpr auto adj = [](auto&... a) { pack(a...); };   // ad<double>

    static aad::verify::io_spec<N> make_spec(const char* name) {
        aad::verify::io_spec<N> s{name, {}, {}, {}, {}};
        for (std::size_t i = 0; i < N; ++i) {
            s.io[i] = (i < NU);
            s.domain[i] = {-1.0, 1.0};
        }
        // zero initial guess, unit boundaries, f = 0
        std::array<double, N> harmonic{};
        for (std::size_t i = NU; i < NU + 4 * std::size_t(n); ++i) harmonic[i] = 1.0;
        // mixed-sign state, boundaries and right-hand side
        std::array<double, N> mixed{};
        for (std::size_t i = 0; i < N; ++i) mixed[i] = ((i % 3 == 0) ? -0.7 : 0.4) + 0.05 * double(i % 5);
        s.v1_points = {harmonic, mixed};
        s.v23_points = {harmonic, mixed, std::array<double, N>{}};
        return s;
    }
};

using case_a = stencil_case<2, 3>;
using case_b = stencil_case<3, 4>;
using case_c = stencil_case<1, 1>;
const auto spec_a = case_a::make_spec("stencil_inplace K2 n3");
const auto spec_b = case_b::make_spec("stencil_inplace K3 n4");
const auto spec_c = case_c::make_spec("stencil_inplace K1 n1");

}  // namespace

TEST_CASE("V1 finite difference: stencil_inplace") {
    ::aad::verify::v1_io(spec_a, case_a::fwd, case_a::adj);
    ::aad::verify::v1_io(spec_b, case_b::fwd, case_b::adj);
    ::aad::verify::v1_io(spec_c, case_c::fwd, case_c::adj);
}
TEST_CASE("V2 dot-product: stencil_inplace") {
    ::aad::verify::v2_io(spec_a, case_a::fwd, case_a::adj);
    ::aad::verify::v2_io(spec_b, case_b::fwd, case_b::adj);
    ::aad::verify::v2_io(spec_c, case_c::fwd, case_c::adj);
}
TEST_CASE("V3 contract: stencil_inplace") {
    ::aad::verify::v3_io(spec_a, case_a::fwd, case_a::adj);
    ::aad::verify::v3_io(spec_b, case_b::fwd, case_b::adj);
    ::aad::verify::v3_io(spec_c, case_c::fwd, case_c::adj);
}
