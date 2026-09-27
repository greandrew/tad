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

// stencil_inplace<K, n>(u[n*n], west[n], east[n], south[n], north[n], f[n*n]): K lexicographic Gauss–Seidel sweeps of
// the 5-point Laplacian, u updated in place. State function: u is the in-out array, the other five are pure inputs.
// The `_io` drivers take a flat argument list: u (io mask true), then west, east, south, north, f (io mask false);
// the pack below copies them into the C arrays for the call and back afterwards.
// The post-state is linear in every argument: no branches on values (the neighbour/boundary selects depend only on
// the cell index), no kinks, no domain constraints. Domain: u and the boundaries in [-1, 1], f in [-2, 2].
// Hand-chosen points (V1 and V2/V3): zero start with unit Dirichlet data (u -> 1), a mixed state with different
// constants on each edge and f = 1, and the all-zero point.
// Cases: K = 3 sweeps on n = 4 (main), K = 2 on n = 3, K = 1 on n = 1 (every neighbour is a boundary value) and
// K = 1 on n = 2 (one sweep: the pre-state of cell 0 is never read).

template <int K, int n>
struct stencil_inplace_case {
    static constexpr std::size_t N = std::size_t(2 * n * n + 4 * n);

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
        std::size_t j = 0;
        for (int i = 0; i < n * n; ++i) u[i] = *p[j++];
        for (int i = 0; i < n; ++i) west[i] = *p[j++];
        for (int i = 0; i < n; ++i) east[i] = *p[j++];
        for (int i = 0; i < n; ++i) south[i] = *p[j++];
        for (int i = 0; i < n; ++i) north[i] = *p[j++];
        for (int i = 0; i < n * n; ++i) f[i] = *p[j++];
        if constexpr (std::is_same_v<S, aad::ad<double>>) {
            stencil_inplace_adj<K, n>(u, west, east, south, north, f);
        } else {
            stencil_inplace<K, n>(u, west, east, south, north, f);
        }
        j = 0;
        for (int i = 0; i < n * n; ++i) *p[j++] = u[i];
        for (int i = 0; i < n; ++i) *p[j++] = west[i];
        for (int i = 0; i < n; ++i) *p[j++] = east[i];
        for (int i = 0; i < n; ++i) *p[j++] = south[i];
        for (int i = 0; i < n; ++i) *p[j++] = north[i];
        for (int i = 0; i < n * n; ++i) *p[j++] = f[i];
    }

    // Flat point from per-block constants: u, west, east, south, north, f.
    static std::array<double, N> point(double u, double w, double e, double s, double no, double f) {
        std::array<double, N> x{};
        std::size_t j = 0;
        for (int i = 0; i < n * n; ++i) x[j++] = u;
        for (int i = 0; i < n; ++i) x[j++] = w;
        for (int i = 0; i < n; ++i) x[j++] = e;
        for (int i = 0; i < n; ++i) x[j++] = s;
        for (int i = 0; i < n; ++i) x[j++] = no;
        for (int i = 0; i < n * n; ++i) x[j++] = f;
        return x;
    }

    static aad::verify::io_spec<N> make_spec(const char* name) {
        aad::verify::io_spec<N> sp{name, {}, {}, {}, {}};
        for (std::size_t i = 0; i < N; ++i) {
            sp.io[i] = i < std::size_t(n * n);
            sp.domain[i] = (i < N - std::size_t(n * n)) ? aad::verify::range{-1.0, 1.0} : aad::verify::range{-2.0, 2.0};
        }
        const auto dirichlet = point(0.0, 1.0, 1.0, 1.0, 1.0, 0.0);
        const auto mixed = point(0.5, 1.0, -1.0, 0.25, -0.5, 1.0);
        const auto zero = point(0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
        sp.v1_points = {dirichlet, mixed, zero};
        sp.v23_points = {dirichlet, mixed, zero};
        return sp;
    }
};

using case_main = stencil_inplace_case<3, 4>;
using case_b = stencil_inplace_case<2, 3>;
using case_one = stencil_inplace_case<1, 1>;
using case_c = stencil_inplace_case<1, 2>;
static const auto spec_main = case_main::make_spec("stencil_inplace K3 n4");
static const auto spec_b = case_b::make_spec("stencil_inplace K2 n3");
static const auto spec_one = case_one::make_spec("stencil_inplace K1 n1");
static const auto spec_c = case_c::make_spec("stencil_inplace K1 n2");

#define STENCIL_FLAT(CASE) [](auto&... a) { CASE::pack(a...); }

TEST_CASE("V1 finite difference: stencil_inplace") {
    ::aad::verify::v1_io(spec_main, STENCIL_FLAT(case_main), STENCIL_FLAT(case_main));
    ::aad::verify::v1_io(spec_b, STENCIL_FLAT(case_b), STENCIL_FLAT(case_b));
    ::aad::verify::v1_io(spec_one, STENCIL_FLAT(case_one), STENCIL_FLAT(case_one));
    ::aad::verify::v1_io(spec_c, STENCIL_FLAT(case_c), STENCIL_FLAT(case_c));
}
TEST_CASE("V2 dot-product: stencil_inplace") {
    ::aad::verify::v2_io(spec_main, STENCIL_FLAT(case_main), STENCIL_FLAT(case_main));
    ::aad::verify::v2_io(spec_b, STENCIL_FLAT(case_b), STENCIL_FLAT(case_b));
    ::aad::verify::v2_io(spec_one, STENCIL_FLAT(case_one), STENCIL_FLAT(case_one));
    ::aad::verify::v2_io(spec_c, STENCIL_FLAT(case_c), STENCIL_FLAT(case_c));
}
TEST_CASE("V3 contract: stencil_inplace") {
    ::aad::verify::v3_io(spec_main, STENCIL_FLAT(case_main), STENCIL_FLAT(case_main));
    ::aad::verify::v3_io(spec_b, STENCIL_FLAT(case_b), STENCIL_FLAT(case_b));
    ::aad::verify::v3_io(spec_one, STENCIL_FLAT(case_one), STENCIL_FLAT(case_one));
    ::aad::verify::v3_io(spec_c, STENCIL_FLAT(case_c), STENCIL_FLAT(case_c));
}
