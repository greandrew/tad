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
// State function with an in-out array u and five pure-input arrays; the `_io` drivers take a flat argument list:
// u[0..n*n-1] (io mask true), then west, east, south, north (n each), then f (n*n). The trip counts are template
// parameters, so the drivers are called directly with packing lambdas (as in test_ode_rk4_step.cpp).
// The function is affine in all arguments: no value branches, no kinks, no domain constraints. The neighbour selects
// depend on the cell indices only; every cell of an n >= 2 grid takes at least one boundary arm and one interior arm,
// n = 3 and n = 4 have fully interior cells, n = 1 takes the boundary arm of all four selects.
// Domain: u and boundaries in [-1, 1], f in [-4, 4]. Hand-chosen points: the Dirichlet problem u = 0, all edges 1,
// f = 0; and a mixed state with distinct per-edge boundary values and f = 1 (both in the V1 and V2/V3 lists).
// Cases: K = 3 on n = 3, K = 2 on n = 4, and the smallest instantiation K = 1, n = 1.

template <int K, int n>
struct stencil_inplace_case {
    static constexpr std::size_t NN = std::size_t(n) * std::size_t(n);
    static constexpr std::size_t N = 2 * NN + 4 * std::size_t(n);

    // Pack the flat slots into the six arrays, call, unpack (struct copies carry .v and .a both ways; test code only).
    template <class S, class... A>
    static void pack(S& a0, A&... a) {
        static_assert(sizeof...(a) + 1 == N);
        static_assert((std::is_same_v<S, A> && ...));
        S* p[N] = {&a0, &a...};
        S u[n * n], west[n], east[n], south[n], north[n], f[n * n];
        for (int i = 0; i < n * n; ++i) { u[i] = *p[i]; f[i] = *p[NN + 4 * n + i]; }
        for (int i = 0; i < n; ++i) {
            west[i] = *p[NN + i];
            east[i] = *p[NN + n + i];
            south[i] = *p[NN + 2 * n + i];
            north[i] = *p[NN + 3 * n + i];
        }
        if constexpr (std::is_same_v<S, aad::ad<double>>) {
            stencil_inplace_adj<K, n>(u, west, east, south, north, f);
        } else {
            stencil_inplace<K, n>(u, west, east, south, north, f);
        }
        for (int i = 0; i < n * n; ++i) { *p[i] = u[i]; *p[NN + 4 * n + i] = f[i]; }
        for (int i = 0; i < n; ++i) {
            *p[NN + i] = west[i];
            *p[NN + n + i] = east[i];
            *p[NN + 2 * n + i] = south[i];
            *p[NN + 3 * n + i] = north[i];
        }
    }

    static constexpr auto fwd = [](auto&... a) { pack(a...); };   // double / dual<double>
    static constexpr auto adj = [](auto&... a) { pack(a...); };   // ad<double>

    static std::array<double, N> point(double u0, double w, double e, double s, double nb, double fv) {
        std::array<double, N> x{};
        for (std::size_t i = 0; i < NN; ++i) { x[i] = u0 * double(i % 3) - 0.1 * u0; x[NN + 4 * n + i] = fv; }
        for (std::size_t i = 0; i < std::size_t(n); ++i) {
            x[NN + i] = w;
            x[NN + n + i] = e;
            x[NN + 2 * n + i] = s;
            x[NN + 3 * n + i] = nb;
        }
        return x;
    }

    static aad::verify::io_spec<N> make_spec(const char* name) {
        aad::verify::io_spec<N> sp{name, {}, {}, {}, {}};
        for (std::size_t i = 0; i < N; ++i) {
            sp.io[i] = i < NN;
            sp.domain[i] = (i < NN + 4 * std::size_t(n)) ? aad::verify::range{-1.0, 1.0} : aad::verify::range{-4.0, 4.0};
        }
        const auto dirichlet = point(0.0, 1.0, 1.0, 1.0, 1.0, 0.0);
        const auto mixed = point(0.4, -0.7, 0.3, 0.9, -0.2, 1.0);
        sp.v1_points = {dirichlet, mixed};
        sp.v23_points = {dirichlet, mixed};
        return sp;
    }
};

using case_33 = stencil_inplace_case<3, 3>;
using case_24 = stencil_inplace_case<2, 4>;
using case_11 = stencil_inplace_case<1, 1>;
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
