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
// take a flat argument list: u[0..n*n-1] (in-out, mask true), then west, east, south, north (n each), then f (n*n),
// all pure inputs. The lambdas pack them into C arrays for the call and unpack afterwards.
// The function is linear in every argument and its only selects test loop indices, so there is no kink and no
// data-dependent branch: domains are arbitrary (u and boundaries in [-1, 1], f in [-10, 10]).
// Hand points: the constant harmonic state (u = boundaries = 1, f = 0, a fixed point of the sweep), an asymmetric
// point with distinct values on every edge, and (V2/V3) the zero state.
// Cases: <3,3> (interior cell present), <2,4>, <5,2> (every cell touches two edges), <1,1> (one cell, all four
// neighbours from the boundary; its u pre-state is never read).

template <int K, int n>
struct stencil_inplace_case {
    static constexpr std::size_t NN = std::size_t(n * n);
    static constexpr std::size_t N = 2 * NN + 4 * std::size_t(n);

    // Forward on double / long double / dual<double>: pack the flat slots into the array parameters, call, unpack u.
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

    static aad::verify::io_spec<N> make_spec(const char* name) {
        aad::verify::io_spec<N> sp{name, {}, {}, {}, {}};
        for (std::size_t i = 0; i < N; ++i) {
            sp.io[i] = i < NN;
            sp.domain[i] = (i < NN + 4 * std::size_t(n)) ? aad::verify::range{-1.0, 1.0} : aad::verify::range{-10.0, 10.0};
        }
        std::array<double, N> harmonic{}, asym{};
        for (std::size_t i = 0; i < N; ++i) harmonic[i] = (i < NN + 4 * std::size_t(n)) ? 1.0 : 0.0;
        for (std::size_t i = 0; i < NN; ++i) asym[i] = 0.1 * double(i % 7) - 0.3;                  // u pre-state
        for (std::size_t i = 0; i < std::size_t(n); ++i) {
            asym[NN + i] = 0.9;                                                                     // west
            asym[NN + n + i] = -0.7;                                                                // east
            asym[NN + 2 * n + i] = 0.2 + 0.1 * double(i);                                           // south
            asym[NN + 3 * n + i] = -0.4 + 0.05 * double(i);                                         // north
        }
        for (std::size_t i = 0; i < NN; ++i) asym[NN + 4 * n + i] = 3.0 - 1.5 * double(i % 5);      // f
        sp.v1_points = {harmonic, asym};
        sp.v23_points = {harmonic, asym, std::array<double, N>{}};
        return sp;
    }
};

using case_33 = stencil_inplace_case<3, 3>;
using case_24 = stencil_inplace_case<2, 4>;
using case_52 = stencil_inplace_case<5, 2>;
using case_11 = stencil_inplace_case<1, 1>;
static const auto spec_33 = case_33::make_spec("stencil_inplace K3 n3");
static const auto spec_24 = case_24::make_spec("stencil_inplace K2 n4");
static const auto spec_52 = case_52::make_spec("stencil_inplace K5 n2");
static const auto spec_11 = case_11::make_spec("stencil_inplace K1 n1");

TEST_CASE("V1 finite difference: stencil_inplace") {
    ::aad::verify::v1_io(spec_33, case_33::f, case_33::adj);
    ::aad::verify::v1_io(spec_24, case_24::f, case_24::adj);
    ::aad::verify::v1_io(spec_52, case_52::f, case_52::adj);
    ::aad::verify::v1_io(spec_11, case_11::f, case_11::adj);
}
TEST_CASE("V2 dot-product: stencil_inplace") {
    ::aad::verify::v2_io(spec_33, case_33::f, case_33::adj);
    ::aad::verify::v2_io(spec_24, case_24::f, case_24::adj);
    ::aad::verify::v2_io(spec_52, case_52::f, case_52::adj);
    ::aad::verify::v2_io(spec_11, case_11::f, case_11::adj);
}
TEST_CASE("V3 contract: stencil_inplace") {
    ::aad::verify::v3_io(spec_33, case_33::f, case_33::adj);
    ::aad::verify::v3_io(spec_24, case_24::f, case_24::adj);
    ::aad::verify::v3_io(spec_52, case_52::f, case_52::adj);
    ::aad::verify::v3_io(spec_11, case_11::f, case_11::adj);
}
