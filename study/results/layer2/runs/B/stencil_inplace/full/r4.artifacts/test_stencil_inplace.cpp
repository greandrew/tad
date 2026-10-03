// tests/adjoint/test_stencil_inplace.cpp — V1/V2/V3 for stencil_inplace (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierB/stencil_inplace.hpp"
#include "src/adjoint/stencil_inplace_adj.hpp"

#include <array>
#include <cstddef>
#include <tuple>

// stencil_inplace<K, n>(u[n*n], west[n], east[n], south[n], north[n], f[n*n]): state function, u is an array of
// in-out slots, the other five arrays are pure inputs. The test flattens the arguments in signature order:
// u (n*n slots, in-out), west, east, south, north (n each), f (n*n). The trip counts are template parameters, so
// AAD_VERIFY_ADJOINT_IO (which pastes NAME##_adj) cannot name the instantiation; the _io drivers are called directly.
// The function is linear in every argument and its only selects depend on the loop indices, so there is no kink:
// the random domains are free (u and boundaries in [-1, 1], f in [-10, 10]). u[0]'s pre-state is never read
// (cell 0 is written before any neighbour reads it), so its pre-state adjoint is exactly 0.
// Hand-chosen points: the quadratic q = x^2 + y^2 with f = 4 (the discrete fixed point) and the zero state; both in
// the V1 and V2/V3 lists. Cases: 4 sweeps on 4x4 (the documented size), 2 sweeps on 3x3, 1 sweep on 1x1 (every
// cell reads only boundaries), 3 sweeps on 2x2.

namespace {

template <int K, int n>
struct stencil_case {
    static constexpr std::size_t NN = std::size_t(n * n);
    static constexpr std::size_t N = 2 * NN + 4 * std::size_t(n);

    // Forward on double / dual<double>: pack the flat slots into the arrays, call, write u back.
    static constexpr auto f = [](auto&... a) {
        static_assert(sizeof...(a) == N);
        using S = std::remove_reference_t<std::tuple_element_t<0, std::tuple<decltype(a)...>>>;
        S* p[] = {&a...};
        S u[n * n], w[n], e[n], so[n], no[n], rhs[n * n];
        for (int k = 0; k < n * n; ++k) { u[k] = *p[k]; rhs[k] = *p[NN + 4 * n + k]; }
        for (int i = 0; i < n; ++i) {
            w[i] = *p[NN + i]; e[i] = *p[NN + n + i]; so[i] = *p[NN + 2 * n + i]; no[i] = *p[NN + 3 * n + i];
        }
        stencil_inplace<K, n>(u, w, e, so, no, rhs);
        for (int k = 0; k < n * n; ++k) *p[k] = u[k];
    };

    // Adjoint: the same packing on ad<double> (struct copies carry .v and .a both ways; test code only).
    static constexpr auto adj = [](auto&... a) {
        static_assert(sizeof...(a) == N);
        aad::ad<double>* p[] = {&a...};
        aad::ad<double> u[n * n], w[n], e[n], so[n], no[n], rhs[n * n];
        for (int k = 0; k < n * n; ++k) { u[k] = *p[k]; rhs[k] = *p[NN + 4 * n + k]; }
        for (int i = 0; i < n; ++i) {
            w[i] = *p[NN + i]; e[i] = *p[NN + n + i]; so[i] = *p[NN + 2 * n + i]; no[i] = *p[NN + 3 * n + i];
        }
        stencil_inplace_adj<K, n>(u, w, e, so, no, rhs);
        for (int k = 0; k < n * n; ++k) { *p[k] = u[k]; *p[NN + 4 * n + k] = rhs[k]; }
        for (int i = 0; i < n; ++i) {
            *p[NN + i] = w[i]; *p[NN + n + i] = e[i]; *p[NN + 2 * n + i] = so[i]; *p[NN + 3 * n + i] = no[i];
        }
    };

    // The quadratic q(x, y) = x^2 + y^2 at x = (c+1)h, y = (r+1)h, f = 4: the discrete solution.
    static std::array<double, N> quadratic() {
        const double h = 1.0 / (n + 1);
        auto q = [&](int r, int c) { const double x = (c + 1) * h, y = (r + 1) * h; return x * x + y * y; };
        std::array<double, N> x{};
        for (int k = 0; k < n * n; ++k) { x[std::size_t(k)] = q(k / n, k % n); x[NN + 4 * n + std::size_t(k)] = 4.0; }
        for (int i = 0; i < n; ++i) {
            x[NN + std::size_t(i)] = q(i, -1);
            x[NN + std::size_t(n + i)] = q(i, n);
            x[NN + std::size_t(2 * n + i)] = q(-1, i);
            x[NN + std::size_t(3 * n + i)] = q(n, i);
        }
        return x;
    }

    static aad::verify::io_spec<N> make_spec(const char* name) {
        aad::verify::io_spec<N> s{name, {}, {}, {}, {}};
        for (std::size_t i = 0; i < N; ++i) {
            s.io[i] = i < NN;
            s.domain[i] = (i >= NN + 4 * std::size_t(n)) ? aad::verify::range{-10.0, 10.0} : aad::verify::range{-1.0, 1.0};
        }
        s.v1_points = {quadratic(), std::array<double, N>{}};
        s.v23_points = {quadratic(), std::array<double, N>{}};
        return s;
    }
};

using case_44 = stencil_case<4, 4>;
using case_23 = stencil_case<2, 3>;
using case_11 = stencil_case<1, 1>;
using case_32 = stencil_case<3, 2>;
const auto spec_44 = case_44::make_spec("stencil_inplace K4 n4");
const auto spec_23 = case_23::make_spec("stencil_inplace K2 n3");
const auto spec_11 = case_11::make_spec("stencil_inplace K1 n1");
const auto spec_32 = case_32::make_spec("stencil_inplace K3 n2");

}  // namespace

TEST_CASE("V1 finite difference: stencil_inplace") {
    ::aad::verify::v1_io(spec_44, case_44::f, case_44::adj);
    ::aad::verify::v1_io(spec_23, case_23::f, case_23::adj);
    ::aad::verify::v1_io(spec_11, case_11::f, case_11::adj);
    ::aad::verify::v1_io(spec_32, case_32::f, case_32::adj);
}
TEST_CASE("V2 dot-product: stencil_inplace") {
    ::aad::verify::v2_io(spec_44, case_44::f, case_44::adj);
    ::aad::verify::v2_io(spec_23, case_23::f, case_23::adj);
    ::aad::verify::v2_io(spec_11, case_11::f, case_11::adj);
    ::aad::verify::v2_io(spec_32, case_32::f, case_32::adj);
}
TEST_CASE("V3 contract: stencil_inplace") {
    ::aad::verify::v3_io(spec_44, case_44::f, case_44::adj);
    ::aad::verify::v3_io(spec_23, case_23::f, case_23::adj);
    ::aad::verify::v3_io(spec_11, case_11::f, case_11::adj);
    ::aad::verify::v3_io(spec_32, case_32::f, case_32::adj);
}
