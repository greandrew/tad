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
#include <type_traits>

// stencil_inplace<K, n>(u[n*n], west[n], east[n], south[n], north[n], f[n*n]): a state function whose in-out slots
// are the n*n grid cells. The `_io` drivers take a flat argument list: arguments [0, n*n) are u (io mask true),
// then west, east, south, north (n each) and f (n*n), all pure inputs; the lambdas pack them into C arrays for the
// call and unpack u afterwards.
// The function is affine in every argument (the selects depend on the loop indices only, never on values), so it
// has no kinks and any domain is valid. Hand-chosen points: zero pre-state with unit boundary and f = 0 (Laplace),
// zero pre-state and boundary with f = 1 (Poisson source only), and a mixed-sign point inside the declared domain
// (|u| <= 0.96, |boundary| <= 0.8 in [-1, 1]; |f| <= 3.84 in [-4, 4]); all serve V1 and V2/V3.
// Cases: <3,3> (corners, edges and an interior cell), <2,4> (interior block), <1,2> (every cell touches two
// boundary edges), <2,1> (a single cell, every neighbour a boundary value).

template <int K, int n>
struct stencil_case {
    static constexpr std::size_t NN = std::size_t(n) * std::size_t(n);
    static constexpr std::size_t N = 2 * NN + 4 * std::size_t(n);

    // Forward on double / dual<double> / long double: pack, call, unpack the in-out slots.
    static constexpr auto f = [](auto&... a) {
        static_assert(sizeof...(a) == N);
        using S = std::remove_reference_t<std::tuple_element_t<0, std::tuple<decltype(a)...>>>;
        S* p[] = {&a...};
        S u[n * n], w[n], e[n], so[n], no[n], rhs[n * n];
        std::size_t i = 0;
        for (auto& x : u) x = *p[i++];
        for (auto& x : w) x = *p[i++];
        for (auto& x : e) x = *p[i++];
        for (auto& x : so) x = *p[i++];
        for (auto& x : no) x = *p[i++];
        for (auto& x : rhs) x = *p[i++];
        stencil_inplace<K, n>(u, w, e, so, no, rhs);
        for (std::size_t j = 0; j < NN; ++j) *p[j] = u[j];
    };

    // Adjoint: the same packing on ad<double> (struct copies carry .v and .a both ways; test code only).
    static constexpr auto adj = [](auto&... a) {
        static_assert(sizeof...(a) == N);
        static_assert((std::is_same_v<std::remove_reference_t<decltype(a)>, aad::ad<double>> && ...));
        aad::ad<double>* p[] = {&a...};
        aad::ad<double> u[n * n], w[n], e[n], so[n], no[n], rhs[n * n];
        std::size_t i = 0;
        for (auto& x : u) x = *p[i++];
        for (auto& x : w) x = *p[i++];
        for (auto& x : e) x = *p[i++];
        for (auto& x : so) x = *p[i++];
        for (auto& x : no) x = *p[i++];
        for (auto& x : rhs) x = *p[i++];
        stencil_inplace_adj<K, n>(u, w, e, so, no, rhs);
        i = 0;
        for (auto& x : u) *p[i++] = x;
        for (auto& x : w) *p[i++] = x;
        for (auto& x : e) *p[i++] = x;
        for (auto& x : so) *p[i++] = x;
        for (auto& x : no) *p[i++] = x;
        for (auto& x : rhs) *p[i++] = x;
    };

    // Flat point: u = uval, boundaries = bval, f = fval, with an optional sign alternation.
    static std::array<double, N> point(double uval, double bval, double fval, bool alternate) {
        std::array<double, N> x{};
        for (std::size_t i = 0; i < N; ++i) {
            const double sgn = (alternate && (i % 2 == 1)) ? -1.0 : 1.0;
            const double v = i < NN ? uval : (i < NN + 4 * std::size_t(n) ? bval : fval);
            x[i] = sgn * v * (1.0 + 0.1 * double(i % 7));
        }
        return x;
    }

    static aad::verify::io_spec<N> make_spec(const char* name) {
        aad::verify::io_spec<N> s{name, {}, {}, {}, {}};
        for (std::size_t i = 0; i < N; ++i) {
            s.io[i] = i < NN;
            s.domain[i] = i < N - NN ? aad::verify::range{-1.0, 1.0} : aad::verify::range{-4.0, 4.0};
        }
        const auto laplace = point(0.0, 1.0, 0.0, false);
        const auto poisson = point(0.0, 0.0, 1.0, false);
        const auto mixed = point(0.6, -0.5, 2.4, true);
        s.v1_points = {laplace, poisson, mixed};
        s.v23_points = {laplace, poisson, mixed};
        return s;
    }
};

using case_33 = stencil_case<3, 3>;
using case_24 = stencil_case<2, 4>;
using case_12 = stencil_case<1, 2>;
using case_21 = stencil_case<2, 1>;
static const auto spec_33 = case_33::make_spec("stencil_inplace K3 n3");
static const auto spec_24 = case_24::make_spec("stencil_inplace K2 n4");
static const auto spec_12 = case_12::make_spec("stencil_inplace K1 n2");
static const auto spec_21 = case_21::make_spec("stencil_inplace K2 n1");

TEST_CASE("V1 finite difference: stencil_inplace") {
    ::aad::verify::v1_io(spec_33, case_33::f, case_33::adj);
    ::aad::verify::v1_io(spec_24, case_24::f, case_24::adj);
    ::aad::verify::v1_io(spec_12, case_12::f, case_12::adj);
    ::aad::verify::v1_io(spec_21, case_21::f, case_21::adj);
}
TEST_CASE("V2 dot-product: stencil_inplace") {
    ::aad::verify::v2_io(spec_33, case_33::f, case_33::adj);
    ::aad::verify::v2_io(spec_24, case_24::f, case_24::adj);
    ::aad::verify::v2_io(spec_12, case_12::f, case_12::adj);
    ::aad::verify::v2_io(spec_21, case_21::f, case_21::adj);
}
TEST_CASE("V3 contract: stencil_inplace") {
    ::aad::verify::v3_io(spec_33, case_33::f, case_33::adj);
    ::aad::verify::v3_io(spec_24, case_24::f, case_24::adj);
    ::aad::verify::v3_io(spec_12, case_12::f, case_12::adj);
    ::aad::verify::v3_io(spec_21, case_21::f, case_21::adj);
}
