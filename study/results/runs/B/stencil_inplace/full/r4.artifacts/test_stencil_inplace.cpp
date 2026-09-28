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

// stencil_inplace<K, n>(u[n*n], west[n], east[n], south[n], north[n], f[n*n]): K Gauss-Seidel sweeps updating u in
// place. State function: the `_io` drivers take a flat argument list — slots 0..n*n-1 are u (in-out, mask true), then
// west, east, south, north (n each) and f (n*n), all pure inputs. The pack below builds the C arrays, calls, unpacks.
// Linear in all arguments: no value branches, no kinks, no domain constraints (the interior/boundary selects depend on
// the cell indices only). Domain u, boundaries in [-1, 1], f in [-2, 2].
// Hand-chosen points: zero interior with unit boundaries (Laplace), zero boundaries with f = 1 (Poisson), and an
// alternating-sign pattern over every argument.
// Cases: K = 2 sweeps on n = 3, K = 3 on n = 4, and the smallest instantiation K = 1, n = 1 (every neighbour a boundary).

template <int K, int n>
struct stencil_case {
    static constexpr std::size_t NU = std::size_t(n * n);
    static constexpr std::size_t NB = std::size_t(n);
    static constexpr std::size_t N = 2 * NU + 4 * NB;

    // Flat slots -> arrays, call forward (double / long double / dual<double>) or adjoint (ad<double>), arrays -> flat
    // (struct copies carry .v and .a both ways; test code only).
    template <class S, class... A>
    static void pack(S& a0, A&... a) {
        static_assert(sizeof...(a) + 1 == N);
        static_assert((std::is_same_v<S, A> && ...));
        S* p[N] = {&a0, &a...};
        S u[n * n], west[n], east[n], south[n], north[n], f[n * n];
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

    // Point from per-group values: u, the four boundaries, f.
    static std::array<double, N> point(double uv, double bw, double be, double bs, double bn, double fv, bool alt) {
        std::array<double, N> x{};
        std::size_t j = 0;
        auto sg = [&](std::size_t i) { return (alt && (i % 2 == 1)) ? -1.0 : 1.0; };
        for (std::size_t i = 0; i < NU; ++i) x[j++] = uv * sg(i);
        for (std::size_t i = 0; i < NB; ++i) x[j++] = bw * sg(i);
        for (std::size_t i = 0; i < NB; ++i) x[j++] = be * sg(i + 1);
        for (std::size_t i = 0; i < NB; ++i) x[j++] = bs * sg(i);
        for (std::size_t i = 0; i < NB; ++i) x[j++] = bn * sg(i + 1);
        for (std::size_t i = 0; i < NU; ++i) x[j++] = fv * sg(i + 1);
        return x;
    }

    static aad::verify::io_spec<N> make_spec(const char* name) {
        aad::verify::io_spec<N> s{name, {}, {}, {}, {}};
        for (std::size_t i = 0; i < N; ++i) {
            s.io[i] = i < NU;
            s.domain[i] = (i >= N - NU) ? aad::verify::range{-2.0, 2.0} : aad::verify::range{-1.0, 1.0};
        }
        const auto laplace = point(0.0, 1.0, 1.0, 1.0, 1.0, 0.0, false);
        const auto poisson = point(0.0, 0.0, 0.0, 0.0, 0.0, 1.0, false);
        const auto alternating = point(0.7, -0.4, 0.9, 0.3, -0.8, 1.5, true);
        s.v1_points = {laplace, poisson, alternating};
        s.v23_points = {laplace, poisson, alternating};
        return s;
    }
};

using case_a = stencil_case<2, 3>;
using case_b = stencil_case<3, 4>;
using case_c = stencil_case<1, 1>;
static const auto spec_a = case_a::make_spec("stencil_inplace K2 n3");
static const auto spec_b = case_b::make_spec("stencil_inplace K3 n4");
static const auto spec_c = case_c::make_spec("stencil_inplace K1 n1");

TEST_CASE("V1 finite difference: stencil_inplace") {
    ::aad::verify::v1_io(spec_a, [](auto&... a) { case_a::pack(a...); }, [](auto&... a) { case_a::pack(a...); });
    ::aad::verify::v1_io(spec_b, [](auto&... a) { case_b::pack(a...); }, [](auto&... a) { case_b::pack(a...); });
    ::aad::verify::v1_io(spec_c, [](auto&... a) { case_c::pack(a...); }, [](auto&... a) { case_c::pack(a...); });
}
TEST_CASE("V2 dot-product: stencil_inplace") {
    ::aad::verify::v2_io(spec_a, [](auto&... a) { case_a::pack(a...); }, [](auto&... a) { case_a::pack(a...); });
    ::aad::verify::v2_io(spec_b, [](auto&... a) { case_b::pack(a...); }, [](auto&... a) { case_b::pack(a...); });
    ::aad::verify::v2_io(spec_c, [](auto&... a) { case_c::pack(a...); }, [](auto&... a) { case_c::pack(a...); });
}
TEST_CASE("V3 contract: stencil_inplace") {
    ::aad::verify::v3_io(spec_a, [](auto&... a) { case_a::pack(a...); }, [](auto&... a) { case_a::pack(a...); });
    ::aad::verify::v3_io(spec_b, [](auto&... a) { case_b::pack(a...); }, [](auto&... a) { case_b::pack(a...); });
    ::aad::verify::v3_io(spec_c, [](auto&... a) { case_c::pack(a...); }, [](auto&... a) { case_c::pack(a...); });
}
