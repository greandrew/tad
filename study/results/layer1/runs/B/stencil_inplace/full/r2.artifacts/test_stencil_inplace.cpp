// tests/adjoint/test_stencil_inplace.cpp — V1/V2/V3 for stencil_inplace (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierB/stencil_inplace.hpp"
#include "src/adjoint/stencil_inplace_adj.hpp"

#include <cstddef>
#include <tuple>
#include <type_traits>

// stencil_inplace<K, n>(u[n*n], west[n], east[n], south[n], north[n], f[n*n]): K in-place Gauss–Seidel
// sweeps of the 5-point Laplacian. The `_io` drivers take a flat argument list, so the arrays are
// flattened in signature order: u (n*n in-out slots, io mask true), then west, east, south, north
// (n each) and f (n*n), all pure inputs.
// The function is affine in every argument and its only branches select a neighbour by loop index
// (c > 0, c < n-1, r > 0, r < n-1), never by value: no kinks, so no hand-chosen kink points are needed
// and the FD step can never flip a branch. Indices are not parameters, so there is no aliasing case.
// Domains: u and the boundary values in [-1, 1], f in [-10, 10] (h2*f of the same order as u).
// Two instantiations: K = 3, n = 3 exercises every arm of every select (corner, edge and interior
// cells, the centre cell has four interior neighbours) through three sweeps; K = 2, n = 4 adds
// cells whose west/east and south/north neighbours are both interior on a larger grid.

template <int n>
constexpr std::size_t stencil_arity = 2 * n * n + 4 * n;

template <int n>
aad::verify::io_spec<stencil_arity<n>> make_stencil_spec(const char* name) {
    aad::verify::io_spec<stencil_arity<n>> s{name, {}, {}, {}, {}};
    for (std::size_t i = 0; i < stencil_arity<n>; ++i) {
        const bool is_u = i < std::size_t(n * n);
        const bool is_f = i >= std::size_t(n * n + 4 * n);
        s.io[i] = is_u;
        s.domain[i] = is_f ? aad::verify::range{-10.0, 10.0} : aad::verify::range{-1.0, 1.0};
    }
    return s;
}

// Flat argument list -> arrays in signature order, call, copy every slot back (the forward copy-back of
// pure inputs is the identity; on ad<double> it returns the accumulated adjoints — struct copies carry
// .v and .a both ways, test code only).
template <int K, int n, bool Adjoint>
struct stencil_flat {
    template <class... X>
    void operator()(X&... x) const {
        static_assert(sizeof...(X) == stencil_arity<n>);
        using S = std::remove_reference_t<std::tuple_element_t<0, std::tuple<X...>>>;
        static_assert((std::is_same_v<std::remove_reference_t<X>, S> && ...));
        S* p[] = {&x...};
        S u[n * n], w[n], e[n], so[n], no[n], f[n * n];
        for (int i = 0; i < n * n; ++i) u[i] = *p[i];
        for (int i = 0; i < n; ++i) {
            w[i]  = *p[n * n + i];
            e[i]  = *p[n * n + n + i];
            so[i] = *p[n * n + 2 * n + i];
            no[i] = *p[n * n + 3 * n + i];
        }
        for (int i = 0; i < n * n; ++i) f[i] = *p[n * n + 4 * n + i];
        if constexpr (Adjoint) {
            stencil_inplace_adj<K, n>(u, w, e, so, no, f);
        } else {
            stencil_inplace<K, n>(u, w, e, so, no, f);
        }
        for (int i = 0; i < n * n; ++i) *p[i] = u[i];
        for (int i = 0; i < n; ++i) {
            *p[n * n + i]         = w[i];
            *p[n * n + n + i]     = e[i];
            *p[n * n + 2 * n + i] = so[i];
            *p[n * n + 3 * n + i] = no[i];
        }
        for (int i = 0; i < n * n; ++i) *p[n * n + 4 * n + i] = f[i];
    }
};

static const auto stencil_spec_3_3 = make_stencil_spec<3>("stencil_inplace K=3 n=3");
static const auto stencil_spec_2_4 = make_stencil_spec<4>("stencil_inplace K=2 n=4");

TEST_CASE("V1 finite difference: stencil_inplace K=3 n=3") {
    ::aad::verify::v1_io(stencil_spec_3_3, stencil_flat<3, 3, false>{}, stencil_flat<3, 3, true>{});
}
TEST_CASE("V2 dot-product: stencil_inplace K=3 n=3") {
    ::aad::verify::v2_io(stencil_spec_3_3, stencil_flat<3, 3, false>{}, stencil_flat<3, 3, true>{});
}
TEST_CASE("V3 contract: stencil_inplace K=3 n=3") {
    ::aad::verify::v3_io(stencil_spec_3_3, stencil_flat<3, 3, false>{}, stencil_flat<3, 3, true>{});
}
TEST_CASE("V1 finite difference: stencil_inplace K=2 n=4") {
    ::aad::verify::v1_io(stencil_spec_2_4, stencil_flat<2, 4, false>{}, stencil_flat<2, 4, true>{});
}
TEST_CASE("V2 dot-product: stencil_inplace K=2 n=4") {
    ::aad::verify::v2_io(stencil_spec_2_4, stencil_flat<2, 4, false>{}, stencil_flat<2, 4, true>{});
}
TEST_CASE("V3 contract: stencil_inplace K=2 n=4") {
    ::aad::verify::v3_io(stencil_spec_2_4, stencil_flat<2, 4, false>{}, stencil_flat<2, 4, true>{});
}
