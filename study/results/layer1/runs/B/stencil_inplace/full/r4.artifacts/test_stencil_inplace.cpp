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
#include <vector>

// stencil_inplace<K, n>(u[n*n], west[n], east[n], south[n], north[n], f[n*n]): K Gauss-Seidel sweeps of the
// 5-point Laplacian, u updated in place. State function with one in-out array (u) and five pure-input arrays.
// The `_io` drivers take a flat argument list: arguments 0..n*n-1 are the u slots (io mask true), then west,
// east, south, north (n each), then f (n*n); the pack below copies them into the C arrays for the call and back.
// The function is linear in every argument: no data-dependent branches (the neighbour selects depend only on
// the cell index, so every point exercises every arm), no kinks, no domain constraints.
// Configurations: K = 2, n = 3 (the centre cell has four interior neighbours, edge and corner cells read
// the boundaries; two sweeps exercise the per-sweep storage) and K = 3, n = 4 (interior cells with two, three and
// four interior neighbours; three sweeps). n <= 2 is not instantiated: with the r, c loops fully unrolled, GCC's
// -Warray-bounds (-Werror) flags the unreachable out-of-range arms of the reverse sweep, whose recorded bools it
// cannot fold (reported with the derivation; the adjoint body is left in canonical form).
// Domain: u and the boundaries in [-1, 1], f in [-4, 4].
// Hand-chosen points (V1 and V2/V3): the discrete-harmonic state u = x + y with matching boundaries and f = 0
// (a fixed point of the sweep), and the Poisson start u = 0, zero boundaries, f = 1.

template <int K, int n>
struct stencil_case {
    static constexpr int nn = n * n;
    static constexpr std::size_t N = 2 * nn + 4 * n;
    using point = std::array<double, N>;

    static point harmonic() {
        const double h = 1.0 / (n + 1);
        point x{};
        for (int r = 0; r < n; ++r)
            for (int c = 0; c < n; ++c) x[r * n + c] = (c + 1) * h + (r + 1) * h;
        for (int i = 0; i < n; ++i) {
            x[nn + i]         = (i + 1) * h;          // west  x = 0, y = (r+1)h
            x[nn + n + i]     = 1.0 + (i + 1) * h;    // east  x = 1
            x[nn + 2 * n + i] = (i + 1) * h;          // south y = 0, x = (c+1)h
            x[nn + 3 * n + i] = 1.0 + (i + 1) * h;    // north y = 1
        }
        return x;   // f = 0
    }
    static point poisson() {
        point x{};
        for (int i = 0; i < nn; ++i) x[nn + 4 * n + i] = 1.0;   // u = 0, boundaries 0, f = 1
        return x;
    }
    static aad::verify::io_spec<N> spec(const char* name) {
        aad::verify::io_spec<N> s{};
        s.name = name;
        for (std::size_t i = 0; i < N; ++i) {
            s.io[i]     = (i < std::size_t(nn));
            s.domain[i] = (i < std::size_t(nn + 4 * n)) ? aad::verify::range{-1.0, 1.0} : aad::verify::range{-4.0, 4.0};
        }
        s.v1_points  = {harmonic(), poisson()};
        s.v23_points = {harmonic(), poisson()};
        return s;
    }

    // Pack the flat slots into the six arrays, call, unpack (struct copies carry .v and .a both ways; test code only).
    template <class S, class... A>
    static void pack(S& a0, A&... a) {
        static_assert(sizeof...(a) + 1 == N);
        static_assert((std::is_same_v<S, A> && ...));
        S* p[N] = {&a0, &a...};
        S u[nn], w[n], e[n], so[n], no[n], f[nn];
        for (int i = 0; i < nn; ++i) { u[i] = *p[i]; f[i] = *p[nn + 4 * n + i]; }
        for (int i = 0; i < n; ++i) {
            w[i] = *p[nn + i]; e[i] = *p[nn + n + i]; so[i] = *p[nn + 2 * n + i]; no[i] = *p[nn + 3 * n + i];
        }
        if constexpr (std::is_same_v<S, aad::ad<double>>) {
            stencil_inplace_adj<K, n>(u, w, e, so, no, f);
        } else {
            stencil_inplace<K, n>(u, w, e, so, no, f);
        }
        for (int i = 0; i < nn; ++i) { *p[i] = u[i]; *p[nn + 4 * n + i] = f[i]; }
        for (int i = 0; i < n; ++i) {
            *p[nn + i] = w[i]; *p[nn + n + i] = e[i]; *p[nn + 2 * n + i] = so[i]; *p[nn + 3 * n + i] = no[i];
        }
    }
};

using case_2_3 = stencil_case<2, 3>;
using case_3_4 = stencil_case<3, 4>;
static const auto spec_2_3 = case_2_3::spec("stencil_inplace<2,3>");
static const auto spec_3_4 = case_3_4::spec("stencil_inplace<3,4>");
static constexpr auto flat_2_3 = [](auto&... a) { case_2_3::pack(a...); };   // double / dual<double> / ad<double>
static constexpr auto flat_3_4 = [](auto&... a) { case_3_4::pack(a...); };

TEST_CASE("V1 finite difference: stencil_inplace<2,3>") { ::aad::verify::v1_io(spec_2_3, flat_2_3, flat_2_3); }
TEST_CASE("V2 dot-product: stencil_inplace<2,3>") { ::aad::verify::v2_io(spec_2_3, flat_2_3, flat_2_3); }
TEST_CASE("V3 contract: stencil_inplace<2,3>") { ::aad::verify::v3_io(spec_2_3, flat_2_3, flat_2_3); }
TEST_CASE("V1 finite difference: stencil_inplace<3,4>") { ::aad::verify::v1_io(spec_3_4, flat_3_4, flat_3_4); }
TEST_CASE("V2 dot-product: stencil_inplace<3,4>") { ::aad::verify::v2_io(spec_3_4, flat_3_4, flat_3_4); }
TEST_CASE("V3 contract: stencil_inplace<3,4>") { ::aad::verify::v3_io(spec_3_4, flat_3_4, flat_3_4); }
