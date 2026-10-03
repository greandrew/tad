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

// stencil_inplace<K, n>(u[n*n], west[n], east[n], south[n], north[n], f[n*n]): state function, u is n*n in-out
// slots; the boundaries and f are pure inputs. Flattened argument order: u (n*n, in-out), west, east, south, north
// (n each), f (n*n). The K and n template parameters keep AAD_VERIFY_ADJOINT_IO (which pastes NAME##_adj) from
// naming the function, so the _io drivers are called directly with packing lambdas.
// The function is linear in every argument: no value branches, no kinks (the neighbour selects depend on the loop
// indices only). Domain [-1, 1] for every argument. Hand-chosen V2/V3 points: the zero state, and the harmonic
// fixed point (everything 1, f = 0). Cases: 3 sweeps on a 4x4 grid, 2 sweeps on 3x3, and the smallest
// instantiation 1 sweep on 1x1 (there the pre-state of u is never read, its adjoint is 0).

namespace {

template <int K, int n>
struct stencil_case {
    static constexpr std::size_t NU = std::size_t(n) * std::size_t(n);
    static constexpr std::size_t N = 2 * NU + 4 * std::size_t(n);

    // Forward on double / dual<double>: unpack the flat slots, call, write the post-state back into the u slots.
    static constexpr auto f = [](auto&... x) {
        static_assert(sizeof...(x) == N);
        using S = std::remove_reference_t<decltype((x, ...))>;
        S* p[] = {&x...};
        S u[n * n], w[n], e[n], so[n], no[n], ff[n * n];
        for (int k = 0; k < n * n; ++k) u[k] = *p[k];
        for (int i = 0; i < n; ++i) {
            w[i] = *p[NU + std::size_t(i)];
            e[i] = *p[NU + std::size_t(n + i)];
            so[i] = *p[NU + std::size_t(2 * n + i)];
            no[i] = *p[NU + std::size_t(3 * n + i)];
        }
        for (int k = 0; k < n * n; ++k) ff[k] = *p[NU + std::size_t(4 * n + k)];
        stencil_inplace<K, n>(u, w, e, so, no, ff);
        for (int k = 0; k < n * n; ++k) *p[k] = u[k];
    };

    // Adjoint: the same packing on ad<double> (struct copies carry .v and .a both ways; test code only).
    static constexpr auto adj = [](auto&... a) {
        static_assert(sizeof...(a) == N);
        aad::ad<double>* p[] = {&a...};
        aad::ad<double> u[n * n], w[n], e[n], so[n], no[n], ff[n * n];
        for (int k = 0; k < n * n; ++k) u[k] = *p[k];
        for (int i = 0; i < n; ++i) {
            w[i] = *p[NU + std::size_t(i)];
            e[i] = *p[NU + std::size_t(n + i)];
            so[i] = *p[NU + std::size_t(2 * n + i)];
            no[i] = *p[NU + std::size_t(3 * n + i)];
        }
        for (int k = 0; k < n * n; ++k) ff[k] = *p[NU + std::size_t(4 * n + k)];
        stencil_inplace_adj<K, n>(u, w, e, so, no, ff);
        for (int k = 0; k < n * n; ++k) *p[k] = u[k];
        for (int i = 0; i < n; ++i) {
            *p[NU + std::size_t(i)] = w[i];
            *p[NU + std::size_t(n + i)] = e[i];
            *p[NU + std::size_t(2 * n + i)] = so[i];
            *p[NU + std::size_t(3 * n + i)] = no[i];
        }
        for (int k = 0; k < n * n; ++k) *p[NU + std::size_t(4 * n + k)] = ff[k];
    };

    static aad::verify::io_spec<N> make_spec(const char* name) {
        aad::verify::io_spec<N> s{name, {}, {}, {}, {}};
        for (std::size_t i = 0; i < N; ++i) {
            s.io[i] = (i < NU);
            s.domain[i] = {-1.0, 1.0};
        }
        std::array<double, N> harmonic{};
        for (std::size_t i = 0; i < N; ++i) harmonic[i] = (i < N - NU) ? 1.0 : 0.0;
        s.v1_points.push_back(harmonic);
        s.v23_points.push_back(std::array<double, N>{});
        s.v23_points.push_back(harmonic);
        return s;
    }
};

using case_a = stencil_case<3, 4>;
using case_b = stencil_case<2, 3>;
using case_c = stencil_case<1, 1>;
const auto spec_a = case_a::make_spec("stencil_inplace K3 n4");
const auto spec_b = case_b::make_spec("stencil_inplace K2 n3");
const auto spec_c = case_c::make_spec("stencil_inplace K1 n1");

}  // namespace

TEST_CASE("V1 finite difference: stencil_inplace") {
    ::aad::verify::v1_io(spec_a, case_a::f, case_a::adj);
    ::aad::verify::v1_io(spec_b, case_b::f, case_b::adj);
    ::aad::verify::v1_io(spec_c, case_c::f, case_c::adj);
}
TEST_CASE("V2 dot-product: stencil_inplace") {
    ::aad::verify::v2_io(spec_a, case_a::f, case_a::adj);
    ::aad::verify::v2_io(spec_b, case_b::f, case_b::adj);
    ::aad::verify::v2_io(spec_c, case_c::f, case_c::adj);
}
TEST_CASE("V3 contract: stencil_inplace") {
    ::aad::verify::v3_io(spec_a, case_a::f, case_a::adj);
    ::aad::verify::v3_io(spec_b, case_b::f, case_b::adj);
    ::aad::verify::v3_io(spec_c, case_c::f, case_c::adj);
}
