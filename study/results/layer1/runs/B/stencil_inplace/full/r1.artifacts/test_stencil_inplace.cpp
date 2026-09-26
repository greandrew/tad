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

// stencil_inplace<K, n>(u[n*n], west[n], east[n], south[n], north[n], f[n*n]): state function, u is an array of
// in-out slots, the other five arrays are pure inputs. The `_io` drivers take a flat argument list, so the arrays
// are flattened in signature order: u (io mask true), west, east, south, north, f (N = 2 n^2 + 4 n); the lambdas
// below pack them into C arrays for the call and unpack afterwards.
// The function is linear in every argument and its only branches are the four neighbour selects on the loop
// indices (c > 0, c < n - 1, r > 0, r < n - 1): no predicate depends on a value, so there is no kink and no
// value-space point near a flip; the random points cover the whole domain. The branch arms are exercised
// structurally by the grid sizes: n = 1 (every neighbour from a boundary edge), n = 3 (corner, edge and interior
// cells), n = 4 with three sweeps (several interior cells, loop-carried state over more than two sweeps).
// Array indices are not parameters, so no aliasing case. u[0]'s pre-state is never read (cell 0 reads only
// boundaries and not-yet-updated east/north neighbours), so its pre-state adjoint is exactly 0.

template <int K, int n>
struct stencil_inplace_case {
    static constexpr std::size_t M = std::size_t(n * n);
    static constexpr std::size_t N = 2 * M + 4 * std::size_t(n);

    static aad::verify::io_spec<N> make_spec(const char* name) {
        aad::verify::io_spec<N> s{name, {}, {}, {}, {}};
        for (std::size_t i = 0; i < N; ++i) {
            s.io[i] = (i < M);
            if (i < M) {
                s.domain[i] = {-1.0, 1.0};           // u pre-state
            } else if (i < M + 4 * std::size_t(n)) {
                s.domain[i] = {-2.0, 2.0};           // boundary edges
            } else {
                s.domain[i] = {-10.0, 10.0};         // right-hand side
            }
        }
        return s;
    }

    // Forward on double / dual<double>: pack the flat arguments into the arrays, call, unpack u.
    static constexpr auto f = [](auto&... a) {
        static_assert(sizeof...(a) == N);
        using S = std::remove_reference_t<std::tuple_element_t<0, std::tuple<decltype(a)...>>>;
        S* p[] = {&a...};
        S u[n * n], west[n], east[n], south[n], north[n], rhs[n * n];
        std::size_t m = 0;
        for (auto& v : u) v = *p[m++];
        for (auto& v : west) v = *p[m++];
        for (auto& v : east) v = *p[m++];
        for (auto& v : south) v = *p[m++];
        for (auto& v : north) v = *p[m++];
        for (auto& v : rhs) v = *p[m++];
        stencil_inplace<K, n>(u, west, east, south, north, rhs);
        m = 0;
        for (auto& v : u) *p[m++] = v;
    };

    // Adjoint: the same packing on ad<double> (struct copies carry .v and .a both ways; test code only).
    static constexpr auto adj = [](auto&... a) {
        static_assert(sizeof...(a) == N);
        aad::ad<double>* p[] = {&a...};
        aad::ad<double> u[n * n], west[n], east[n], south[n], north[n], rhs[n * n];
        std::size_t m = 0;
        for (auto& v : u) v = *p[m++];
        for (auto& v : west) v = *p[m++];
        for (auto& v : east) v = *p[m++];
        for (auto& v : south) v = *p[m++];
        for (auto& v : north) v = *p[m++];
        for (auto& v : rhs) v = *p[m++];
        stencil_inplace_adj<K, n>(u, west, east, south, north, rhs);
        m = 0;
        for (auto& v : u) *p[m++] = v;
        for (auto& v : west) *p[m++] = v;
        for (auto& v : east) *p[m++] = v;
        for (auto& v : south) *p[m++] = v;
        for (auto& v : north) *p[m++] = v;
        for (auto& v : rhs) *p[m++] = v;
    };
};

using case_k1_n1 = stencil_inplace_case<1, 1>;
using case_k2_n3 = stencil_inplace_case<2, 3>;
using case_k3_n4 = stencil_inplace_case<3, 4>;

static const auto spec_k1_n1 = case_k1_n1::make_spec("stencil_inplace<1,1>");
static const auto spec_k2_n3 = case_k2_n3::make_spec("stencil_inplace<2,3>");
static const auto spec_k3_n4 = case_k3_n4::make_spec("stencil_inplace<3,4>");

TEST_CASE("V1 finite difference: stencil_inplace<1,1>") { ::aad::verify::v1_io(spec_k1_n1, case_k1_n1::f, case_k1_n1::adj); }
TEST_CASE("V2 dot-product: stencil_inplace<1,1>") { ::aad::verify::v2_io(spec_k1_n1, case_k1_n1::f, case_k1_n1::adj); }
TEST_CASE("V3 contract: stencil_inplace<1,1>") { ::aad::verify::v3_io(spec_k1_n1, case_k1_n1::f, case_k1_n1::adj); }

TEST_CASE("V1 finite difference: stencil_inplace<2,3>") { ::aad::verify::v1_io(spec_k2_n3, case_k2_n3::f, case_k2_n3::adj); }
TEST_CASE("V2 dot-product: stencil_inplace<2,3>") { ::aad::verify::v2_io(spec_k2_n3, case_k2_n3::f, case_k2_n3::adj); }
TEST_CASE("V3 contract: stencil_inplace<2,3>") { ::aad::verify::v3_io(spec_k2_n3, case_k2_n3::f, case_k2_n3::adj); }

TEST_CASE("V1 finite difference: stencil_inplace<3,4>") { ::aad::verify::v1_io(spec_k3_n4, case_k3_n4::f, case_k3_n4::adj); }
TEST_CASE("V2 dot-product: stencil_inplace<3,4>") { ::aad::verify::v2_io(spec_k3_n4, case_k3_n4::f, case_k3_n4::adj); }
TEST_CASE("V3 contract: stencil_inplace<3,4>") { ::aad::verify::v3_io(spec_k3_n4, case_k3_n4::f, case_k3_n4::adj); }
