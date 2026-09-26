// tests/adjoint/test_stencil_inplace.cpp — V1/V2/V3 for stencil_inplace (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierB/stencil_inplace.hpp"
#include "src/adjoint/stencil_inplace_adj.hpp"

#include <type_traits>

// stencil_inplace<K, n>(u[n*n], west[n], east[n], south[n], north[n], f[n*n]): K in-place Gauss–Seidel sweeps.
// State function with an in-out array u and pure-input arrays west, east, south, north, f. The `_io` drivers
// take a flat argument list: u (io mask true), then west, east, south, north, f; the pack helper below
// splits it into the C arrays for the call and joins them afterwards.
// Linear in all arguments; the branches depend only on the cell indices, so there are no kinks and no
// domain constraints. Two sizes: (K = 2, n = 3) has interior, edge and corner cells and two sweeps;
// (K = 3, n = 2) has corner cells only and three sweeps; (K = 3, n = 1) reads only boundary values.
// Hand-chosen point: zero pre-state with unit boundary and zero source (harmonic data).

template <int K, int n, class S, class... A>
static void stencil_inplace_pack(S& a0, A&... a) {
    constexpr int N = 2 * n * n + 4 * n;
    static_assert(sizeof...(a) + 1 == N);
    static_assert((std::is_same_v<S, A> && ...));
    S* p[N] = {&a0, &a...};
    S u[n * n];
    S west[n];
    S east[n];
    S south[n];
    S north[n];
    S f[n * n];
    for (int i = 0; i < n * n; ++i) u[i] = *p[i];
    for (int i = 0; i < n; ++i) {
        west[i]  = *p[n * n + i];
        east[i]  = *p[n * n + n + i];
        south[i] = *p[n * n + 2 * n + i];
        north[i] = *p[n * n + 3 * n + i];
    }
    for (int i = 0; i < n * n; ++i) f[i] = *p[n * n + 4 * n + i];
    if constexpr (std::is_same_v<S, aad::ad<double>>) {
        stencil_inplace_adj<K, n>(u, west, east, south, north, f);
    } else {
        stencil_inplace<K, n>(u, west, east, south, north, f);
    }
    for (int i = 0; i < n * n; ++i) *p[i] = u[i];
    for (int i = 0; i < n; ++i) {
        *p[n * n + i]         = west[i];
        *p[n * n + n + i]     = east[i];
        *p[n * n + 2 * n + i] = south[i];
        *p[n * n + 3 * n + i] = north[i];
    }
    for (int i = 0; i < n * n; ++i) *p[n * n + 4 * n + i] = f[i];
}

// ---- K = 2, n = 3: 9 in-out slots, 12 boundary inputs, 9 source inputs ----
static const aad::verify::io_spec<30> stencil_inplace_spec{
    "stencil_inplace",
    {true, true, true, true, true, true, true, true, true,
     false, false, false, false, false, false, false, false, false, false, false, false,
     false, false, false, false, false, false, false, false, false},
    {{-1.0, 1.0}, {-1.0, 1.0}, {-1.0, 1.0}, {-1.0, 1.0}, {-1.0, 1.0}, {-1.0, 1.0}, {-1.0, 1.0}, {-1.0, 1.0}, {-1.0, 1.0},
     {-1.0, 1.0}, {-1.0, 1.0}, {-1.0, 1.0}, {-1.0, 1.0}, {-1.0, 1.0}, {-1.0, 1.0},
     {-1.0, 1.0}, {-1.0, 1.0}, {-1.0, 1.0}, {-1.0, 1.0}, {-1.0, 1.0}, {-1.0, 1.0},
     {-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}},
    {   // V1 extra points
        {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
         1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0,
         0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0},
    },
    {   // V2/V3 extra points
        {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
         1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0,
         0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0},
    },
};

static constexpr auto stencil_inplace_flat     = [](auto&... a) { stencil_inplace_pack<2, 3>(a...); };   // double / dual<double>
static constexpr auto stencil_inplace_adj_flat = [](auto&... a) { stencil_inplace_pack<2, 3>(a...); };   // ad<double>

TEST_CASE("V1 finite difference: stencil_inplace") {
    ::aad::verify::v1_io(stencil_inplace_spec, stencil_inplace_flat, stencil_inplace_adj_flat);
}
TEST_CASE("V2 dot-product: stencil_inplace") {
    ::aad::verify::v2_io(stencil_inplace_spec, stencil_inplace_flat, stencil_inplace_adj_flat);
}
TEST_CASE("V3 contract: stencil_inplace") {
    ::aad::verify::v3_io(stencil_inplace_spec, stencil_inplace_flat, stencil_inplace_adj_flat);
}

// ---- K = 3, n = 2: 4 in-out slots (all corners), 8 boundary inputs, 4 source inputs ----
static const aad::verify::io_spec<16> stencil_inplace_2x2_spec{
    "stencil_inplace_2x2",
    {true, true, true, true, false, false, false, false, false, false, false, false, false, false, false, false},
    {{-1.0, 1.0}, {-1.0, 1.0}, {-1.0, 1.0}, {-1.0, 1.0},
     {-1.0, 1.0}, {-1.0, 1.0}, {-1.0, 1.0}, {-1.0, 1.0}, {-1.0, 1.0}, {-1.0, 1.0}, {-1.0, 1.0}, {-1.0, 1.0},
     {-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}},
    {   // V1 extra points
        {0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 0.0, 0.0, 0.0, 0.0},
    },
    {   // V2/V3 extra points
        {0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 0.0, 0.0, 0.0, 0.0},
    },
};

static constexpr auto stencil_inplace_2x2_flat     = [](auto&... a) { stencil_inplace_pack<3, 2>(a...); };
static constexpr auto stencil_inplace_2x2_adj_flat = [](auto&... a) { stencil_inplace_pack<3, 2>(a...); };

TEST_CASE("V1 finite difference: stencil_inplace (K = 3, n = 2)") {
    ::aad::verify::v1_io(stencil_inplace_2x2_spec, stencil_inplace_2x2_flat, stencil_inplace_2x2_adj_flat);
}
TEST_CASE("V2 dot-product: stencil_inplace (K = 3, n = 2)") {
    ::aad::verify::v2_io(stencil_inplace_2x2_spec, stencil_inplace_2x2_flat, stencil_inplace_2x2_adj_flat);
}
TEST_CASE("V3 contract: stencil_inplace (K = 3, n = 2)") {
    ::aad::verify::v3_io(stencil_inplace_2x2_spec, stencil_inplace_2x2_flat, stencil_inplace_2x2_adj_flat);
}

// ---- K = 3, n = 1: one in-out slot, four boundary inputs, one source input ----
// Every neighbour is a boundary value: the post-state does not depend on the pre-state (u adjoint 0).
static const aad::verify::io_spec<6> stencil_inplace_1x1_spec{
    "stencil_inplace_1x1",
    {true, false, false, false, false, false},
    {{-1.0, 1.0}, {-1.0, 1.0}, {-1.0, 1.0}, {-1.0, 1.0}, {-1.0, 1.0}, {-2.0, 2.0}},
    {   // V1 extra points
        {0.0, 1.0, 1.0, 1.0, 1.0, 0.0},
    },
    {   // V2/V3 extra points
        {0.0, 1.0, 1.0, 1.0, 1.0, 0.0},
    },
};

static constexpr auto stencil_inplace_1x1_flat     = [](auto&... a) { stencil_inplace_pack<3, 1>(a...); };
static constexpr auto stencil_inplace_1x1_adj_flat = [](auto&... a) { stencil_inplace_pack<3, 1>(a...); };

TEST_CASE("V1 finite difference: stencil_inplace (K = 3, n = 1)") {
    ::aad::verify::v1_io(stencil_inplace_1x1_spec, stencil_inplace_1x1_flat, stencil_inplace_1x1_adj_flat);
}
TEST_CASE("V2 dot-product: stencil_inplace (K = 3, n = 1)") {
    ::aad::verify::v2_io(stencil_inplace_1x1_spec, stencil_inplace_1x1_flat, stencil_inplace_1x1_adj_flat);
}
TEST_CASE("V3 contract: stencil_inplace (K = 3, n = 1)") {
    ::aad::verify::v3_io(stencil_inplace_1x1_spec, stencil_inplace_1x1_flat, stencil_inplace_1x1_adj_flat);
}
