// tests/adjoint/test_stencil_inplace.cpp — V1/V2/V3 for stencil_inplace (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierB/stencil_inplace.hpp"
#include "src/adjoint/stencil_inplace_adj.hpp"

#include <type_traits>

// stencil_inplace<K, n>(u[n*n], west[n], east[n], south[n], north[n], f[n*n]): K Gauss-Seidel sweeps of the 5-point
// Laplacian, u updated in place. State function with an in-out array u and five pure-input arrays. The test fixes
// K = 3 (state carried across sweeps) and n = 3 (corner, edge and centre cells: every arm of the four index
// predicates c > 0, c < n-1, r > 0, r < n-1 is taken). The `_io` drivers take a flat argument list:
// 0..8 u (io mask true), 9..11 west, 12..14 east, 15..17 south, 18..20 north, 21..29 f; the lambdas below pack them
// into the C arrays for the call and unpack afterwards.
// Linear in all arguments: the branches depend only on the cell indices, no kinks, no domain constraints.
// Domain u, boundaries in [-1, 1], f in [-4, 4] (h^2 = 1/16, so h^2 f is comparable to the neighbour sum).
// Hand-chosen points: zero start with unit boundaries and f = 0 (the constant harmonic solution u = 1 is a fixed
// point of the sweep), and zero boundaries with f = 1 (Poisson start from rest).
constexpr int st_K = 3;
constexpr int st_n = 3;
constexpr int st_nn = st_n * st_n;
constexpr int st_args = 2 * st_nn + 4 * st_n;

static const aad::verify::io_spec<st_args> stencil_inplace_spec{
    "stencil_inplace",
    {true, true, true, true, true, true, true, true, true,
     false, false, false, false, false, false, false, false, false, false, false, false,
     false, false, false, false, false, false, false, false, false},
    {{-1.0, 1.0}, {-1.0, 1.0}, {-1.0, 1.0}, {-1.0, 1.0}, {-1.0, 1.0}, {-1.0, 1.0}, {-1.0, 1.0}, {-1.0, 1.0}, {-1.0, 1.0},
     {-1.0, 1.0}, {-1.0, 1.0}, {-1.0, 1.0}, {-1.0, 1.0}, {-1.0, 1.0}, {-1.0, 1.0},
     {-1.0, 1.0}, {-1.0, 1.0}, {-1.0, 1.0}, {-1.0, 1.0}, {-1.0, 1.0}, {-1.0, 1.0},
     {-4.0, 4.0}, {-4.0, 4.0}, {-4.0, 4.0}, {-4.0, 4.0}, {-4.0, 4.0}, {-4.0, 4.0}, {-4.0, 4.0}, {-4.0, 4.0}, {-4.0, 4.0}},
    {   // V1 extra points
        {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
         1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0,
         0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0},                    // unit boundaries, f = 0
        {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
         0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
         1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0},                    // zero boundaries, f = 1
    },
    {   // V2/V3 extra points
        {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
         1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0,
         0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0},
        {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
         0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
         1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0},
    },
};

// Pack the flat slots into u[], west[], east[], south[], north[], f[], call, unpack (struct copies carry .v and .a
// both ways; test code only).
template <class S, class... A>
static void stencil_inplace_pack(S& a0, A&... a) {
    static_assert(sizeof...(a) + 1 == st_args);
    static_assert((std::is_same_v<S, A> && ...));
    S* p[st_args] = {&a0, &a...};
    S u[st_nn];
    S west[st_n];
    S east[st_n];
    S south[st_n];
    S north[st_n];
    S f[st_nn];
    for (int i = 0; i < st_nn; ++i) { u[i] = *p[i]; f[i] = *p[st_nn + 4 * st_n + i]; }
    for (int i = 0; i < st_n; ++i) {
        west[i]  = *p[st_nn + i];
        east[i]  = *p[st_nn + st_n + i];
        south[i] = *p[st_nn + 2 * st_n + i];
        north[i] = *p[st_nn + 3 * st_n + i];
    }
    if constexpr (std::is_same_v<S, aad::ad<double>>) {
        stencil_inplace_adj<st_K, st_n>(u, west, east, south, north, f);
    } else {
        stencil_inplace<st_K, st_n>(u, west, east, south, north, f);
    }
    for (int i = 0; i < st_nn; ++i) { *p[i] = u[i]; *p[st_nn + 4 * st_n + i] = f[i]; }
    for (int i = 0; i < st_n; ++i) {
        *p[st_nn + i]            = west[i];
        *p[st_nn + st_n + i]     = east[i];
        *p[st_nn + 2 * st_n + i] = south[i];
        *p[st_nn + 3 * st_n + i] = north[i];
    }
}

static constexpr auto stencil_inplace_flat     = [](auto&... a) { stencil_inplace_pack(a...); };   // double / dual<double>
static constexpr auto stencil_inplace_adj_flat = [](auto&... a) { stencil_inplace_pack(a...); };   // ad<double>

TEST_CASE("V1 finite difference: stencil_inplace") {
    ::aad::verify::v1_io(stencil_inplace_spec, stencil_inplace_flat, stencil_inplace_adj_flat);
}
TEST_CASE("V2 dot-product: stencil_inplace") {
    ::aad::verify::v2_io(stencil_inplace_spec, stencil_inplace_flat, stencil_inplace_adj_flat);
}
TEST_CASE("V3 contract: stencil_inplace") {
    ::aad::verify::v3_io(stencil_inplace_spec, stencil_inplace_flat, stencil_inplace_adj_flat);
}
