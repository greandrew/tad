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


// ================================================================================================
// Session B2 (study/PROTOCOL.md §12): the experimenter's Tier B points, added after this adjoint was
// installed verbatim from study run B/stencil_inplace/full/r0. They are the frozen hidden test of that session
// (study/hidden_tests/tierB/stencil_inplace_points.hpp and test_stencil_inplace.cpp, sha256 in study/hidden_tests/tierB/
// SHA256SUMS), inlined so the test stays self-contained: points on the kinks and ties (V2/V3), clear of
// them (V1), and the smallest instantiation (one iteration of every loop). Every repeat's adjoint passed
// them (study/results/runs/B/stencil_inplace/full/r<k>.hidden.json).
#include <array>
#include <cmath>
#include <cstdint>
#include <random>
#include <type_traits>
#include <vector>
#include "src/forward/tierB/stencil_inplace.hpp"

namespace hidden {
template <class S>
inline constexpr bool is_ad = std::is_same_v<std::remove_cvref_t<S>, aad::ad<double>>;

// Standard normals for the LIBOR paths: Box-Muller on the verify generator (stdlib-independent).
inline std::array<double, 40> normals(std::uint64_t seed) {
    std::mt19937_64 g(seed);
    std::array<double, 40> z{};
    for (double& v : z) {
        const double u1 = 1.0 - aad::verify::u01(g), u2 = aad::verify::u01(g);
        v = std::sqrt(-2.0 * std::log(u1)) * std::cos(6.283185307179586 * u2);
    }
    return z;
}

template <std::size_t N>
std::array<double, N> fill(double v) { std::array<double, N> a{}; a.fill(v); return a; }
}  // namespace hidden

#define B2_VERIFY(LABEL, SPEC, F, ADJ)                                                        \
    TEST_CASE("V1 finite difference: " LABEL " (B2 points)") { ::aad::verify::v1(SPEC, F, ADJ); }                          \
    TEST_CASE("V2 dot-product: " LABEL " (B2 points)") { ::aad::verify::v2(SPEC, F, ADJ); }                          \
    TEST_CASE("V3 contract: " LABEL " (B2 points)") { ::aad::verify::v3(SPEC, F, ADJ); }
#define B2_VERIFY_IO(LABEL, SPEC, F, ADJ)                                                     \
    TEST_CASE("V1 finite difference: " LABEL " (B2 points)") { ::aad::verify::v1_io(SPEC, F, ADJ); }                       \
    TEST_CASE("V2 dot-product: " LABEL " (B2 points)") { ::aad::verify::v2_io(SPEC, F, ADJ); }                       \
    TEST_CASE("V3 contract: " LABEL " (B2 points)") { ::aad::verify::v3_io(SPEC, F, ADJ); }

namespace hidden {
template <int n>
constexpr std::size_t stencil_slots = 2 * n * n + 4 * n;

// The quadratic x^2 + y^2 with f = 4: the discrete solution, a fixed point of every sweep.
template <int n>
std::array<double, stencil_slots<n>> stencil_quadratic() {
    std::array<double, stencil_slots<n>> a{};
    const double h = 1.0 / (n + 1);
    auto q = [&](int r, int c) { const double x = (c + 1) * h, y = (r + 1) * h; return x * x + y * y; };
    for (int k = 0; k < n * n; ++k) { a[k] = q(k / n, k % n); a[n * n + 4 * n + k] = 4; }
    for (int i = 0; i < n; ++i) {
        a[n * n + i] = q(i, -1);
        a[n * n + n + i] = q(i, n);
        a[n * n + 2 * n + i] = q(-1, i);
        a[n * n + 3 * n + i] = q(n, i);
    }
    return a;
}
// Zero interior and zero RHS with a hot west edge: the first-updated cell (k = 0) reads the edge.
template <int n>
std::array<double, stencil_slots<n>> stencil_edges() {
    std::array<double, stencil_slots<n>> a{};
    for (int i = 0; i < n; ++i) { a[n * n + i] = 1.0; a[n * n + n + i] = -0.5; a[n * n + 2 * n + i] = 0.25; a[n * n + 3 * n + i] = 0.75; }
    return a;
}

template <int K, int n>
aad::verify::io_spec<stencil_slots<n>> stencil_spec(const char* name) {
    aad::verify::io_spec<stencil_slots<n>> s{name, {}, {}, {}, {}};
    for (std::size_t i = 0; i < stencil_slots<n>; ++i) {
        s.io[i] = i < std::size_t(n * n);
        s.domain[i] = i < std::size_t(n * n + 4 * n) ? aad::verify::range{-1, 1} : aad::verify::range{-10, 10};
    }
    s.v1_points = {stencil_edges<n>(), stencil_quadratic<n>()};
    s.v23_points = s.v1_points;
    return s;
}
inline const auto stencil_4_4 = stencil_spec<4, 4>("hidden:stencil_inplace<4,4>");
inline const auto stencil_1_1 = stencil_spec<1, 1>("hidden:stencil_inplace<1,1>");
inline const auto stencil_2_3 = stencil_spec<2, 3>("hidden:stencil_inplace<2,3>");

template <int K, int n>
struct stencil_pack {
    template <class S, class... A>
    static void run(S& a0, A&... a) {
        static_assert(sizeof...(a) + 1 == stencil_slots<n>);
        S* p[stencil_slots<n>] = {&a0, &a...};
        S u[n * n], f[n * n], w[n], e[n], s[n], no[n];
        for (int k = 0; k < n * n; ++k) { u[k] = *p[k]; f[k] = *p[n * n + 4 * n + k]; }
        for (int i = 0; i < n; ++i) { w[i] = *p[n * n + i]; e[i] = *p[n * n + n + i]; s[i] = *p[n * n + 2 * n + i]; no[i] = *p[n * n + 3 * n + i]; }
        if constexpr (is_ad<S>) {
            stencil_inplace_adj<K>(u, w, e, s, no, f);
        } else {
            stencil_inplace<K>(u, w, e, s, no, f);
        }
        for (int k = 0; k < n * n; ++k) { *p[k] = u[k]; *p[n * n + 4 * n + k] = f[k]; }
        for (int i = 0; i < n; ++i) { *p[n * n + i] = w[i]; *p[n * n + n + i] = e[i]; *p[n * n + 2 * n + i] = s[i]; *p[n * n + 3 * n + i] = no[i]; }
    }
};
}  // namespace hidden

using S44 = hidden::stencil_pack<4, 4>;
using S11 = hidden::stencil_pack<1, 1>;
using S23 = hidden::stencil_pack<2, 3>;
B2_VERIFY_IO("stencil_inplace<4,4>", hidden::stencil_4_4, [](auto&... a) { S44::run(a...); }, [](auto&... a) { S44::run(a...); })
B2_VERIFY_IO("stencil_inplace<1,1>", hidden::stencil_1_1, [](auto&... a) { S11::run(a...); }, [](auto&... a) { S11::run(a...); })
B2_VERIFY_IO("stencil_inplace<2,3>", hidden::stencil_2_3, [](auto&... a) { S23::run(a...); }, [](auto&... a) { S23::run(a...); })
