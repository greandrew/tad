// study/hidden_tests/tierB/stencil_inplace_points.hpp — hidden-test specs and pack for stencil_inplace.
// Flat slots: [u: n*n, io][west: n][east: n][south: n][north: n][f: n*n].
#pragma once
#include "hidden_common.hpp"
#include "src/forward/tierB/stencil_inplace.hpp"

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
