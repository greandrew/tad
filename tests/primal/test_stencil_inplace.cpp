// tests/primal/test_stencil_inplace.cpp — stencil_inplace against Gauss-Seidel on a ghost-cell grid.
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "primal_common.hpp"
#include "src/forward/tierB/stencil_inplace.hpp"

#include <vector>

namespace {
// Reference: an (n+2)^2 array whose outer ring holds the boundary; sweep rows south to north,
// columns west to east, in place.
template <int n>
std::vector<double> reference(const double (&u)[n * n], const double (&w)[n], const double (&e)[n],
                              const double (&s)[n], const double (&no)[n], const double (&f)[n * n], int K) {
    const int G = n + 2;
    std::vector<double> a(G * G, 0.0);
    auto at = [&](int r, int c) -> double& { return a[(r + 1) * G + (c + 1)]; };
    for (int r = 0; r < n; ++r) { at(r, -1) = w[r]; at(r, n) = e[r]; }
    for (int c = 0; c < n; ++c) { at(-1, c) = s[c]; at(n, c) = no[c]; }
    for (int k = 0; k < n * n; ++k) at(k / n, k % n) = u[k];
    const double h = 1.0 / (n + 1);
    for (int it = 0; it < K; ++it)
        for (int r = 0; r < n; ++r)
            for (int c = 0; c < n; ++c)
                at(r, c) = 0.25 * (at(r, c - 1) + at(r, c + 1) + at(r - 1, c) + at(r + 1, c) - h * h * f[r * n + c]);
    std::vector<double> out(n * n);
    for (int k = 0; k < n * n; ++k) out[k] = at(k / n, k % n);
    return out;
}

template <int K, int n>
void check_random(std::uint64_t seed) {
    std::mt19937_64 g(seed);
    for (int t = 0; t < 200; ++t) {
        double u[n * n], f[n * n], w[n], e[n], s[n], no[n];
        for (int k = 0; k < n * n; ++k) { u[k] = primal::uniform(g, -1, 1); f[k] = primal::uniform(g, -10, 10); }
        for (int i = 0; i < n; ++i) { w[i] = primal::uniform(g, -1, 1); e[i] = primal::uniform(g, -1, 1); s[i] = primal::uniform(g, -1, 1); no[i] = primal::uniform(g, -1, 1); }
        const std::vector<double> ref = reference<n>(u, w, e, s, no, f, K);
        stencil_inplace<K>(u, w, e, s, no, f);
        for (int k = 0; k < n * n; ++k) CHECK(primal::close(u[k], ref[k], 1e-13));
    }
}

// The quadratic q(x, y) = x^2 + y^2 on the grid x = (c+1)h, y = (r+1)h: the 5-point Laplacian is exact
// on quadratics, so with f = 4 and boundary values from q it is the discrete solution.
template <int n>
struct quadratic {
    double u[n * n], f[n * n], w[n], e[n], s[n], no[n];
    quadratic() {
        const double h = 1.0 / (n + 1);
        auto q = [&](int r, int c) { const double x = (c + 1) * h, y = (r + 1) * h; return x * x + y * y; };
        for (int k = 0; k < n * n; ++k) { u[k] = q(k / n, k % n); f[k] = 4; }
        for (int i = 0; i < n; ++i) { w[i] = q(i, -1); e[i] = q(i, n); s[i] = q(-1, i); no[i] = q(n, i); }
    }
};
}  // namespace

TEST_CASE("stencil_inplace: matches the ghost-cell reference") {
    check_random<4, 4>(1);
    check_random<1, 1>(2);
    check_random<2, 3>(3);
}

TEST_CASE("stencil_inplace: the quadratic is a fixed point and the limit from zero") {
    quadratic<4> q;
    double u[16];
    for (int k = 0; k < 16; ++k) u[k] = q.u[k];
    stencil_inplace<4>(u, q.w, q.e, q.s, q.no, q.f);
    for (int k = 0; k < 16; ++k) CHECK(primal::close(u[k], q.u[k], 1e-14));
    for (int k = 0; k < 16; ++k) u[k] = 0;
    stencil_inplace<400>(u, q.w, q.e, q.s, q.no, q.f);
    for (int k = 0; k < 16; ++k) CHECK(primal::close(u[k], q.u[k], 1e-12));
}

TEST_CASE("stencil_inplace: dual and float instantiations") {
    quadratic<4> q;
    aad::dual<double> u[16], f[16], w[4], e[4], s[4], no[4];
    float uf[16], ff[16], wf[4], ef[4], sf[4], nof[4];
    for (int k = 0; k < 16; ++k) { u[k] = 0.1 * k; f[k] = q.f[k]; uf[k] = float(0.1 * k); ff[k] = float(q.f[k]); }
    for (int i = 0; i < 4; ++i) { w[i] = q.w[i]; e[i] = q.e[i]; s[i] = q.s[i]; no[i] = q.no[i]; wf[i] = float(q.w[i]); ef[i] = float(q.e[i]); sf[i] = float(q.s[i]); nof[i] = float(q.no[i]); }
    double ud[16];
    for (int k = 0; k < 16; ++k) ud[k] = 0.1 * k;
    stencil_inplace<4>(u, w, e, s, no, f);
    stencil_inplace<4>(ud, q.w, q.e, q.s, q.no, q.f);
    stencil_inplace<4>(uf, wf, ef, sf, nof, ff);
    for (int k = 0; k < 16; ++k) { CHECK(u[k].v == ud[k]); CHECK(primal::close(uf[k], ud[k], 1e-5)); }
}
