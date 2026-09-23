// bench/adjoint_bench.cpp — cost of a derivative per point for the registered functions taken from
// L-Galaxies-AD (ring_fractions, sf_substeps) and the DESIGN §4 example (f_example):
//   plain       f<double>                      one function evaluation
//   dual        f<dual<double>>                one tangent direction (forward mode)
//   f_adj       hand-derived adjoint           one seed: forward sweep + reverse sweep, all inputs
//   codi fwd    codi::RealForward              one tangent direction (CoDiPack, as used by L-Galaxies-AD)
//   codi rev    codi::RealReverse tape         record + one seed evaluated (tape reset per point)
// CoDiPack columns appear when the build is configured with -DAAD_CODIPACK_DIR=<codipack include dir>.
// Built at -O2 like forward_bench; registered with ctest as bench_adjoint; exits 0 always.
#include <aad/aad.hpp>

#if defined(AAD_HAVE_CODIPACK)
#include <codi.hpp>
// The forward functions call aad::sin etc.; route those to CoDiPack for CoDiPack scalar types.
// Declared before the forward headers so the qualified calls inside the templates find them.
namespace aad {
template <class C>
concept codi_like = requires(const C& c) { c.getValue(); } && !IsExpr<C>;
template <codi_like C> auto sin(const C& x)  { return codi::sin(x); }
template <codi_like C> auto cos(const C& x)  { return codi::cos(x); }
template <codi_like C> auto exp(const C& x)  { return codi::exp(x); }
template <codi_like C> auto log(const C& x)  { return codi::log(x); }
template <codi_like C> auto sqrt(const C& x) { return codi::sqrt(x); }
template <codi_like A, codi_like B> auto pow(const A& x, const B& y) { return codi::pow(x, y); }
template <codi_like A, codi_like B> auto max(const A& x, const B& y) { return codi::max(x, y); }
template <codi_like A, codi_like B> auto min(const A& x, const B& y) { return codi::min(x, y); }
}  // namespace aad
#endif

#include "src/forward/f_example.hpp"
#include "src/forward/ring_fractions.hpp"
#include "src/forward/sf_substeps.hpp"
#include "src/adjoint/f_example_adj.hpp"
#include "src/adjoint/ring_fractions_adj.hpp"
#include "src/adjoint/sf_substeps_adj.hpp"

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <random>
#include <vector>

namespace {

constexpr std::size_t N = std::size_t(1) << 16;
constexpr int reps = 10;

using aad::ad;
using D = aad::dual<double>;

double sink = 0.0;

// Minimum wall time over reps of body() (which returns a checksum), in ns per point.
template <class F>
double ns_per_point(F&& body, double& sum) {
    double best = 1e300;
    for (int r = 0; r < reps; ++r) {
        const auto t0 = std::chrono::steady_clock::now();
        sum = body();
        const auto t1 = std::chrono::steady_clock::now();
        best = std::min(best, std::chrono::duration<double, std::nano>(t1 - t0).count());
    }
    return best / double(N);
}

struct row {
    const char* name;
    int n_in, n_out;
    double plain = 0, dual = 0, adj = 0, codi_fwd = -1, codi_rev = -1;
};

std::vector<double> uniform(std::mt19937_64& g, double lo, double hi) {
    std::uniform_real_distribution<double> u(lo, hi);
    std::vector<double> v(N);
    for (auto& x : v) x = u(g);
    return v;
}

void print(const row& r) {
    std::printf("  %-14s %3d %3d  %9.1f %9.1f %9.1f  %8.2f", r.name, r.n_in, r.n_out, r.plain, r.dual, r.adj, r.adj / r.plain);
    if (r.codi_fwd >= 0) std::printf("  %9.1f %9.1f  %8.2f", r.codi_fwd, r.codi_rev, r.codi_rev / r.adj);
    else std::printf("  %9s %9s  %8s", "n/a", "n/a", "n/a");
    std::printf("\n");
}

void print_jacobian(const row& r) {
    // Full Jacobian: tangent needs n_in directions, adjoint needs n_out seeds.
    const double tang = r.dual * r.n_in, adjo = r.adj * r.n_out;
    std::printf("  %-14s %3d x %-3d  tangent %9.1f  adjoint %9.1f  adjoint/tangent %6.2f", r.name, r.n_in, r.n_out, tang, adjo, adjo / tang);
    if (r.codi_fwd >= 0) std::printf("  | codi tangent %9.1f  codi reverse(1 seed x n_out) %9.1f", r.codi_fwd * r.n_in, r.codi_rev * r.n_out);
    std::printf("\n");
}

}  // namespace

int main() {
    std::mt19937_64 g(0x5e551004);

    // ---- f_example: (x1, x2) -> y --------------------------------------------------------------
    row fe{"f_example", 2, 1};
    {
        const auto x1 = uniform(g, -2.0, 2.0), x2 = uniform(g, -2.0, 2.0);
        double s;
        fe.plain = ns_per_point([&] { double a = 0; for (std::size_t i = 0; i < N; ++i) a += f_example(x1[i], x2[i]); return a; }, s); sink += s;
        fe.dual  = ns_per_point([&] { double a = 0; for (std::size_t i = 0; i < N; ++i) a += f_example(D(x1[i], 1.0), D(x2[i])).d; return a; }, s); sink += s;
        fe.adj   = ns_per_point([&] { double a = 0; for (std::size_t i = 0; i < N; ++i) {
                       ad<double> p(x1[i]), q(x2[i]), y; y.a = 1.0; f_example_adj(p, q, y); a += p.a + q.a; } return a; }, s); sink += s;
#if defined(AAD_HAVE_CODIPACK)
        using F = codi::RealForward;
        fe.codi_fwd = ns_per_point([&] { double a = 0; for (std::size_t i = 0; i < N; ++i) {
                          F p(x1[i]); p.setGradient(1.0); a += f_example(p, F(x2[i])).getGradient(); } return a; }, s); sink += s;
        using R = codi::RealReverse;
        auto& tape = R::getTape();
        tape.setActive();
        fe.codi_rev = ns_per_point([&] { double a = 0; for (std::size_t i = 0; i < N; ++i) {
                          R p(x1[i]), q(x2[i]); tape.registerInput(p); tape.registerInput(q);
                          R y = f_example(p, q); tape.registerOutput(y); y.setGradient(1.0); tape.evaluate();
                          a += p.getGradient() + q.getGradient(); tape.reset(); } return a; }, s); sink += s;
        tape.setPassive();
#endif
    }

    // ---- ring_fractions: (spin0, spin1, spin2, vmax, fraction) -> frac[12] ---------------------
    row rf{"ring_fractions", 5, ring_count};
    {
        const auto s0 = uniform(g, 0.3, 1.5), s1 = uniform(g, 0.3, 1.5), s2 = uniform(g, 0.3, 1.5);
        const auto vm = uniform(g, 100.0, 300.0), fr = uniform(g, 0.1, 1.0);
        double s;
        rf.plain = ns_per_point([&] { double a = 0; for (std::size_t i = 0; i < N; ++i) {
                       double f[ring_count]; ring_fractions(s0[i], s1[i], s2[i], vm[i], fr[i], f); a += f[0] + f[11]; } return a; }, s); sink += s;
        rf.dual  = ns_per_point([&] { double a = 0; for (std::size_t i = 0; i < N; ++i) {
                       D f[ring_count]; ring_fractions(D(s0[i], 1.0), D(s1[i]), D(s2[i]), D(vm[i]), D(fr[i]), f); a += f[0].d + f[11].d; } return a; }, s); sink += s;
        rf.adj   = ns_per_point([&] { double a = 0; for (std::size_t i = 0; i < N; ++i) {
                       ad<double> p0(s0[i]), p1(s1[i]), p2(s2[i]), v(vm[i]), q(fr[i]), f[ring_count]; f[0].a = 1.0;
                       ring_fractions_adj(p0, p1, p2, v, q, f); a += p0.a + v.a + q.a; } return a; }, s); sink += s;
#if defined(AAD_HAVE_CODIPACK)
        using F = codi::RealForward;
        rf.codi_fwd = ns_per_point([&] { double a = 0; for (std::size_t i = 0; i < N; ++i) {
                          F p0(s0[i]); p0.setGradient(1.0); F f[ring_count];
                          ring_fractions(p0, F(s1[i]), F(s2[i]), F(vm[i]), F(fr[i]), f); a += f[0].getGradient() + f[11].getGradient(); } return a; }, s); sink += s;
        using R = codi::RealReverse;
        auto& tape = R::getTape();
        tape.setActive();
        rf.codi_rev = ns_per_point([&] { double a = 0; for (std::size_t i = 0; i < N; ++i) {
                          R p0(s0[i]), p1(s1[i]), p2(s2[i]), v(vm[i]), q(fr[i]);
                          tape.registerInput(p0); tape.registerInput(p1); tape.registerInput(p2); tape.registerInput(v); tape.registerInput(q);
                          R f[ring_count]; ring_fractions(p0, p1, p2, v, q, f); tape.registerOutput(f[0]); f[0].setGradient(1.0); tape.evaluate();
                          a += p0.getGradient() + v.getGradient() + q.getGradient(); tape.reset(); } return a; }, s); sink += s;
        tape.setPassive();
#endif
    }

    // ---- sf_substeps: 3 in-out state slots + 9 inputs, 20 substeps ------------------------------
    row sf{"sf_substeps", 12, 3};
    {
        const auto cold = uniform(g, 1.0, 5.0), stars = uniform(g, 1.0, 10.0), hot = uniform(g, 5.0, 50.0);
        const auto vmax = uniform(g, 150.0, 250.0), vvir = uniform(g, 150.0, 250.0), rgas = uniform(g, 0.005, 0.02);
        const auto sfe = uniform(g, 0.03, 0.1), crit = uniform(g, 0.1, 0.2), eps = uniform(g, 3.0, 8.0);
        const auto vpre = uniform(g, 80.0, 150.0), slope = uniform(g, 2.0, 4.0), eta = uniform(g, 1e6, 5e6);
        double s;
        sf.plain = ns_per_point([&] { double a = 0; for (std::size_t i = 0; i < N; ++i) {
                       double c = cold[i], st = stars[i], h = hot[i];
                       sf_substeps(c, st, h, vmax[i], vvir[i], rgas[i], sfe[i], crit[i], eps[i], vpre[i], slope[i], eta[i]); a += c + st + h; } return a; }, s); sink += s;
        sf.dual  = ns_per_point([&] { double a = 0; for (std::size_t i = 0; i < N; ++i) {
                       D c(cold[i], 1.0), st(stars[i]), h(hot[i]);
                       sf_substeps(c, st, h, D(vmax[i]), D(vvir[i]), D(rgas[i]), D(sfe[i]), D(crit[i]), D(eps[i]), D(vpre[i]), D(slope[i]), D(eta[i]));
                       a += c.d + st.d + h.d; } return a; }, s); sink += s;
        sf.adj   = ns_per_point([&] { double a = 0; for (std::size_t i = 0; i < N; ++i) {
                       ad<double> c(cold[i]), st(stars[i]), h(hot[i]), a1(vmax[i]), a2(vvir[i]), a3(rgas[i]), a4(sfe[i]), a5(crit[i]), a6(eps[i]), a7(vpre[i]), a8(slope[i]), a9(eta[i]);
                       c.a = 1.0; sf_substeps_adj(c, st, h, a1, a2, a3, a4, a5, a6, a7, a8, a9);
                       a += c.a + st.a + h.a + a1.a + a4.a + a9.a; } return a; }, s); sink += s;
#if defined(AAD_HAVE_CODIPACK)
        using F = codi::RealForward;
        sf.codi_fwd = ns_per_point([&] { double a = 0; for (std::size_t i = 0; i < N; ++i) {
                          F c(cold[i]); c.setGradient(1.0); F st(stars[i]), h(hot[i]);
                          sf_substeps(c, st, h, F(vmax[i]), F(vvir[i]), F(rgas[i]), F(sfe[i]), F(crit[i]), F(eps[i]), F(vpre[i]), F(slope[i]), F(eta[i]));
                          a += c.getGradient() + st.getGradient() + h.getGradient(); } return a; }, s); sink += s;
        using R = codi::RealReverse;
        auto& tape = R::getTape();
        tape.setActive();
        sf.codi_rev = ns_per_point([&] { double a = 0; for (std::size_t i = 0; i < N; ++i) {
                          R c0(cold[i]), s0(stars[i]), h0(hot[i]);
                          R p[9] = {vmax[i], vvir[i], rgas[i], sfe[i], crit[i], eps[i], vpre[i], slope[i], eta[i]};
                          tape.registerInput(c0); tape.registerInput(s0); tape.registerInput(h0);
                          for (auto& v : p) tape.registerInput(v);
                          R c = c0, st = s0, h = h0;   // keep handles to the pre-state inputs
                          sf_substeps(c, st, h, p[0], p[1], p[2], p[3], p[4], p[5], p[6], p[7], p[8]);
                          tape.registerOutput(c); c.setGradient(1.0); tape.evaluate();
                          a += c0.getGradient() + s0.getGradient() + h0.getGradient() + p[0].getGradient() + p[3].getGradient() + p[8].getGradient();
                          tape.reset(); } return a; }, s); sink += s;
        tape.setPassive();
#endif
    }

    std::printf("adjoint_bench: N=%zu points, reps=%d, min ns per point (checksum %.6g)\n", N, reps, sink);
    std::printf("  %-14s %3s %3s  %9s %9s %9s  %8s  %9s %9s  %8s\n", "function", "in", "out", "plain", "dual", "f_adj", "adj/plain", "codi fwd", "codi rev", "rev/adj");
    print(fe); print(rf); print(sf);
    std::printf("full Jacobian per point (ns): tangent = dual x n_in, adjoint = f_adj x n_out\n");
    print_jacobian(fe); print_jacobian(rf); print_jacobian(sf);
#if !defined(AAD_HAVE_CODIPACK)
    std::printf("  (CoDiPack columns: configure with -DAAD_CODIPACK_DIR=<codipack include dir>)\n");
#endif
    return 0;
}
