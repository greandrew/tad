// study/bench/functions.hpp — the flat per-function wrappers the study's timing harness drives
// (study/PROTOCOL.md §Performance protocol). One generic host loop (perf_bench.cpp) and one generic
// kernel (perf_bench.cu) time every entry of `study_functions()` through this interface:
//
//   struct <name>_fn {
//     static constexpr const char* name; static constexpr int n_in, n_out;
//     static constexpr double lo[n_in], hi[n_in];              // input domain (from the test spec)
//     AAD_HD static void primal(const double* x, double* y);   // y[0..n_out) = f(x[0..n_in))
//     AAD_HD static void adjoint(const double* x, double* g, double* y);
//         // seed every output with 1, run f_adj once, g[i] = sum_k d y_k / d x_i, y = value
//   };
//
// Adding a function = adding one struct here and one line in study_functions(). The wrappers do
// only what the caller of a kernel would do (build ad<double> leaves, seed, call, read .a), so the
// adjoint/primal ratio is the cost of the derived adjoint itself. In-out (state) functions treat
// the in-out slots as inputs whose post-state is the output (DESIGN §4).
#pragma once
#include <aad/aad.hpp>
#include "src/forward/f_example.hpp"
#include "src/forward/poly.hpp"
#include "src/forward/rational.hpp"
#include "src/forward/chain.hpp"
#include "src/forward/attenuate.hpp"
#include "src/forward/clamp_pow.hpp"
#include "src/forward/exponential_tail.hpp"
#include "src/forward/ring_fractions.hpp"
#include "src/forward/sf_substeps.hpp"
#include "src/adjoint/f_example_adj.hpp"
#include "src/adjoint/poly_adj.hpp"
#include "src/adjoint/rational_adj.hpp"
#include "src/adjoint/chain_adj.hpp"
#include "src/adjoint/attenuate_adj.hpp"
#include "src/adjoint/clamp_pow_adj.hpp"
#include "src/adjoint/exponential_tail_adj.hpp"
#include "src/adjoint/ring_fractions_adj.hpp"
#include "src/adjoint/sf_substeps_adj.hpp"

namespace study {

using aad::ad;

// Scalar-return functions of N inputs: one macro per function. Domain = the test's random domain.
#define STUDY_SCALAR_FN(NAME, N, LO, HI)                                                   \
    struct NAME##_fn {                                                                     \
        static constexpr const char* name = #NAME;                                         \
        static constexpr int n_in = N, n_out = 1;                                          \
        static constexpr double lo[N] = LO, hi[N] = HI;                                    \
        template <std::size_t... I>                                                        \
        AAD_HD static double call(const double* x, std::index_sequence<I...>) { return NAME(x[I]...); } \
        template <std::size_t... I>                                                        \
        AAD_HD static void call_adj(ad<double>* a, ad<double>& y, std::index_sequence<I...>) { NAME##_adj(a[I]..., y); } \
        AAD_HD static void primal(const double* x, double* y) { y[0] = call(x, std::make_index_sequence<N>{}); } \
        AAD_HD static void adjoint(const double* x, double* g, double* y) {                \
            ad<double> a[N];                                                               \
            for (int i = 0; i < N; ++i) a[i] = ad<double>(x[i]);                           \
            ad<double> out; out.a = 1.0;                                                   \
            call_adj(a, out, std::make_index_sequence<N>{});                               \
            for (int i = 0; i < N; ++i) g[i] = a[i].a;                                     \
            y[0] = out.v;                                                                  \
        }                                                                                  \
    };

#define STUDY_D2(a, b) {a, b}
STUDY_SCALAR_FN(f_example, 2, STUDY_D2(-2.0, -2.0), STUDY_D2(2.0, 2.0))
STUDY_SCALAR_FN(poly, 2, STUDY_D2(-2.0, -2.0), STUDY_D2(2.0, 2.0))
STUDY_SCALAR_FN(rational, 2, STUDY_D2(-2.0, -2.0), STUDY_D2(2.0, 2.0))
STUDY_SCALAR_FN(chain, 2, STUDY_D2(-2.0, 0.5), STUDY_D2(2.0, 2.5))
STUDY_SCALAR_FN(attenuate, 2, STUDY_D2(-2.0, 0.5), STUDY_D2(2.0, 3.0))
STUDY_SCALAR_FN(clamp_pow, 2, STUDY_D2(0.5, 0.5), STUDY_D2(3.0, 3.0))
#define STUDY_D1(a) {a}
STUDY_SCALAR_FN(exponential_tail, 1, STUDY_D1(0.001), STUDY_D1(5.0))

// ring_fractions: 5 inputs -> frac[12] (array output); adjoint seeds every ring with 1.
struct ring_fractions_fn {
    static constexpr const char* name = "ring_fractions";
    static constexpr int n_in = 5, n_out = ring_count;
    static constexpr double lo[5] = {0.3, 0.3, 0.3, 100.0, 0.1}, hi[5] = {1.5, 1.5, 1.5, 300.0, 1.0};
    AAD_HD static void primal(const double* x, double* y) { ring_fractions(x[0], x[1], x[2], x[3], x[4], *reinterpret_cast<double (*)[ring_count]>(y)); }
    AAD_HD static void adjoint(const double* x, double* g, double* y) {
        ad<double> a0(x[0]), a1(x[1]), a2(x[2]), a3(x[3]), a4(x[4]), f[ring_count];
        for (int k = 0; k < ring_count; ++k) f[k].a = 1.0;
        ring_fractions_adj(a0, a1, a2, a3, a4, f);
        g[0] = a0.a; g[1] = a1.a; g[2] = a2.a; g[3] = a3.a; g[4] = a4.a;
        for (int k = 0; k < ring_count; ++k) y[k] = f[k].v;
    }
};

// sf_substeps: 3 in-out slots + 9 inputs; outputs are the 3 post-states, each seeded with 1.
struct sf_substeps_fn {
    static constexpr const char* name = "sf_substeps";
    static constexpr int n_in = 12, n_out = 3;
    static constexpr double lo[12] = {1.0, 1.0, 5.0, 150.0, 150.0, 0.005, 0.03, 0.1, 3.0, 80.0, 2.0, 1.0e6};
    static constexpr double hi[12] = {5.0, 10.0, 50.0, 250.0, 250.0, 0.02, 0.1, 0.2, 8.0, 150.0, 4.0, 5.0e6};
    AAD_HD static void primal(const double* x, double* y) {
        double c = x[0], s = x[1], h = x[2];
        sf_substeps(c, s, h, x[3], x[4], x[5], x[6], x[7], x[8], x[9], x[10], x[11]);
        y[0] = c; y[1] = s; y[2] = h;
    }
    AAD_HD static void adjoint(const double* x, double* g, double* y) {
        ad<double> a[12];
        for (int i = 0; i < 12; ++i) a[i] = ad<double>(x[i]);
        a[0].a = a[1].a = a[2].a = 1.0;
        sf_substeps_adj(a[0], a[1], a[2], a[3], a[4], a[5], a[6], a[7], a[8], a[9], a[10], a[11]);
        for (int i = 0; i < 12; ++i) g[i] = a[i].a;
        y[0] = a[0].v; y[1] = a[1].v; y[2] = a[2].v;
    }
};

// The driver instantiates `Visitor::template run<Fn>()` for every registered function whose name
// matches the request (empty request = all).
template <class Visitor>
void study_functions(Visitor& v) {
    v.template run<f_example_fn>();
    v.template run<poly_fn>();
    v.template run<rational_fn>();
    v.template run<chain_fn>();
    v.template run<attenuate_fn>();
    v.template run<clamp_pow_fn>();
    v.template run<exponential_tail_fn>();
    v.template run<ring_fractions_fn>();
    v.template run<sf_substeps_fn>();
}

}  // namespace study
