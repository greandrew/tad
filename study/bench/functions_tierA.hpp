// study/bench/functions_tierA.hpp — Tier A (GradBench) wrappers for the study's host timing harness
// (study/PROTOCOL.md §8, §11). Same interface as functions.hpp, plus what large Tier A calls need:
//   base              the registered function (adjoint file src/adjoint/<base>_adj.hpp)
//   points            points per pass (a gmm_loglik<64,100> call has 214 564 inputs)
//   domain(i, lo, hi) per-input sampling range (no n_in-sized constexpr tables)
// Sizes are GradBench's: gmm on grid points (d, k) of the eval's default grid, ba's fixed blocks,
// llsq m = 128, ode n in {1000, 10000, 100000}. Data inputs (x, feat, t) are sampled like the other
// inputs and passed as the R7 constants; their gradient slots stay 0. Host only: at these sizes the
// adjoints' per-call storage (R5 local arrays) does not fit device per-thread local memory.
#pragma once
#include <aad/aad.hpp>
#include <cstddef>
#include "src/forward/gradbench/gmm_loglik.hpp"
#include "src/forward/gradbench/gmm_log_wishart.hpp"
#include "src/forward/gradbench/ba_reproj.hpp"
#include "src/forward/gradbench/ba_weight.hpp"
#include "src/forward/gradbench/llsq_term.hpp"
#include "src/forward/gradbench/ode_rk4_step.hpp"
#include "src/adjoint/gmm_beta_adj.hpp"
#include "src/adjoint/gmm_loglik_adj.hpp"
#include "src/adjoint/gmm_log_wishart_adj.hpp"
#include "src/adjoint/ba_reproj_adj.hpp"
#include "src/adjoint/ba_weight_adj.hpp"
#include "src/adjoint/llsq_term_adj.hpp"
#include "src/adjoint/ode_rk4_step_adj.hpp"

namespace study::tierA {

using aad::ad;

template <int N>
inline void load(ad<double> (&a)[N], const double* x) { for (int i = 0; i < N; ++i) a[i] = ad<double>(x[i]); }
template <int N>
inline void store(const ad<double> (&a)[N], double* g) { for (int i = 0; i < N; ++i) g[i] = a[i].a; }
template <int N>
inline const double (&arr(const double* p))[N] { return *reinterpret_cast<const double (*)[N]>(p); }
template <int N>
inline double (&arr_mut(double* p))[N] { return *reinterpret_cast<double (*)[N]>(p); }

// ---- gmm: inputs alpha[K] mu[KD] q[KD] l[KL] x[D] (x is data) --------------------------------------
template <int D, int K>
struct gmm_layout {
    static constexpr int L = D * (D - 1) / 2;
    static constexpr int oa = 0, om = K, oq = K + K * D, ol = K + 2 * K * D, ox = K + 2 * K * D + K * L;
    static constexpr int n_in = ox + D;
    static void domain(int i, double& lo, double& hi) {
        if (i < om)      { lo = -1.0; hi = 1.0; }   // alpha ~ N(0,1) in the eval
        else if (i < oq) { lo = 0.0;  hi = 1.0; }   // mu ~ U(0,1)
        else if (i < ol) { lo = -1.0; hi = 1.0; }   // q ~ N(0,1)
        else if (i < ox) { lo = -1.0; hi = 1.0; }   // l ~ N(0,1)
        else             { lo = -2.0; hi = 2.0; }   // x ~ N(0,1)
    }
};

#define STUDY_GMM_NAME(B, D, K) B "_d" #D "_k" #K
template <int D, int K, std::size_t P>
struct gmm_beta_fn : gmm_layout<D, K> {
    using Lay = gmm_layout<D, K>;
    static constexpr const char* base = "gmm_beta";
    static constexpr int n_out = 1;
    static constexpr std::size_t points = P;
    static void primal(const double* x, double* y) {
        y[0] = gmm_beta<D, K>(K / 2, arr<K>(x + Lay::oa), arr<K * D>(x + Lay::om), arr<K * D>(x + Lay::oq),
                              arr<K * Lay::L>(x + Lay::ol), arr<D>(x + Lay::ox));
    }
    // gmm_beta reads row k only; the wrapper loads and reads back row k only, as a caller that keeps
    // the parameter leaves across calls does (a full-array copy per call would time the copy).
    static void adjoint(const double* x, double* g, double* y) {
        constexpr int k = K / 2, L = Lay::L;
        static ad<double> a[K], m[K * D], q[K * D], l[K * L];
        a[k] = ad<double>(x[Lay::oa + k]);
        for (int j = 0; j < D; ++j) { m[k * D + j] = ad<double>(x[Lay::om + k * D + j]); q[k * D + j] = ad<double>(x[Lay::oq + k * D + j]); }
        for (int t = 0; t < L; ++t) l[k * L + t] = ad<double>(x[Lay::ol + k * L + t]);
        ad<double> out; out.a = 1.0;
        gmm_beta_adj<D, K>(k, a, m, q, l, arr<D>(x + Lay::ox), out);
        g[Lay::oa + k] = a[k].a;
        for (int j = 0; j < D; ++j) { g[Lay::om + k * D + j] = m[k * D + j].a; g[Lay::oq + k * D + j] = q[k * D + j].a; }
        for (int t = 0; t < L; ++t) g[Lay::ol + k * L + t] = l[k * L + t].a;
        y[0] = out.v;
    }
};
template <int D, int K, std::size_t P>
struct gmm_loglik_fn : gmm_layout<D, K> {
    using Lay = gmm_layout<D, K>;
    static constexpr const char* base = "gmm_loglik";
    static constexpr int n_out = 1;
    static constexpr std::size_t points = P;
    static void primal(const double* x, double* y) {
        y[0] = gmm_loglik<D, K>(arr<K>(x + Lay::oa), arr<K * D>(x + Lay::om), arr<K * D>(x + Lay::oq),
                                arr<K * Lay::L>(x + Lay::ol), arr<D>(x + Lay::ox));
    }
    static void adjoint(const double* x, double* g, double* y) {
        static ad<double> a[K], m[K * D], q[K * D], l[K * Lay::L];
        load(a, x + Lay::oa); load(m, x + Lay::om); load(q, x + Lay::oq); load(l, x + Lay::ol);
        ad<double> out; out.a = 1.0;
        gmm_loglik_adj<D, K>(a, m, q, l, arr<D>(x + Lay::ox), out);
        store(a, g + Lay::oa); store(m, g + Lay::om); store(q, g + Lay::oq); store(l, g + Lay::ol);
        y[0] = out.v;
    }
};
template <int D, int K, std::size_t P>
struct gmm_log_wishart_fn : gmm_layout<D, K> {
    using Lay = gmm_layout<D, K>;
    static constexpr const char* base = "gmm_log_wishart";
    static constexpr int n_out = 1;
    static constexpr std::size_t points = P;
    static void primal(const double* x, double* y) {
        y[0] = gmm_log_wishart<D, K>(K / 2, arr<K * D>(x + Lay::oq), arr<K * Lay::L>(x + Lay::ol), 1.0, 0);
    }
    // row k only, as for gmm_beta_fn
    static void adjoint(const double* x, double* g, double* y) {
        constexpr int k = K / 2, L = Lay::L;
        static ad<double> q[K * D], l[K * L];
        for (int j = 0; j < D; ++j) q[k * D + j] = ad<double>(x[Lay::oq + k * D + j]);
        for (int t = 0; t < L; ++t) l[k * L + t] = ad<double>(x[Lay::ol + k * L + t]);
        ad<double> out; out.a = 1.0;
        gmm_log_wishart_adj<D, K>(k, q, l, 1.0, 0, out);
        for (int j = 0; j < D; ++j) g[Lay::oq + k * D + j] = q[k * D + j].a;
        for (int t = 0; t < L; ++t) g[Lay::ol + k * L + t] = l[k * L + t].a;
        y[0] = out.v;
    }
};

// ---- ba: inputs cam[11] X[3] w feat[2] (feat is data); around the ba1 data file's values ----------
struct ba_layout {
    static constexpr int n_in = 17;
    static void domain(int i, double& lo, double& hi) {
        constexpr double c[17] = {-0.758453, -1.109613, -0.845551, 34.556073, 39.676747, 53.881673, 419.194514,
                                  5.864426, -8.518870, 0.087812, 0.002739, 7.203245, 0.001144, 3.023326,
                                  0.417022, 271.760969, 834.209256};
        const double a = 0.95 * c[i], b = 1.05 * c[i];
        lo = a < b ? a : b; hi = a < b ? b : a;
    }
};
struct ba_reproj_fn : ba_layout {
    static constexpr const char* name = "ba_reproj";
    static constexpr const char* base = "ba_reproj";
    static constexpr int n_out = 2;
    static constexpr std::size_t points = std::size_t(1) << 16;
    static void primal(const double* x, double* y) {
        ba_reproj(arr<11>(x), arr<3>(x + 11), x[14], arr<2>(x + 15), arr_mut<2>(y));
    }
    static void adjoint(const double* x, double* g, double* y) {
        ad<double> cam[11], X[3], w(x[14]), err[2];
        load(cam, x); load(X, x + 11);
        err[0].a = 1.0; err[1].a = 1.0;
        ba_reproj_adj(cam, X, w, arr<2>(x + 15), err);
        store(cam, g); store(X, g + 11); g[14] = w.a;
        y[0] = err[0].v; y[1] = err[1].v;
    }
};
struct ba_weight_fn : ba_layout {
    static constexpr const char* name = "ba_weight";
    static constexpr const char* base = "ba_weight";
    static constexpr int n_out = 1;
    static constexpr std::size_t points = std::size_t(1) << 16;
    static void primal(const double* x, double* y) { y[0] = ba_weight(x[14]); }
    static void adjoint(const double* x, double* g, double* y) {
        ad<double> w(x[14]), out; out.a = 1.0;
        ba_weight_adj(w, out);
        g[14] = w.a; y[0] = out.v;
    }
};

// ---- llsq: inputs x[128] t (t is data) --------------------------------------------------------------
struct llsq_term_fn {
    static constexpr const char* name = "llsq_term_m128";
    static constexpr const char* base = "llsq_term";
    static constexpr int n_in = 129, n_out = 1;
    static constexpr std::size_t points = std::size_t(1) << 14;
    static void domain(int i, double& lo, double& hi) { if (i < 128) { lo = 0.0; hi = 1.0; } else { lo = -1.0; hi = 1.0; } }
    static void primal(const double* x, double* y) { y[0] = llsq_term(arr<128>(x), x[128]); }
    static void adjoint(const double* x, double* g, double* y) {
        static ad<double> a[128];
        load(a, x);
        ad<double> out; out.a = 1.0;
        llsq_term_adj(a, x[128], out);
        store(a, g); y[0] = out.v;
    }
};

// ---- ode: inputs y[N] (in-out) x[N]; outputs the N post-states, each seeded with 1; h = 2/10 ------
template <int N, std::size_t P>
struct ode_rk4_step_fn {
    static constexpr const char* base = "ode_rk4_step";
    static constexpr int n_in = 2 * N, n_out = N;
    static constexpr std::size_t points = P;
    static void domain(int, double& lo, double& hi) { lo = 0.0; hi = 1.0; }
    static void primal(const double* x, double* y) {
        for (int i = 0; i < N; ++i) y[i] = x[i];
        ode_rk4_step(arr_mut<N>(y), arr<N>(x + N), 0.2);
    }
    static void adjoint(const double* x, double* g, double* y) {
        static ad<double> s[N], p[N];
        load(s, x); load(p, x + N);
        for (int i = 0; i < N; ++i) s[i].a = 1.0;
        ode_rk4_step_adj(s, p, 0.2);
        store(s, g); store(p, g + N);
        for (int i = 0; i < N; ++i) y[i] = s[i].v;
    }
};

#define STUDY_NAMED(STRUCT, NAME) struct STRUCT##_named : STRUCT { static constexpr const char* name = NAME; };
using gb_2_5 = gmm_beta_fn<2, 5, 65536>;        STUDY_NAMED(gb_2_5, "gmm_beta_d2_k5")
using gb_10_10 = gmm_beta_fn<10, 10, 16384>;    STUDY_NAMED(gb_10_10, "gmm_beta_d10_k10")
using gb_20_25 = gmm_beta_fn<20, 25, 4096>;     STUDY_NAMED(gb_20_25, "gmm_beta_d20_k25")
using gb_32_50 = gmm_beta_fn<32, 50, 1024>;     STUDY_NAMED(gb_32_50, "gmm_beta_d32_k50")
using gb_64_100 = gmm_beta_fn<64, 100, 256>;    STUDY_NAMED(gb_64_100, "gmm_beta_d64_k100")
using gl_2_5 = gmm_loglik_fn<2, 5, 16384>;      STUDY_NAMED(gl_2_5, "gmm_loglik_d2_k5")
using gl_10_10 = gmm_loglik_fn<10, 10, 2048>;   STUDY_NAMED(gl_10_10, "gmm_loglik_d10_k10")
using gl_20_25 = gmm_loglik_fn<20, 25, 256>;    STUDY_NAMED(gl_20_25, "gmm_loglik_d20_k25")
using gl_32_50 = gmm_loglik_fn<32, 50, 64>;     STUDY_NAMED(gl_32_50, "gmm_loglik_d32_k50")
using gl_64_100 = gmm_loglik_fn<64, 100, 16>;   STUDY_NAMED(gl_64_100, "gmm_loglik_d64_k100")
using gw_2_5 = gmm_log_wishart_fn<2, 5, 65536>;      STUDY_NAMED(gw_2_5, "gmm_log_wishart_d2_k5")
using gw_10_10 = gmm_log_wishart_fn<10, 10, 16384>;  STUDY_NAMED(gw_10_10, "gmm_log_wishart_d10_k10")
using gw_20_25 = gmm_log_wishart_fn<20, 25, 4096>;   STUDY_NAMED(gw_20_25, "gmm_log_wishart_d20_k25")
using gw_32_50 = gmm_log_wishart_fn<32, 50, 1024>;   STUDY_NAMED(gw_32_50, "gmm_log_wishart_d32_k50")
using gw_64_100 = gmm_log_wishart_fn<64, 100, 256>;  STUDY_NAMED(gw_64_100, "gmm_log_wishart_d64_k100")
using ode_1k = ode_rk4_step_fn<1000, 1024>;     STUDY_NAMED(ode_1k, "ode_rk4_step_n1000")
using ode_10k = ode_rk4_step_fn<10000, 128>;    STUDY_NAMED(ode_10k, "ode_rk4_step_n10000")
using ode_100k = ode_rk4_step_fn<100000, 16>;   STUDY_NAMED(ode_100k, "ode_rk4_step_n100000")

template <class Visitor>
void study_functions_tierA(Visitor& v) {
    v.template run<gb_2_5_named>();   v.template run<gb_10_10_named>(); v.template run<gb_20_25_named>();
    v.template run<gb_32_50_named>(); v.template run<gb_64_100_named>();
    v.template run<gl_2_5_named>();   v.template run<gl_10_10_named>(); v.template run<gl_20_25_named>();
    v.template run<gl_32_50_named>(); v.template run<gl_64_100_named>();
    v.template run<gw_2_5_named>();   v.template run<gw_10_10_named>(); v.template run<gw_20_25_named>();
    v.template run<gw_32_50_named>(); v.template run<gw_64_100_named>();
    v.template run<ba_reproj_fn>();   v.template run<ba_weight_fn>();   v.template run<llsq_term_fn>();
    v.template run<ode_1k_named>();   v.template run<ode_10k_named>();  v.template run<ode_100k_named>();
}

}  // namespace study::tierA
