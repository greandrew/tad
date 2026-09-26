// study/bench/functions_tierB.hpp — Tier B wrappers for the study's timing harness (study/PROTOCOL.md
// §8, §12). Same interface as functions.hpp, host and device (AAD_HD, no static storage: one thread
// per point), with a per-input domain(i, lo, hi) instead of constexpr tables. Sizes are the default
// instantiations of study/tierB_spec.md. Every output is seeded with 1; in-out slots are inputs whose
// post-state is the output (DESIGN §4). libor_pathwise's Z (R7 constant, one normal per step) is
// sampled like an input and passed as data; its gradient slots stay 0. libor_pathwise_nmat40 (the
// paper's largest case, ~160 KB of adjoint storage per call) is timed on host only.
#pragma once
#include <aad/aad.hpp>
#include "src/forward/tierB/roe_flux.hpp"
#include "src/forward/tierB/burgers_steps.hpp"
#include "src/forward/tierB/lorenz_rk4.hpp"
#include "src/forward/tierB/stencil_inplace.hpp"
#include "src/forward/tierB/libor_pathwise.hpp"
#include "src/forward/tierB/piecewise_mix.hpp"
#include "src/adjoint/roe_flux_adj.hpp"
#include "src/adjoint/burgers_steps_adj.hpp"
#include "src/adjoint/lorenz_rk4_adj.hpp"
#include "src/adjoint/stencil_inplace_adj.hpp"
#include "src/adjoint/libor_pathwise_adj.hpp"
#include "src/adjoint/piecewise_mix_adj.hpp"

namespace study::tierB {

using aad::ad;

// ---- roe_flux: qL[3] qR[3] -> F[3] ------------------------------------------------------------
struct roe_flux_fn {
    static constexpr const char* name = "roe_flux";
    static constexpr const char* base = "roe_flux";
    static constexpr int n_in = 6, n_out = 3;
    AAD_HD static void domain(int i, double& lo, double& hi) {
        if (i % 3 == 1) { lo = -1.5; hi = 1.5; } else { lo = 0.2; hi = 2.0; }
    }
    AAD_HD static void primal(const double* x, double* y) {
        const double qL[3] = {x[0], x[1], x[2]}, qR[3] = {x[3], x[4], x[5]};
        double F[3];
        roe_flux(qL, qR, F);
        y[0] = F[0]; y[1] = F[1]; y[2] = F[2];
    }
    AAD_HD static void adjoint(const double* x, double* g, double* y) {
        ad<double> qL[3], qR[3], F[3];
        for (int i = 0; i < 3; ++i) { qL[i] = ad<double>(x[i]); qR[i] = ad<double>(x[3 + i]); F[i].a = 1.0; }
        roe_flux_adj(qL, qR, F);
        for (int i = 0; i < 3; ++i) { g[i] = qL[i].a; g[3 + i] = qR[i].a; y[i] = F[i].v; }
    }
    // Device: an adjoint may classify qL, qR as shared-scattered (the installed r0 does) and accumulate
    // through aad::shared, an atomicAdd, which needs global memory: perf_bench.cu passes each thread
    // n_slots ad<double> of a global buffer (uncontended, one block per point).
    static constexpr int n_slots = 9;
    AAD_HD static void adjoint_slots(const double* x, double* g, double* y, ad<double>* s) {
        for (int i = 0; i < 6; ++i) s[i] = ad<double>(x[i]);
        for (int k = 0; k < 3; ++k) { s[6 + k] = ad<double>(0.0); s[6 + k].a = 1.0; }
        roe_flux_adj(*reinterpret_cast<ad<double>(*)[3]>(s), *reinterpret_cast<ad<double>(*)[3]>(s + 3),
                     *reinterpret_cast<ad<double>(*)[3]>(s + 6));
        for (int i = 0; i < 6; ++i) g[i] = s[i].a;
        for (int k = 0; k < 3; ++k) y[k] = s[6 + k].v;
    }
};

// ---- burgers_steps<16,16>: u0[16] -> J -------------------------------------------------------
template <int N, int M>
struct burgers_steps_fn {
    static constexpr const char* base = "burgers_steps";
    static constexpr int n_in = M, n_out = 1;
    AAD_HD static void domain(int, double& lo, double& hi) { lo = -1.0; hi = 1.0; }
    AAD_HD static void primal(const double* x, double* y) {
        double u[M];
        for (int i = 0; i < M; ++i) u[i] = x[i];
        y[0] = burgers_steps<N>(u);
    }
    AAD_HD static void adjoint(const double* x, double* g, double* y) {
        ad<double> u[M], J;
        for (int i = 0; i < M; ++i) u[i] = ad<double>(x[i]);
        J.a = 1.0;
        burgers_steps_adj<N>(u, J);
        for (int i = 0; i < M; ++i) g[i] = u[i].a;
        y[0] = J.v;
    }
};

// ---- lorenz_rk4<32>: (x0, y0, z0, sigma, rho, beta) -> z_N -------------------------------------
template <int N>
struct lorenz_rk4_fn {
    static constexpr const char* base = "lorenz_rk4";
    static constexpr int n_in = 6, n_out = 1;
    AAD_HD static void domain(int i, double& lo, double& hi) {
        const double l[6] = {-15, -15, 5, 8, 20, 2}, h[6] = {15, 15, 40, 12, 35, 3.5};
        lo = l[i]; hi = h[i];
    }
    AAD_HD static void primal(const double* x, double* y) { y[0] = lorenz_rk4<N>(x[0], x[1], x[2], x[3], x[4], x[5]); }
    AAD_HD static void adjoint(const double* x, double* g, double* y) {
        ad<double> a[6], z;
        for (int i = 0; i < 6; ++i) a[i] = ad<double>(x[i]);
        z.a = 1.0;
        lorenz_rk4_adj<N>(a[0], a[1], a[2], a[3], a[4], a[5], z);
        for (int i = 0; i < 6; ++i) g[i] = a[i].a;
        y[0] = z.v;
    }
};

// ---- stencil_inplace<4,4>: u[16] (in-out) west east south north [4 each] f[16] -> post u[16] ---
template <int K, int n>
struct stencil_inplace_fn {
    static constexpr const char* base = "stencil_inplace";
    static constexpr int n_in = 2 * n * n + 4 * n, n_out = n * n;
    AAD_HD static void domain(int i, double& lo, double& hi) {
        if (i < n * n + 4 * n) { lo = -1.0; hi = 1.0; } else { lo = -10.0; hi = 10.0; }
    }
    AAD_HD static void primal(const double* x, double* y) {
        double u[n * n], f[n * n], w[n], e[n], s[n], no[n];
        for (int k = 0; k < n * n; ++k) { u[k] = x[k]; f[k] = x[n * n + 4 * n + k]; }
        for (int i = 0; i < n; ++i) { w[i] = x[n * n + i]; e[i] = x[n * n + n + i]; s[i] = x[n * n + 2 * n + i]; no[i] = x[n * n + 3 * n + i]; }
        stencil_inplace<K>(u, w, e, s, no, f);
        for (int k = 0; k < n * n; ++k) y[k] = u[k];
    }
    AAD_HD static void adjoint(const double* x, double* g, double* y) {
        ad<double> u[n * n], f[n * n], w[n], e[n], s[n], no[n];
        for (int k = 0; k < n * n; ++k) { u[k] = ad<double>(x[k]); u[k].a = 1.0; f[k] = ad<double>(x[n * n + 4 * n + k]); }
        for (int i = 0; i < n; ++i) {
            w[i] = ad<double>(x[n * n + i]); e[i] = ad<double>(x[n * n + n + i]);
            s[i] = ad<double>(x[n * n + 2 * n + i]); no[i] = ad<double>(x[n * n + 3 * n + i]);
        }
        stencil_inplace_adj<K>(u, w, e, s, no, f);
        for (int k = 0; k < n * n; ++k) { g[k] = u[k].a; g[n * n + 4 * n + k] = f[k].a; y[k] = u[k].v; }
        for (int i = 0; i < n; ++i) { g[n * n + i] = w[i].a; g[n * n + n + i] = e[i].a; g[n * n + 2 * n + i] = s[i].a; g[n * n + 3 * n + i] = no[i].a; }
    }
};

// ---- libor_pathwise<Nmat>: L0[Nmat+40] lam[Nmat+39] Z[Nmat] (data) -> discounted payoff --------
template <int Nmat>
struct libor_pathwise_fn {
    static constexpr const char* base = "libor_pathwise";
    static constexpr int N = Nmat + 40;
    static constexpr int n_in = N + (N - 1) + Nmat, n_out = 1;
    AAD_HD static void domain(int i, double& lo, double& hi) {
        if (i < N) { lo = 0.02; hi = 0.08; } else if (i < 2 * N - 1) { lo = 0.1; hi = 0.3; } else { lo = -2.0; hi = 2.0; }
    }
    AAD_HD static void primal(const double* x, double* y) {
        double L0[N], lam[N - 1], Z[Nmat];
        for (int i = 0; i < N; ++i) L0[i] = x[i];
        for (int i = 0; i < N - 1; ++i) lam[i] = x[N + i];
        for (int k = 0; k < Nmat; ++k) Z[k] = x[2 * N - 1 + k];
        y[0] = libor_pathwise<Nmat>(L0, lam, Z);
    }
    AAD_HD static void adjoint(const double* x, double* g, double* y) {
        ad<double> L0[N], lam[N - 1], P;
        double Z[Nmat];
        for (int i = 0; i < N; ++i) L0[i] = ad<double>(x[i]);
        for (int i = 0; i < N - 1; ++i) lam[i] = ad<double>(x[N + i]);
        for (int k = 0; k < Nmat; ++k) { Z[k] = x[2 * N - 1 + k]; g[2 * N - 1 + k] = 0.0; }
        P.a = 1.0;
        libor_pathwise_adj(L0, lam, Z, P);
        for (int i = 0; i < N; ++i) g[i] = L0[i].a;
        for (int i = 0; i < N - 1; ++i) g[N + i] = lam[i].a;
        y[0] = P.v;
    }
};

// ---- piecewise_mix: (x, y, z) -> value --------------------------------------------------------
struct piecewise_mix_fn {
    static constexpr const char* name = "piecewise_mix";
    static constexpr const char* base = "piecewise_mix";
    static constexpr int n_in = 3, n_out = 1;
    AAD_HD static void domain(int, double& lo, double& hi) { lo = -2.0; hi = 2.0; }
    AAD_HD static void primal(const double* x, double* y) { y[0] = piecewise_mix(x[0], x[1], x[2]); }
    AAD_HD static void adjoint(const double* x, double* g, double* y) {
        ad<double> a(x[0]), b(x[1]), c(x[2]), out;
        out.a = 1.0;
        piecewise_mix_adj(a, b, c, out);
        g[0] = a.a; g[1] = b.a; g[2] = c.a; y[0] = out.v;
    }
};

#define STUDY_B_NAMED(STRUCT, NAME) struct STRUCT##_named : STRUCT { static constexpr const char* name = NAME; };
using burgers_16_16 = burgers_steps_fn<16, 16>;   STUDY_B_NAMED(burgers_16_16, "burgers_steps_n16_m16")
using lorenz_32 = lorenz_rk4_fn<32>;               STUDY_B_NAMED(lorenz_32, "lorenz_rk4_n32")
using stencil_4_4 = stencil_inplace_fn<4, 4>;      STUDY_B_NAMED(stencil_4_4, "stencil_inplace_k4_n4")
using libor_4 = libor_pathwise_fn<4>;              STUDY_B_NAMED(libor_4, "libor_pathwise_nmat4")
using libor_40 = libor_pathwise_fn<40>;            STUDY_B_NAMED(libor_40, "libor_pathwise_nmat40")

// Host and device (one thread per point at these sizes).
template <class Visitor>
void study_functions_tierB(Visitor& v) {
    v.template run<roe_flux_fn>();
    v.template run<burgers_16_16_named>();
    v.template run<lorenz_32_named>();
    v.template run<stencil_4_4_named>();
    v.template run<libor_4_named>();
    v.template run<piecewise_mix_fn>();
}
// Host only.
template <class Visitor>
void study_functions_tierB_host(Visitor& v) {
    v.template run<libor_40_named>();
}

}  // namespace study::tierB
