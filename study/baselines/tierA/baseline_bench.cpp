// study/baselines/tierA/baseline_bench.cpp — Tier A derivative baselines on the compiler matrix (study/PROTOCOL.md
// §8, §11; amendment 2026-09-26: "Tier A is re-timed across it after Tier D"; Session W).
//
// Written by the experimenter outside the blinded runs (study/ is stripped from every snapshot). Every tool
// differentiates the *same forward header* in src/forward/gradbench/ — nothing is re-implemented:
//   aad      the installed agent-written adjoint (Tier A r0), through study/bench/functions_tierA.hpp
//   codi     CoDiPack reverse mode (codi::RealReverse, Jacobi tape) on the forward instantiated on the CoDiPack
//            type, via codi_shim.hpp; per point: register inputs, record, seed, evaluate, reset
//   enzyme   Enzyme (clang 19 plugin, GradBench's tool-enzyme image): __enzyme_autodiff on the forward on double
// Same entries, points, domains and sizes as study/bench (functions_tierA.hpp). Each tool sees the call the way
// the aad wrapper does: gmm_beta and gmm_log_wishart read row k only, so every tool keeps the parameter arrays
// across calls and loads, registers and reads back row k only; data inputs (x, feat, t) are constants. Every
// output is seeded 1. Median of RUNS passes after WARMUPS passes per backend, backends interleaved in rotating
// order. Before timing, each backend's gradient is compared with aad's on up to 16 points (max relative
// difference over all inputs, scale max(1, |g_aad|)). One JSON line per entry on stdout; run_baselines.sh pins
// and records.
//
//   baseline_bench [--runs R] [--warmups W] [name ...]
#if defined(STUDY_HAVE_CODIPACK)
#include "study/baselines/tierA/codi_shim.hpp"   // before the forwards: they call qualified aad:: math
#endif
#include "study/bench/functions_tierA.hpp"
#include "bench/gradbench/aad/aad_tool.hpp"   // run_with_stack

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <random>
#include <string>
#include <vector>

#if defined(STUDY_HAVE_ENZYME)
extern int enzyme_dup, enzyme_const, enzyme_dupnoneed;
template <typename RT, typename... Args>
RT __enzyme_autodiff(void*, Args...);
#endif

namespace {
namespace A = study::tierA;
using A::arr;
using A::arr_mut;
#if defined(STUDY_HAVE_CODIPACK)
using R = codi::RealReverse;
#endif

// ---- gmm_beta / gmm_log_wishart: row k only ----------------------------------------------------------------
template <class Base, int D, int K>
struct gb_eval : Base {
    using Lay = A::gmm_layout<D, K>;
    static constexpr int k = K / 2, L = Lay::L;
#if defined(STUDY_HAVE_CODIPACK)
    static void codi(const double* x, double* g, double* y) {
        static R a[K], m[K * D], q[K * D], l[K * L], xd[D];
        auto& tape = R::getTape();
        tape.setActive();
        a[k] = x[Lay::oa + k]; tape.registerInput(a[k]);
        for (int j = 0; j < D; ++j) {
            m[k * D + j] = x[Lay::om + k * D + j]; tape.registerInput(m[k * D + j]);
            q[k * D + j] = x[Lay::oq + k * D + j]; tape.registerInput(q[k * D + j]);
        }
        for (int t = 0; t < L; ++t) { l[k * L + t] = x[Lay::ol + k * L + t]; tape.registerInput(l[k * L + t]); }
        for (int i = 0; i < D; ++i) xd[i] = x[Lay::ox + i];
        R out = gmm_beta<D, K>(k, a, m, q, l, xd);
        tape.registerOutput(out);
        tape.setPassive();
        out.setGradient(1.0);
        tape.evaluate();
        g[Lay::oa + k] = a[k].getGradient();
        for (int j = 0; j < D; ++j) { g[Lay::om + k * D + j] = m[k * D + j].getGradient(); g[Lay::oq + k * D + j] = q[k * D + j].getGradient(); }
        for (int t = 0; t < L; ++t) g[Lay::ol + k * L + t] = l[k * L + t].getGradient();
        y[0] = out.getValue();
        tape.reset();
    }
#endif
#if defined(STUDY_HAVE_ENZYME)
    static void obj(const double* a, const double* m, const double* q, const double* l, const double* xd, double* out) {
        *out = gmm_beta<D, K>(k, arr<K>(a), arr<K * D>(m), arr<K * D>(q), arr<K * L>(l), arr<D>(xd));
    }
    static void enzyme(const double* x, double* g, double* y) {
        static double a[K], m[K * D], q[K * D], l[K * L], da[K], dm[K * D], dq[K * D], dl[K * L];
        a[k] = x[Lay::oa + k]; da[k] = 0;
        for (int j = 0; j < D; ++j) { m[k * D + j] = x[Lay::om + k * D + j]; q[k * D + j] = x[Lay::oq + k * D + j]; dm[k * D + j] = dq[k * D + j] = 0; }
        for (int t = 0; t < L; ++t) { l[k * L + t] = x[Lay::ol + k * L + t]; dl[k * L + t] = 0; }
        double out = 0, dout = 1.0;
        __enzyme_autodiff<void>((void*)obj, enzyme_dup, a, da, enzyme_dup, m, dm, enzyme_dup, q, dq, enzyme_dup, l, dl,
                                enzyme_const, x + Lay::ox, enzyme_dup, &out, &dout);
        g[Lay::oa + k] = da[k];
        for (int j = 0; j < D; ++j) { g[Lay::om + k * D + j] = dm[k * D + j]; g[Lay::oq + k * D + j] = dq[k * D + j]; }
        for (int t = 0; t < L; ++t) g[Lay::ol + k * L + t] = dl[k * L + t];
        y[0] = out;
    }
#endif
};

template <class Base, int D, int K>
struct gw_eval : Base {
    using Lay = A::gmm_layout<D, K>;
    static constexpr int k = K / 2, L = Lay::L;
#if defined(STUDY_HAVE_CODIPACK)
    static void codi(const double* x, double* g, double* y) {
        static R q[K * D], l[K * L];
        auto& tape = R::getTape();
        tape.setActive();
        for (int j = 0; j < D; ++j) { q[k * D + j] = x[Lay::oq + k * D + j]; tape.registerInput(q[k * D + j]); }
        for (int t = 0; t < L; ++t) { l[k * L + t] = x[Lay::ol + k * L + t]; tape.registerInput(l[k * L + t]); }
        R out = gmm_log_wishart<D, K>(k, q, l, R(1.0), 0);
        tape.registerOutput(out);
        tape.setPassive();
        out.setGradient(1.0);
        tape.evaluate();
        for (int j = 0; j < D; ++j) g[Lay::oq + k * D + j] = q[k * D + j].getGradient();
        for (int t = 0; t < L; ++t) g[Lay::ol + k * L + t] = l[k * L + t].getGradient();
        y[0] = out.getValue();
        tape.reset();
    }
#endif
#if defined(STUDY_HAVE_ENZYME)
    static void obj(const double* q, const double* l, double* out) {
        *out = gmm_log_wishart<D, K>(k, arr<K * D>(q), arr<K * L>(l), 1.0, 0);
    }
    static void enzyme(const double* x, double* g, double* y) {
        static double q[K * D], l[K * L], dq[K * D], dl[K * L];
        for (int j = 0; j < D; ++j) { q[k * D + j] = x[Lay::oq + k * D + j]; dq[k * D + j] = 0; }
        for (int t = 0; t < L; ++t) { l[k * L + t] = x[Lay::ol + k * L + t]; dl[k * L + t] = 0; }
        double out = 0, dout = 1.0;
        __enzyme_autodiff<void>((void*)obj, enzyme_dup, q, dq, enzyme_dup, l, dl, enzyme_dup, &out, &dout);
        for (int j = 0; j < D; ++j) g[Lay::oq + k * D + j] = dq[k * D + j];
        for (int t = 0; t < L; ++t) g[Lay::ol + k * L + t] = dl[k * L + t];
        y[0] = out;
    }
#endif
};

// ---- gmm_loglik: every parameter ---------------------------------------------------------------------------
template <class Base, int D, int K>
struct gl_eval : Base {
    using Lay = A::gmm_layout<D, K>;
    static constexpr int L = Lay::L;
#if defined(STUDY_HAVE_CODIPACK)
    static void codi(const double* x, double* g, double* y) {
        static R a[K], m[K * D], q[K * D], l[K * L], xd[D];
        auto& tape = R::getTape();
        tape.setActive();
        for (int i = 0; i < K; ++i) { a[i] = x[Lay::oa + i]; tape.registerInput(a[i]); }
        for (int i = 0; i < K * D; ++i) {
            m[i] = x[Lay::om + i]; tape.registerInput(m[i]);
            q[i] = x[Lay::oq + i]; tape.registerInput(q[i]);
        }
        for (int i = 0; i < K * L; ++i) { l[i] = x[Lay::ol + i]; tape.registerInput(l[i]); }
        for (int i = 0; i < D; ++i) xd[i] = x[Lay::ox + i];
        R out = gmm_loglik<D, K>(a, m, q, l, xd);
        tape.registerOutput(out);
        tape.setPassive();
        out.setGradient(1.0);
        tape.evaluate();
        for (int i = 0; i < K; ++i) g[Lay::oa + i] = a[i].getGradient();
        for (int i = 0; i < K * D; ++i) { g[Lay::om + i] = m[i].getGradient(); g[Lay::oq + i] = q[i].getGradient(); }
        for (int i = 0; i < K * L; ++i) g[Lay::ol + i] = l[i].getGradient();
        y[0] = out.getValue();
        tape.reset();
    }
#endif
#if defined(STUDY_HAVE_ENZYME)
    static void obj(const double* a, const double* m, const double* q, const double* l, const double* xd, double* out) {
        *out = gmm_loglik<D, K>(arr<K>(a), arr<K * D>(m), arr<K * D>(q), arr<K * L>(l), arr<D>(xd));
    }
    static void enzyme(const double* x, double* g, double* y) {
        for (int i = 0; i < Lay::ox; ++i) g[i] = 0;
        double out = 0, dout = 1.0;
        __enzyme_autodiff<void>((void*)obj, enzyme_dup, x + Lay::oa, g + Lay::oa, enzyme_dup, x + Lay::om, g + Lay::om,
                                enzyme_dup, x + Lay::oq, g + Lay::oq, enzyme_dup, x + Lay::ol, g + Lay::ol,
                                enzyme_const, x + Lay::ox, enzyme_dup, &out, &dout);
        y[0] = out;
    }
#endif
};

// ---- ba ----------------------------------------------------------------------------------------------------
struct ba_reproj_eval : A::ba_reproj_fn {
#if defined(STUDY_HAVE_CODIPACK)
    static void codi(const double* x, double* g, double* y) {
        R cam[11], X[3], w, feat[2], err[2];
        auto& tape = R::getTape();
        tape.setActive();
        for (int i = 0; i < 11; ++i) { cam[i] = x[i]; tape.registerInput(cam[i]); }
        for (int i = 0; i < 3; ++i) { X[i] = x[11 + i]; tape.registerInput(X[i]); }
        w = x[14]; tape.registerInput(w);
        feat[0] = x[15]; feat[1] = x[16];
        ba_reproj(cam, X, w, feat, err);
        tape.registerOutput(err[0]); tape.registerOutput(err[1]);
        tape.setPassive();
        err[0].setGradient(1.0); err[1].setGradient(1.0);
        tape.evaluate();
        for (int i = 0; i < 11; ++i) g[i] = cam[i].getGradient();
        for (int i = 0; i < 3; ++i) g[11 + i] = X[i].getGradient();
        g[14] = w.getGradient();
        y[0] = err[0].getValue(); y[1] = err[1].getValue();
        tape.reset();
    }
#endif
#if defined(STUDY_HAVE_ENZYME)
    static void obj(const double* in, const double* feat, double* err) {
        ba_reproj(arr<11>(in), arr<3>(in + 11), in[14], arr<2>(feat), arr_mut<2>(err));
    }
    static void enzyme(const double* x, double* g, double* y) {
        for (int i = 0; i < 15; ++i) g[i] = 0;
        double derr[2] = {1.0, 1.0};
        __enzyme_autodiff<void>((void*)obj, enzyme_dup, x, g, enzyme_const, x + 15, enzyme_dup, y, derr);
    }
#endif
};
struct ba_weight_eval : A::ba_weight_fn {
#if defined(STUDY_HAVE_CODIPACK)
    static void codi(const double* x, double* g, double* y) {
        auto& tape = R::getTape();
        tape.setActive();
        R w = x[14];
        tape.registerInput(w);
        R out = ba_weight(w);
        tape.registerOutput(out);
        tape.setPassive();
        out.setGradient(1.0);
        tape.evaluate();
        g[14] = w.getGradient(); y[0] = out.getValue();
        tape.reset();
    }
#endif
#if defined(STUDY_HAVE_ENZYME)
    static void obj(const double* w, double* out) { *out = ba_weight(w[0]); }
    static void enzyme(const double* x, double* g, double* y) {
        g[14] = 0;
        double dout = 1.0;
        __enzyme_autodiff<void>((void*)obj, enzyme_dup, x + 14, g + 14, enzyme_dup, y, &dout);
    }
#endif
};

// ---- llsq --------------------------------------------------------------------------------------------------
struct llsq_eval : A::llsq_term_fn {
#if defined(STUDY_HAVE_CODIPACK)
    static void codi(const double* x, double* g, double* y) {
        static R xs[128];
        auto& tape = R::getTape();
        tape.setActive();
        for (int i = 0; i < 128; ++i) { xs[i] = x[i]; tape.registerInput(xs[i]); }
        R out = llsq_term(xs, R(x[128]));
        tape.registerOutput(out);
        tape.setPassive();
        out.setGradient(1.0);
        tape.evaluate();
        for (int i = 0; i < 128; ++i) g[i] = xs[i].getGradient();
        y[0] = out.getValue();
        tape.reset();
    }
#endif
#if defined(STUDY_HAVE_ENZYME)
    static void obj(const double* xs, const double* t, double* out) { *out = llsq_term(arr<128>(xs), t[0]); }
    static void enzyme(const double* x, double* g, double* y) {
        for (int i = 0; i < 128; ++i) g[i] = 0;
        double dout = 1.0;
        __enzyme_autodiff<void>((void*)obj, enzyme_dup, x, g, enzyme_const, x + 128, enzyme_dup, y, &dout);
    }
#endif
};

// ---- ode: y in-out (every post-state seeded 1), x ----------------------------------------------------------
template <class Base, int N>
struct ode_eval : Base {
#if defined(STUDY_HAVE_CODIPACK)
    static void codi(const double* x, double* g, double* y) {
        static R yin[N], ys[N], xs[N];
        auto& tape = R::getTape();
        tape.setActive();
        for (int i = 0; i < N; ++i) {
            yin[i] = x[i]; tape.registerInput(yin[i]);
            xs[i] = x[N + i]; tape.registerInput(xs[i]);
            ys[i] = yin[i];
        }
        ode_rk4_step(ys, xs, R(0.2));
        for (int i = 0; i < N; ++i) tape.registerOutput(ys[i]);
        tape.setPassive();
        for (int i = 0; i < N; ++i) ys[i].setGradient(1.0);
        tape.evaluate();
        for (int i = 0; i < N; ++i) { g[i] = yin[i].getGradient(); g[N + i] = xs[i].getGradient(); y[i] = ys[i].getValue(); }
        tape.reset();
    }
#endif
#if defined(STUDY_HAVE_ENZYME)
    static void obj(double* ys, const double* xs) { ode_rk4_step(arr_mut<N>(ys), arr<N>(xs), 0.2); }
    static void enzyme(const double* x, double* g, double* y) {
        for (int i = 0; i < N; ++i) { y[i] = x[i]; g[i] = 1.0; g[N + i] = 0; }   // g[0..N) is y's shadow: seed in, gradient out
        __enzyme_autodiff<void>((void*)obj, enzyme_dup, y, g, enzyme_dup, x + N, g + N);
    }
#endif
};

struct options {
    int runs = 20, warmups = 3;
    std::vector<std::string> names;
};

double median(std::vector<double> v) {
    std::sort(v.begin(), v.end());
    const std::size_t n = v.size();
    return n % 2 ? v[n / 2] : 0.5 * (v[n / 2 - 1] + v[n / 2]);
}

void print_samples(const char* key, const std::vector<double>& v) {
    std::printf("\"%s\": [", key);
    for (std::size_t i = 0; i < v.size(); ++i) std::printf("%s%.3f", i ? ", " : "", v[i]);
    std::printf("]");
}

const char* compiler_id() {
#if defined(__clang__)
    return "clang " __clang_version__;
#else
    return "gcc " __VERSION__;
#endif
}

struct visitor {
    options opt;
    double sink = 0.0;

    template <class E>
    void run() {
        if (!opt.names.empty() && std::find(opt.names.begin(), opt.names.end(), E::name) == opt.names.end()) return;
        constexpr int NI = E::n_in, NO = E::n_out;
        const std::size_t N = E::points;
        std::mt19937_64 g(0x57ad1e5ull ^ std::hash<std::string>{}(E::name));
        std::vector<double> x(N * NI), y(N * NO), grad(N * NI, 0.0);
        for (std::size_t p = 0; p < N; ++p)
            for (int i = 0; i < NI; ++i) {
                double lo, hi;
                E::domain(i, lo, hi);
                std::uniform_real_distribution<double> u(lo, hi);
                x[p * NI + i] = u(g);
            }
        auto pt_aad = [&](std::size_t p, double* gp, double* yp) { E::adjoint(&x[p * NI], gp, yp); };
        auto pt_primal = [&](std::size_t p, double*, double* yp) { E::primal(&x[p * NI], yp); };
#if defined(STUDY_HAVE_CODIPACK)
        auto pt_codi = [&](std::size_t p, double* gp, double* yp) { E::codi(&x[p * NI], gp, yp); };
#endif
#if defined(STUDY_HAVE_ENZYME)
        auto pt_enzyme = [&](std::size_t p, double* gp, double* yp) { E::enzyme(&x[p * NI], gp, yp); };
#endif

        // ---- gradient cross-check ----------------------------------------------------------------------------
        double d_codi = -1, d_enzyme = -1;
        std::vector<double> ga(NI), gb(NI), ya(NO), yb(NO);
        auto cmp = [&] {
            double m = 0;
            for (int i = 0; i < NI; ++i) m = std::max(m, std::fabs(ga[i] - gb[i]) / std::max(1.0, std::fabs(ga[i])));
            return m;
        };
        for (std::size_t p = 0; p < 16 && p < N; ++p) {
            std::fill(ga.begin(), ga.end(), 0.0);
            pt_aad(p, ga.data(), ya.data());
#if defined(STUDY_HAVE_CODIPACK)
            std::fill(gb.begin(), gb.end(), 0.0); pt_codi(p, gb.data(), yb.data()); d_codi = std::max(d_codi, cmp());
#endif
#if defined(STUDY_HAVE_ENZYME)
            std::fill(gb.begin(), gb.end(), 0.0); pt_enzyme(p, gb.data(), yb.data()); d_enzyme = std::max(d_enzyme, cmp());
#endif
        }

        // ---- timing ------------------------------------------------------------------------------------------
        auto per_point = [&](auto& body) {
            const auto t0 = std::chrono::steady_clock::now();
            for (std::size_t p = 0; p < N; ++p) body(p, &grad[p * NI], &y[p * NO]);
            const auto t1 = std::chrono::steady_clock::now();
            sink += y[N / 2 * NO] + grad[N / 3 * NI];
            return std::chrono::duration<double, std::nano>(t1 - t0).count() / double(N);
        };
        std::vector<std::function<double()>> backends;
        std::vector<std::string> labels;
        backends.push_back([&] { return per_point(pt_primal); }); labels.push_back("primal");
        backends.push_back([&] { return per_point(pt_aad); });    labels.push_back("aad");
#if defined(STUDY_HAVE_CODIPACK)
        backends.push_back([&] { return per_point(pt_codi); });   labels.push_back("codi");
#endif
#if defined(STUDY_HAVE_ENZYME)
        backends.push_back([&] { return per_point(pt_enzyme); }); labels.push_back("enzyme");
#endif
        const std::size_t B_ = backends.size();
        std::vector<std::vector<double>> samples(B_);
        for (int r = 0; r < opt.warmups; ++r) for (auto& b : backends) b();
        for (int r = 0; r < opt.runs; ++r)
            for (std::size_t j = 0; j < B_; ++j) { const std::size_t b = (j + r) % B_; samples[b].push_back(backends[b]()); }

        std::printf("{\"function\": \"%s\", \"base\": \"%s\", \"compiler\": \"%s\", \"n_in\": %d, \"n_out\": %d, "
                    "\"points\": %zu, \"warmups\": %d, \"runs\": %d, ",
                    E::name, E::base, compiler_id(), NI, NO, N, opt.warmups, opt.runs);
        for (std::size_t b = 0; b < B_; ++b) std::printf("\"%s_ns\": %.3f, ", labels[b].c_str(), median(samples[b]));
        std::printf("\"grad_maxrel_codi_vs_aad\": %s, \"grad_maxrel_enzyme_vs_aad\": %s, ",
                    d_codi < 0 ? "null" : std::to_string(d_codi).c_str(), d_enzyme < 0 ? "null" : std::to_string(d_enzyme).c_str());
        for (std::size_t b = 0; b < B_; ++b) { print_samples((labels[b] + "_samples_ns").c_str(), samples[b]); std::printf(", "); }
        std::printf("\"checksum\": %.6g}\n", sink);
        std::fflush(stdout);
    }
};

}  // namespace

int main(int argc, char** argv) {
    visitor v;
    for (int i = 1; i < argc; ++i) {
        if (!std::strcmp(argv[i], "--runs") && i + 1 < argc) v.opt.runs = std::atoi(argv[++i]);
        else if (!std::strcmp(argv[i], "--warmups") && i + 1 < argc) v.opt.warmups = std::atoi(argv[++i]);
        else v.opt.names.emplace_back(argv[i]);
    }
    // ode_rk4_step<100000> on the CoDiPack type keeps several N-arrays of 16-byte scalars on the stack.
    run_with_stack(std::size_t(1) << 30, [&] {
        v.template run<gb_eval<A::gb_2_5_named, 2, 5>>();       v.template run<gb_eval<A::gb_10_10_named, 10, 10>>();
        v.template run<gb_eval<A::gb_20_25_named, 20, 25>>();   v.template run<gb_eval<A::gb_32_50_named, 32, 50>>();
        v.template run<gb_eval<A::gb_64_100_named, 64, 100>>();
        v.template run<gl_eval<A::gl_2_5_named, 2, 5>>();       v.template run<gl_eval<A::gl_10_10_named, 10, 10>>();
        v.template run<gl_eval<A::gl_20_25_named, 20, 25>>();   v.template run<gl_eval<A::gl_32_50_named, 32, 50>>();
        v.template run<gl_eval<A::gl_64_100_named, 64, 100>>();
        v.template run<gw_eval<A::gw_2_5_named, 2, 5>>();       v.template run<gw_eval<A::gw_10_10_named, 10, 10>>();
        v.template run<gw_eval<A::gw_20_25_named, 20, 25>>();   v.template run<gw_eval<A::gw_32_50_named, 32, 50>>();
        v.template run<gw_eval<A::gw_64_100_named, 64, 100>>();
        v.template run<ba_reproj_eval>();
        v.template run<ba_weight_eval>();
        v.template run<llsq_eval>();
        v.template run<ode_eval<A::ode_1k_named, 1000>>();
        v.template run<ode_eval<A::ode_10k_named, 10000>>();
        v.template run<ode_eval<A::ode_100k_named, 100000>>();
    });
    return 0;
}
