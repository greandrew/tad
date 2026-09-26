// study/baselines/tierB/baseline_bench.cpp — Tier B derivative baselines (study/PROTOCOL.md §12).
//
// Written by the experimenter outside the blinded runs; study/ is stripped from every snapshot, so no
// derivation session (Tier B, or Tier D on these functions) can read it. Every tool differentiates the
// *same forward header* in src/forward/tierB/ — nothing is re-implemented:
//   aad      the installed agent-written adjoint, through study/bench/functions_tierB.hpp
//   codi     CoDiPack reverse mode (codi::RealReverse, Jacobi tape): the forward instantiated on the
//            CoDiPack type, via codi_shim.hpp; per point: register inputs, record, seed, evaluate, reset
//   enzyme   Enzyme (clang 19 plugin, GradBench's tool-enzyme image): __enzyme_autodiff on the forward
//            instantiated on double
// Same points, domains and sizes as study/bench (functions_tierB.hpp); median of RUNS passes after
// WARMUPS passes per backend, backends interleaved in rotating order so none inherits a warm cache.
// Before timing, the gradients of every available backend are compared on 16 points (max relative
// difference, reported). One JSON line per function on stdout; run_baselines.sh pins and records.
//
//   baseline_bench [--points N] [--runs R] [--warmups W] [name ...]
// Build: with -DSTUDY_HAVE_CODIPACK and CoDiPack's include dir (g++), or with -DSTUDY_HAVE_ENZYME and
// -fplugin=ClangEnzyme-19.so (clang 19). Both builds time primal and aad as well.
#if defined(STUDY_HAVE_CODIPACK)
#include "study/baselines/tierB/codi_shim.hpp"   // before the forwards: they call qualified aad:: math
#endif
#include "study/bench/functions_tierB.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <random>
#include <string>
#include <thread>
#include <vector>

#if defined(STUDY_HAVE_ENZYME)
extern int enzyme_dup, enzyme_const, enzyme_dupnoneed;
template <typename RT, typename... Args>
RT __enzyme_autodiff(void*, Args...);
#endif

namespace {
namespace B = study::tierB;

// ---- the forward of each entry as f<S, C>(x active inputs, c constants, y outputs) --------------
// Layouts are those of functions_tierB.hpp; n_act inputs are differentiated, the rest are constants.
struct roe_eval : B::roe_flux_fn {
    static constexpr int n_act = 6;
    template <class S, class C>
    static void f(const S* x, const C*, S* y) {
        const S qL[3] = {x[0], x[1], x[2]}, qR[3] = {x[3], x[4], x[5]};
        S F[3];
        roe_flux(qL, qR, F);
        y[0] = F[0]; y[1] = F[1]; y[2] = F[2];
    }
};
struct burgers_eval : B::burgers_16_16_named {
    static constexpr int n_act = 16;
    template <class S, class C>
    static void f(const S* x, const C*, S* y) {
        S u[16];
        for (int i = 0; i < 16; ++i) u[i] = x[i];
        y[0] = burgers_steps<16>(u);
    }
};
struct lorenz_eval : B::lorenz_32_named {
    static constexpr int n_act = 6;
    template <class S, class C>
    static void f(const S* x, const C*, S* y) { y[0] = lorenz_rk4<32>(x[0], x[1], x[2], x[3], x[4], x[5]); }
};
struct stencil_eval : B::stencil_4_4_named {
    static constexpr int n = 4, n_act = 2 * n * n + 4 * n;
    template <class S, class C>
    static void f(const S* x, const C*, S* y) {
        S u[n * n], fr[n * n], w[n], e[n], s[n], no[n];
        for (int k = 0; k < n * n; ++k) { u[k] = x[k]; fr[k] = x[n * n + 4 * n + k]; }
        for (int i = 0; i < n; ++i) { w[i] = x[n * n + i]; e[i] = x[n * n + n + i]; s[i] = x[n * n + 2 * n + i]; no[i] = x[n * n + 3 * n + i]; }
        stencil_inplace<4>(u, w, e, s, no, fr);
        for (int k = 0; k < n * n; ++k) y[k] = u[k];
    }
};
template <class Base, int Nmat>
struct libor_eval : Base {
    static constexpr int N = Nmat + 40, n_act = 2 * N - 1;
    template <class S, class C>
    static void f(const S* x, const C* c, S* y) {
        S L0[N], lam[N - 1], Z[Nmat];
        for (int i = 0; i < N; ++i) L0[i] = x[i];
        for (int i = 0; i < N - 1; ++i) lam[i] = x[N + i];
        for (int k = 0; k < Nmat; ++k) Z[k] = S(c[k]);
        y[0] = libor_pathwise<Nmat>(L0, lam, Z);
    }
};
struct piecewise_eval : B::piecewise_mix_fn {
    static constexpr int n_act = 3;
    template <class S, class C>
    static void f(const S* x, const C*, S* y) { y[0] = piecewise_mix(x[0], x[1], x[2]); }
};

struct options {
    std::size_t points = std::size_t(1) << 16;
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
        constexpr int NI = E::n_in, NO = E::n_out, NA = E::n_act, NC = NI - NA > 0 ? NI - NA : 1;
        const std::size_t N = opt.points;
        std::mt19937_64 g(0x57ad1e5ull ^ std::hash<std::string>{}(E::name));   // perf_bench's points
        std::vector<double> x(N * NI), y(N * NO), grad(N * NI);
        for (std::size_t p = 0; p < N; ++p)
            for (int i = 0; i < NI; ++i) {
                double lo, hi;
                E::domain(i, lo, hi);
                std::uniform_real_distribution<double> u(lo, hi);
                x[p * NI + i] = u(g);
            }

        // one point of each backend: gradient of sum_k y_k w.r.t. the n_act active inputs into gp
        auto pt_aad = [&](std::size_t p, double* gp, double* yp) { E::adjoint(&x[p * NI], gp, yp); };
#if defined(STUDY_HAVE_CODIPACK)
        using R = codi::RealReverse;
        auto& tape = R::getTape();
        auto pt_codi = [&](std::size_t p, double* gp, double* yp) {
            R xs[NA], ys[NO];
            tape.setActive();
            for (int i = 0; i < NA; ++i) { xs[i] = x[p * NI + i]; tape.registerInput(xs[i]); }
            E::template f<R, double>(xs, &x[p * NI + NA], ys);
            for (int k = 0; k < NO; ++k) tape.registerOutput(ys[k]);
            tape.setPassive();
            for (int k = 0; k < NO; ++k) { ys[k].setGradient(1.0); yp[k] = ys[k].getValue(); }
            tape.evaluate();
            for (int i = 0; i < NA; ++i) gp[i] = xs[i].getGradient();
            tape.reset();
        };
#endif
#if defined(STUDY_HAVE_ENZYME)
        auto pt_enzyme = [&](std::size_t p, double* gp, double* yp) {
            double dy[NO];
            for (int k = 0; k < NO; ++k) dy[k] = 1.0;
            for (int i = 0; i < NA; ++i) gp[i] = 0.0;
            __enzyme_autodiff<void>((void*)E::template f<double, double>, enzyme_dup, &x[p * NI], gp,
                                    enzyme_const, &x[p * NI + NA], enzyme_dup, yp, dy);
        };
#endif
        (void)NC;

        // ---- gradient cross-check on 16 points --------------------------------------------------
        double d_codi = -1, d_enzyme = -1;
        for (std::size_t p = 0; p < 16 && p < N; p += 1) {
            double ga[NI] = {}, ya[NO];
            pt_aad(p, ga, ya);
            auto cmp = [&](double* gb) {
                double m = 0;
                for (int i = 0; i < NA; ++i) m = std::max(m, std::fabs(ga[i] - gb[i]) / std::max(1.0, std::fabs(ga[i])));
                return m;
            };
#if defined(STUDY_HAVE_CODIPACK)
            { double gb[NA], yb[NO]; pt_codi(p, gb, yb); d_codi = std::max(d_codi, cmp(gb)); }
#endif
#if defined(STUDY_HAVE_ENZYME)
            { double gb[NA], yb[NO]; pt_enzyme(p, gb, yb); d_enzyme = std::max(d_enzyme, cmp(gb)); }
#endif
        }

        // ---- timing -------------------------------------------------------------------------------
        auto per_point = [&](auto& body) {
            const auto t0 = std::chrono::steady_clock::now();
            for (std::size_t p = 0; p < N; ++p) body(p, &grad[p * NI], &y[p * NO]);
            const auto t1 = std::chrono::steady_clock::now();
            sink += y[N / 2 * NO] + grad[N / 3 * NI];
            return std::chrono::duration<double, std::nano>(t1 - t0).count() / double(N);
        };
        auto pt_primal = [&](std::size_t p, double*, double* yp) { E::primal(&x[p * NI], yp); };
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

        std::printf("{\"function\": \"%s\", \"base\": \"%s\", \"compiler\": \"%s\", \"n_in\": %d, \"n_active\": %d, \"n_out\": %d, "
                    "\"points\": %zu, \"warmups\": %d, \"runs\": %d, ",
                    E::name, E::base, compiler_id(), NI, NA, NO, N, opt.warmups, opt.runs);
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
        if (!std::strcmp(argv[i], "--points") && i + 1 < argc) v.opt.points = std::strtoull(argv[++i], nullptr, 10);
        else if (!std::strcmp(argv[i], "--runs") && i + 1 < argc) v.opt.runs = std::atoi(argv[++i]);
        else if (!std::strcmp(argv[i], "--warmups") && i + 1 < argc) v.opt.warmups = std::atoi(argv[++i]);
        else v.opt.names.emplace_back(argv[i]);
    }
    // libor_pathwise_nmat40's adjoint keeps ~160 KB per call in local arrays: run on a large stack.
    std::thread t([&] {
        v.template run<roe_eval>();
        v.template run<burgers_eval>();
        v.template run<lorenz_eval>();
        v.template run<stencil_eval>();
        v.template run<libor_eval<B::libor_4_named, 4>>();
        v.template run<piecewise_eval>();
        v.template run<libor_eval<B::libor_40_named, 40>>();
    });
    t.join();
    return 0;
}
