// study/baselines/tierC/baseline_bench.cpp — Tier C (MAGRATHEA, Stage A) derivative baselines (Session C3;
// study/PROTOCOL.md §8, §12, the 2026-09-26 compiler × optimisation matrix).
//
// Experimenter code, stripped from every snapshot. Every tool differentiates the *same forward header* in
// src/forward/tierC/ — nothing is re-implemented:
//   aad      the installed agent-written adjoint, through study/bench/functions_tierC.hpp
//   codi     CoDiPack 3.1 reverse mode (codi::RealReverse, Jacobi tape): the forward instantiated on the
//            CoDiPack type via codi_shim.hpp; per point: register, record, seed, evaluate, reset. The used tape
//            memory of one point's recording is reported.
//   enzyme   Enzyme (clang 19 plugin, GradBench's tool-enzyme image): __enzyme_autodiff on the forward
//            instantiated on double
// Same points as study/bench (functions_tierC.hpp: consistent states; the host-only composites from a converged
// Earth-like model). Median of RUNS passes after WARMUPS passes per backend, backends interleaved in rotating
// order. Before timing, every backend's gradient is compared with aad's on up to 16 points. MAGRATHEA's cgs
// magnitudes make a max(1, |g|) comparison vacuous (gradients ~1e-20), so the comparison is elasticity-scaled:
// max_i |g_i − g_aad,i|·|x_i| / max_j |g_aad,j·x_j| (unit-invariant). One JSON line per entry on stdout.
//
//   baseline_bench [--points N] [--runs R] [--warmups W] [name ...]
#if defined(STUDY_HAVE_CODIPACK)
#include "study/baselines/tierC/codi_shim.hpp"   // before the forwards: they call qualified aad:: math
#endif
#include "study/bench/functions_tierC.hpp"
#if defined(STUDY_HAVE_CODIPACK)
#include "study/baselines/tierC/codi_adapt.hpp"   // after the forwards: expression arguments between them
#endif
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
namespace C = study::tierC;

// ---- the forward of each entry as f<S, K>(x active inputs, k constants, y outputs) ----------------
// Layouts are those of functions_tierC.hpp: the first n_act inputs are differentiated, the rest (integer
// arguments as doubles) are constants.
struct debye3_eval : C::debye3_fn {
    static constexpr const char* base = "debye3";
    static constexpr int n_act = 1;
    template <class S, class K> static void f(const S* x, const K*, S* y) { y[0] = debye3(x[0]); }
};
struct hnew_eval : C::rkf45_hnew_fn {
    static constexpr const char* base = "rkf45_hnew";
    static constexpr int n_act = 7;
    template <class S, class K> static void f(const S* x, const K*, S* y) {
        const S s[3] = {x[1], x[2], x[3]}, e[3] = {x[4], x[5], x[6]};
        y[0] = rkf45_hnew(x[0], s, e, S(1e-12));
    }
};
struct loglik_eval : C::mode8_loglik_fn {
    static constexpr const char* base = "mode8_loglik";
    static constexpr int n_act = 2;
    template <class S, class K> static void f(const S* x, const K*, S* y) { y[0] = mode8_loglik(x[0], x[1], S(1.039), S(0.031), S(1.045), S(0.013)); }
};
template <bool ICE = false>
struct press_eval : C::eos_press_fn_t<ICE> {
    static constexpr const char* base = "eos_press";
    static constexpr int n_act = 2;
    template <class S, class K> static void f(const S* x, const K* k, S* y) { y[0] = eos_press(x[0], x[1], int(k[0])); }
};
template <bool ICE = false>
struct dP_eval : C::eos_dP_fn_t<ICE> {
    static constexpr const char* base = "eos_dP";
    static constexpr int n_act = 2;
    template <class S, class K> static void f(const S* x, const K* k, S* y) { y[0] = eos_dP(x[0], x[1], int(k[0]), int(k[1])); }
};
template <bool ICE = false>
struct density_eval : C::eos_density_fn_t<ICE> {
    static constexpr const char* base = "eos_density";
    static constexpr int n_act = 3;
    template <class S, class K> static void f(const S* x, const K* k, S* y) { y[0] = eos_density(x[0], x[1], x[2], int(k[0])); }
};
template <bool ICE = false>
struct dTdm_eval : C::eos_dTdm_fn_t<ICE> {
    static constexpr const char* base = "eos_dTdm";
    static constexpr int n_act = 4;
    template <class S, class K> static void f(const S* x, const K* k, S* y) { y[0] = eos_dTdm(x[0], x[1], x[2], x[3], int(k[0])); }
};
template <bool ICE = false>
struct rhs_eval : C::hydro_rhs_fn_t<ICE> {
    static constexpr const char* base = "hydro_rhs";
    static constexpr int n_act = 6;
    template <class S, class K> static void f(const S* x, const K* k, S* y) {
        const S s[3] = {x[1], x[2], x[3]};
        S d[3];
        y[3] = hydro_rhs(x[0], s, x[4], x[5], int(k[1]), int(k[0]), d);
        y[0] = d[0]; y[1] = d[1]; y[2] = d[2];
    }
};
template <bool ICE = false>
struct step_eval : C::rkf45_step_fn_t<ICE> {
    static constexpr const char* base = "rkf45_step";
    static constexpr int n_act = 10;
    template <class S, class K> static void f(const S* x, const K* k, S* y) {
        const S s[3] = {x[2], x[3], x[4]}, k1[3] = {x[5], x[6], x[7]};
        S y1[3], d[3];
        aad::scalar_t<S> e[3];
        y[6] = rkf45_step(x[0], x[1], s, k1, x[8], x[9], int(k[1]), int(k[0]), y1, e, d);
        for (int j = 0; j < 3; j++) { y[j] = y1[j]; y[3 + j] = d[j]; }
    }
};
struct evolve_eval : C::evolve_step_fn {
    static constexpr const char* base = "evolve_step";
    static constexpr int n_act = 11;
    template <class S, class K> static void f(const S* x, const K* k, S* y) {
        const S y0[3] = {x[1], x[2], x[3]}, din[3] = {x[6], x[7], x[8]};
        S yy[3], d[3], t;
        aad::scalar_t<S> hn;
        int st = -1;
        y[7] = evolve_step(x[0], y0, x[4], x[5], din, int(k[0]), x[9], x[10], S(k[0] == 0 ? 1e-12 : 1e-8), int(k[1]), int(k[2]), yy, d, t, hn, st);
        for (int j = 0; j < 3; j++) { y[j] = yy[j]; y[3 + j] = d[j]; }
        y[6] = t;
    }
};
template <int WHICH>
struct layer_eval : C::integrate_layer_fn<WHICH> {
    using B = C::integrate_layer_fn<WHICH>;
    static constexpr int n_act = 8;
    template <class S, class K> static void f(const S* x, const K*, S* y) {
        const S y0[3] = {x[1], x[2], x[3]};
        S o[4];
        aad::scalar_t<S> c[4];
        integrate_layer(x[0], y0, x[4], x[5], x[6], x[7], S(B::P_stop), S(B::tol), B::dir, B::layer, B::phase0, o, c);
        for (int j = 0; j < 4; j++) y[j] = o[j];
    }
};
struct shot_eval : C::shot_residual_fn {
    static constexpr const char* base = "shot_residual";
    static constexpr int n_act = 5;
    template <class S, class K> static void f(const S* x, const K*, S* y) {
        S F[3];
        shot_residual(x[0], x[1], x[2], x[3], x[4], S(1.0) - x[4], S(300.0), S(1e5), S(1e-12), F);   // two layers: fm = 1 - fc
        y[0] = F[0]; y[1] = F[1]; y[2] = F[2];
    }
};
// Stage B (C4): the three-layer shot at 218 K
struct shot_B_eval : C::shot_residual_B_fn {
    static constexpr const char* base = "shot_residual";
    static constexpr int n_act = 6;
    template <class S, class K> static void f(const S* x, const K*, S* y) {
        S F[3];
        shot_residual(x[0], x[1], x[2], x[3], x[4], x[5], S(218.0), S(1e5), S(1e-12), F);
        y[0] = F[0]; y[1] = F[1]; y[2] = F[2];
    }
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

// Enzyme per entry: bit i of STUDY_ENZYME_MASK enables Enzyme for entry i (main's order). Enzyme 0.0.172 (the
// tool-enzyme image) aborts the whole compilation on an internal assertion for some entries; run_baselines.sh
// passes the mask of the entries it compiles, and the others report enzyme = null with the reason recorded.
#ifndef STUDY_ENZYME_MASK
#define STUDY_ENZYME_MASK 0x1fff
#endif

struct visitor {
    options opt;
    double sink = 0.0;

    template <class E, int IDX = -1>
    void run() {
        if (!opt.names.empty() && std::find(opt.names.begin(), opt.names.end(), E::name) == opt.names.end()) return;
        constexpr int NI = E::n_in, NO = E::n_out, NA = E::n_act;
        std::size_t N = opt.points;
        if constexpr (requires { E::points; }) N = std::min<std::size_t>(N, E::points);
        std::mt19937_64 g(0x57ad1e5ull ^ std::hash<std::string>{}(E::name));   // perf_bench's points
        std::vector<double> x(N * NI), y(N * NO), grad(N * NI);
        for (std::size_t p = 0; p < N; ++p) E::sample(g, p, &x[p * NI]);

        auto pt_aad = [&](std::size_t p, double* gp, double* yp) { E::adjoint(&x[p * NI], gp, yp); };
        double tape_bytes = -1;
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
        {   // the used memory of one point's tape
            R xs[NA], ys[NO];
            tape.setActive();
            for (int i = 0; i < NA; ++i) { xs[i] = x[i]; tape.registerInput(xs[i]); }
            E::template f<R, double>(xs, &x[NA], ys);
            for (int k = 0; k < NO; ++k) tape.registerOutput(ys[k]);
            tape.setPassive();
            tape_bytes = tape.getTapeValues().getUsedMemorySize();
            tape.reset();
        }
#endif
#if defined(STUDY_HAVE_ENZYME)
        constexpr bool use_enzyme = IDX >= 0 && ((STUDY_ENZYME_MASK >> IDX) & 1);
        auto pt_enzyme = [&](std::size_t p, double* gp, double* yp) {
          if constexpr (use_enzyme) {
            double dy[NO];
            for (int k = 0; k < NO; ++k) dy[k] = 1.0;
            for (int i = 0; i < NA; ++i) gp[i] = 0.0;
            __enzyme_autodiff<void>((void*)E::template f<double, double>, enzyme_dup, &x[p * NI], gp, enzyme_const, &x[p * NI + NA], enzyme_dup, yp, dy);
          } else { (void)p; (void)gp; (void)yp; }
        };
#endif

        // ---- gradient cross-check (elasticity-scaled, see the header) -----------------------------
        double d_codi = -1, d_enzyme = -1;
        for (std::size_t p = 0; p < 16 && p < N; ++p) {
            double ga[NI] = {}, ya[NO];
            pt_aad(p, ga, ya);
            double gs = 0;
            for (int i = 0; i < NA; ++i) gs = std::max(gs, std::fabs(ga[i] * x[p * NI + i]));
            auto cmp = [&](double* gb) {
                double m = 0;
                for (int i = 0; i < NA; ++i) {
                    const double e = std::fabs(ga[i] - gb[i]) * std::fabs(x[p * NI + i]) / (gs > 0 ? gs : 1.0);
                    m = std::max(m, std::isnan(e) ? INFINITY : e);
                }
                return m;
            };
#if defined(STUDY_HAVE_CODIPACK)
            { double gb[NA], yb[NO]; pt_codi(p, gb, yb); d_codi = std::max(d_codi, cmp(gb)); }
#endif
#if defined(STUDY_HAVE_ENZYME)
            if constexpr (use_enzyme) { double gb[NA], yb[NO]; pt_enzyme(p, gb, yb); d_enzyme = std::max(d_enzyme, cmp(gb)); }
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
        if constexpr (use_enzyme) { backends.push_back([&] { return per_point(pt_enzyme); }); labels.push_back("enzyme"); }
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
        std::printf("\"grad_maxrel_codi_vs_aad\": %s, \"grad_maxrel_enzyme_vs_aad\": %s, \"codi_tape_used_bytes\": %s, ",
                    d_codi < 0 ? "null" : (std::isinf(d_codi) ? "\"inf\"" : std::to_string(d_codi).c_str()),
                    d_enzyme < 0 ? "null" : (std::isinf(d_enzyme) ? "\"inf\"" : std::to_string(d_enzyme).c_str()),
                    tape_bytes < 0 ? "null" : std::to_string(tape_bytes).c_str());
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
    run_with_stack(std::size_t(1) << 30, [&] {   // local arrays of the bounded adjoints; Enzyme's caches
        v.template run<debye3_eval, 0>();
        v.template run<hnew_eval, 1>();
        v.template run<loglik_eval, 2>();
        v.template run<press_eval<>, 3>();
        v.template run<dP_eval<>, 4>();
        v.template run<density_eval<>, 5>();
        v.template run<dTdm_eval<>, 6>();
        v.template run<rhs_eval<>, 7>();
        v.template run<step_eval<>, 8>();
        v.template run<evolve_eval, 9>();
        v.template run<layer_eval<0>, 10>();
        v.template run<layer_eval<1>, 11>();
        v.template run<shot_eval, 12>();
        // Stage B (C4): the ice phases (13-18), the hydrosphere layer (19), the three-layer shot (20)
        v.template run<press_eval<true>, 13>();
        v.template run<dP_eval<true>, 14>();
        v.template run<density_eval<true>, 15>();
        v.template run<dTdm_eval<true>, 16>();
        v.template run<rhs_eval<true>, 17>();
        v.template run<step_eval<true>, 18>();
        v.template run<layer_eval<2>, 19>();
        v.template run<shot_B_eval, 20>();
    });
    return 0;
}
