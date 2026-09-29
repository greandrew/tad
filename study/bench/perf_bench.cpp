// study/bench/perf_bench.cpp — host timing harness of the study (study/PROTOCOL.md §Performance
// protocol). For every function in study/bench/functions.hpp (or those named on the command line):
// primal time and adjoint time per point over N points, median of RUNS passes after WARMUPS
// passes, and their ratio. Prints one JSON object per function on stdout; study/bench/run_perf.sh
// pins the process, records the environment and splits the output into
// study/results/perf/<tier>/<name>.json.
//
//   perf_bench [--points N] [--runs R] [--warmups W] [name ...]
// Tier A entries (functions_tierA.hpp) cap the point count per function and give a per-input domain;
// Tier B entries (functions_tierB.hpp) give a per-input domain.
#include "study/bench/functions.hpp"
#include "study/bench/functions_tierA.hpp"
#include "study/bench/functions_tierB.hpp"
#include "study/bench/functions_tierC.hpp"
#include "bench/gradbench/aad/aad_tool.hpp"   // run_with_stack

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <string>
#include <vector>

namespace {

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

struct host_visitor {
    options opt;
    double sink = 0.0;

    template <class Fn>
    void run() {
        if (!opt.names.empty() && std::find(opt.names.begin(), opt.names.end(), Fn::name) == opt.names.end()) return;
        constexpr int NI = Fn::n_in, NO = Fn::n_out;
        std::size_t N = opt.points;
        if constexpr (requires { Fn::points; }) N = std::min<std::size_t>(N, Fn::points);   // Tier A: large calls
        std::mt19937_64 g(0x57ad1e5ull ^ std::hash<std::string>{}(Fn::name));
        std::vector<double> x(N * NI), y(N * NO), grad(N * NI);
        for (std::size_t p = 0; p < N; ++p) {
            if constexpr (requires { Fn::sample(g, p, x.data()); }) { Fn::sample(g, p, &x[p * NI]); continue; }   // Tier C: consistent states
            else for (int i = 0; i < NI; ++i) {
                double lo, hi;
                if constexpr (requires { Fn::domain(0, lo, hi); }) Fn::domain(i, lo, hi);
                else { lo = Fn::lo[i]; hi = Fn::hi[i]; }
                std::uniform_real_distribution<double> u(lo, hi);
                x[p * NI + i] = u(g);
            }
        }
        auto pass_primal = [&] {
            for (std::size_t p = 0; p < N; ++p) Fn::primal(&x[p * NI], &y[p * NO]);
        };
        auto pass_adjoint = [&] {
            for (std::size_t p = 0; p < N; ++p) Fn::adjoint(&x[p * NI], &grad[p * NI], &y[p * NO]);
        };
        auto time_pass = [&](auto& pass) {
            const auto t0 = std::chrono::steady_clock::now();
            pass();
            const auto t1 = std::chrono::steady_clock::now();
            sink += y[N / 2 * NO] + grad[N / 3 * NI];
            return std::chrono::duration<double, std::nano>(t1 - t0).count() / double(N);
        };
        std::vector<double> tp, ta;
        // Interleave primal and adjoint passes so neither systematically inherits a warm cache.
        for (int r = 0; r < opt.warmups; ++r) { time_pass(pass_primal); time_pass(pass_adjoint); }
        for (int r = 0; r < opt.runs; ++r) {
            if (r % 2 == 0) { tp.push_back(time_pass(pass_primal)); ta.push_back(time_pass(pass_adjoint)); }
            else            { ta.push_back(time_pass(pass_adjoint)); tp.push_back(time_pass(pass_primal)); }
        }
        const double mp = median(tp), ma = median(ta);
        const char* base = Fn::name;
        if constexpr (requires { Fn::base; }) base = Fn::base;
        std::printf("{\"function\": \"%s\", \"base\": \"%s\", \"backend\": \"host\", \"n_in\": %d, \"n_out\": %d, \"points\": %zu, "
                    "\"warmups\": %d, \"runs\": %d, \"primal_ns\": %.3f, \"adjoint_ns\": %.3f, \"ratio\": %.4f, ",
                    Fn::name, base, NI, NO, N, opt.warmups, opt.runs, mp, ma, ma / mp);
        print_samples("primal_samples_ns", tp); std::printf(", ");
        print_samples("adjoint_samples_ns", ta);
        std::printf(", \"checksum\": %.6g}\n", sink);
        std::fflush(stdout);
    }
};

}  // namespace

int main(int argc, char** argv) {
    host_visitor v;
    for (int i = 1; i < argc; ++i) {
        if (!std::strcmp(argv[i], "--points") && i + 1 < argc) v.opt.points = std::strtoull(argv[++i], nullptr, 10);
        else if (!std::strcmp(argv[i], "--runs") && i + 1 < argc) v.opt.runs = std::atoi(argv[++i]);
        else if (!std::strcmp(argv[i], "--warmups") && i + 1 < argc) v.opt.warmups = std::atoi(argv[++i]);
        else v.opt.names.emplace_back(argv[i]);
    }
    // Tier A adjoints keep per-call storage in local arrays (R5); ode_rk4_step_adj<100000> alone needs
    // more than the default 8 MB stack.
    run_with_stack(std::size_t(1) << 30, [&] {
        study::study_functions(v);
        study::tierA::study_functions_tierA(v);
        study::tierB::study_functions_tierB(v);
        study::tierB::study_functions_tierB_host(v);
        study::tierC::study_functions_tierC(v);
        study::tierC::study_functions_tierC_host(v);
    });
    return 0;
}
