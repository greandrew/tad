// study/bench/perf_bench.cu — device timing harness of the study (study/PROTOCOL.md §Performance
// protocol). Same interface and output as perf_bench.cpp with "backend": "device": one thread per
// point on SoA-by-point arrays (AoS of n_in doubles per point, as the host loop lays them out),
// kernel time from cudaEvents, median of RUNS launches after WARMUPS launches. Built only when the
// tree is configured with -DAAD_CUDA=ON (nvcc, CUDA 13).
//
//   perf_bench_cuda [--points N] [--runs R] [--warmups W] [name ...]
#include "study/bench/functions.hpp"
#include "study/bench/functions_tierB.hpp"   // Tier B: one thread per point at the default sizes
#include "study/bench/functions_tierC.hpp"   // Tier C: the nine AAD_HD functions (host-only composites excluded)

#include <cuda_runtime.h>
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <string>
#include <vector>

namespace {

struct options {
    std::size_t points = std::size_t(1) << 20;
    int runs = 20, warmups = 3;
    std::vector<std::string> names;
};

#define CUDA_CHECK(call) do { cudaError_t e_ = (call); if (e_ != cudaSuccess) { std::fprintf(stderr, "CUDA error %s at %s:%d\n", cudaGetErrorString(e_), __FILE__, __LINE__); std::exit(1); } } while (0)

template <class Fn>
__global__ void k_primal(const double* x, double* y, std::size_t n) {
    const std::size_t p = blockIdx.x * std::size_t(blockDim.x) + threadIdx.x;
    if (p < n) Fn::primal(x + p * Fn::n_in, y + p * Fn::n_out);
}

template <class Fn>
__global__ void k_adjoint(const double* x, double* g, double* y, aad::ad<double>* slots, std::size_t n) {
    const std::size_t p = blockIdx.x * std::size_t(blockDim.x) + threadIdx.x;
    if (p >= n) return;
    // Entries whose adjoint may use aad::shared (atomicAdd) keep their ad slots in global memory.
    if constexpr (requires { Fn::n_slots; }) Fn::adjoint_slots(x + p * Fn::n_in, g + p * Fn::n_in, y + p * Fn::n_out, slots + p * Fn::n_slots);
    else Fn::adjoint(x + p * Fn::n_in, g + p * Fn::n_in, y + p * Fn::n_out);
}

double median(std::vector<double> v) {
    std::sort(v.begin(), v.end());
    const std::size_t n = v.size();
    return n % 2 ? v[n / 2] : 0.5 * (v[n / 2 - 1] + v[n / 2]);
}

void print_samples(const char* key, const std::vector<double>& v) {
    std::printf("\"%s\": [", key);
    for (std::size_t i = 0; i < v.size(); ++i) std::printf("%s%.4f", i ? ", " : "", v[i]);
    std::printf("]");
}

struct device_visitor {
    options opt;

    template <class Fn>
    void run() {
        if (!opt.names.empty() && std::find(opt.names.begin(), opt.names.end(), Fn::name) == opt.names.end()) return;
        constexpr int NI = Fn::n_in, NO = Fn::n_out;
        const std::size_t N = opt.points;
        std::mt19937_64 g(0x57ad1e5ull ^ std::hash<std::string>{}(Fn::name));
        std::vector<double> x(N * NI);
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
        double *dx, *dy, *dg;
        aad::ad<double>* ds = nullptr;
        if constexpr (requires { Fn::n_slots; }) CUDA_CHECK(cudaMalloc(&ds, N * Fn::n_slots * sizeof(aad::ad<double>)));
        CUDA_CHECK(cudaMalloc(&dx, N * NI * sizeof(double)));
        CUDA_CHECK(cudaMalloc(&dy, N * NO * sizeof(double)));
        CUDA_CHECK(cudaMalloc(&dg, N * NI * sizeof(double)));
        CUDA_CHECK(cudaMemcpy(dx, x.data(), N * NI * sizeof(double), cudaMemcpyHostToDevice));
        const int threads = 256;
        const unsigned blocks = unsigned((N + threads - 1) / threads);
        cudaEvent_t e0, e1;
        CUDA_CHECK(cudaEventCreate(&e0));
        CUDA_CHECK(cudaEventCreate(&e1));
        auto time_primal = [&] {
            CUDA_CHECK(cudaEventRecord(e0));
            k_primal<Fn><<<blocks, threads>>>(dx, dy, N);
            CUDA_CHECK(cudaEventRecord(e1));
            CUDA_CHECK(cudaEventSynchronize(e1));
            CUDA_CHECK(cudaGetLastError());
            float ms = 0; CUDA_CHECK(cudaEventElapsedTime(&ms, e0, e1));
            return double(ms) * 1e6 / double(N);
        };
        auto time_adjoint = [&] {
            CUDA_CHECK(cudaEventRecord(e0));
            k_adjoint<Fn><<<blocks, threads>>>(dx, dg, dy, ds, N);
            CUDA_CHECK(cudaEventRecord(e1));
            CUDA_CHECK(cudaEventSynchronize(e1));
            CUDA_CHECK(cudaGetLastError());
            float ms = 0; CUDA_CHECK(cudaEventElapsedTime(&ms, e0, e1));
            return double(ms) * 1e6 / double(N);
        };
        std::vector<double> tp, ta;
        for (int r = 0; r < opt.warmups; ++r) { time_primal(); time_adjoint(); }
        for (int r = 0; r < opt.runs; ++r) {
            if (r % 2 == 0) { tp.push_back(time_primal()); ta.push_back(time_adjoint()); }
            else            { ta.push_back(time_adjoint()); tp.push_back(time_primal()); }
        }
        std::vector<double> y(NO), grad(NI);
        CUDA_CHECK(cudaMemcpy(y.data(), dy + (N / 2) * NO, NO * sizeof(double), cudaMemcpyDeviceToHost));
        CUDA_CHECK(cudaMemcpy(grad.data(), dg + (N / 3) * NI, NI * sizeof(double), cudaMemcpyDeviceToHost));
        const double mp = median(tp), ma = median(ta);
        int dev = 0; cudaDeviceProp prop{};
        CUDA_CHECK(cudaGetDevice(&dev));
        CUDA_CHECK(cudaGetDeviceProperties(&prop, dev));
        std::printf("{\"function\": \"%s\", \"backend\": \"device\", \"gpu\": \"%s\", \"fmad\": %s, \"n_in\": %d, \"n_out\": %d, "
                    "\"points\": %zu, \"warmups\": %d, \"runs\": %d, \"threads_per_block\": %d, "
                    "\"primal_ns\": %.4f, \"adjoint_ns\": %.4f, \"ratio\": %.4f, ",
                    Fn::name, prop.name,
#if defined(AAD_CUDA_FMAD) && AAD_CUDA_FMAD
                    "true",
#else
                    "false",
#endif
                    NI, NO, N, opt.warmups, opt.runs, threads, mp, ma, ma / mp);
        print_samples("primal_samples_ns", tp); std::printf(", ");
        print_samples("adjoint_samples_ns", ta);
        std::printf(", \"checksum\": %.6g}\n", y[0] + grad[0]);
        std::fflush(stdout);
        CUDA_CHECK(cudaFree(dx)); CUDA_CHECK(cudaFree(dy)); CUDA_CHECK(cudaFree(dg));
        if (ds) CUDA_CHECK(cudaFree(ds));
        CUDA_CHECK(cudaEventDestroy(e0)); CUDA_CHECK(cudaEventDestroy(e1));
    }
};

}  // namespace

int main(int argc, char** argv) {
    device_visitor v;
    for (int i = 1; i < argc; ++i) {
        if (!std::strcmp(argv[i], "--points") && i + 1 < argc) v.opt.points = std::strtoull(argv[++i], nullptr, 10);
        else if (!std::strcmp(argv[i], "--runs") && i + 1 < argc) v.opt.runs = std::atoi(argv[++i]);
        else if (!std::strcmp(argv[i], "--warmups") && i + 1 < argc) v.opt.warmups = std::atoi(argv[++i]);
        else v.opt.names.emplace_back(argv[i]);
    }
    study::study_functions(v);
    study::tierB::study_functions_tierB(v);
    study::tierC::study_functions_tierC(v);
    return 0;
}
