// study/tierC/cuda_repro/repro_eos_dP.cu — Session C3: a minimal reproducer of the device fault of the Tier C
// V4 test. One thread per point calls the installed eos_dP_adj; VAR chooses which ad<double> leaves live in
// global memory (1 out, 2 rho and T, 3 rho, 4 T). With nvcc 13.0 (-arch=native, RTX 4090) the kernel faults
// ("an illegal memory access", compute-sanitizer: invalid __local__ read in aad::detail::push) for WRT=0 and
// VAR 2 or 4 — T in global memory — at NVVM -O2/-O3 (the default) and runs, equal to the host to 2e-15, at
// -Xcicc -O0/-O1 and -G, and with all leaves thread-local. The host build of the same calls is clean under gcc
// and clang ASan (use-after-scope) + UBSan and valgrind. See run.sh and README.md.
#include <aad/aad.hpp>
#include "src/forward/tierC/eos_press.hpp"
#include "src/forward/tierC/eos_dP.hpp"
#include "src/adjoint/eos_dP_adj.hpp"
#include <cuda_runtime.h>
#include <cstdio>
#include <random>
#include <vector>
#ifndef WRT
#define WRT 0
#endif
__global__ void k(const double* x, const int* ph, double* g, aad::ad<double>* slots, int n) {
    const int p = blockIdx.x * blockDim.x + threadIdx.x;
    if (p >= n) return;
    aad::ad<double>* s = slots + 3 * p;   // leaves in global memory, as the V4 harness keeps them
    s[0] = aad::ad<double>(x[2 * p]); s[1] = aad::ad<double>(x[2 * p + 1]); s[2] = aad::ad<double>(0.0);
    s[2].a = 1.0;
    aad::ad<double> lr(x[2 * p]), lT(x[2 * p + 1]), lo; lo.a = 1.0;
#if VAR == 1   // only the output in global memory
    eos_dP_adj(lr, lT, ph[p], WRT, s[2]); g[2 * p] = lr.a; g[2 * p + 1] = lT.a;
#elif VAR == 2 // only the inputs in global memory
    eos_dP_adj(s[0], s[1], ph[p], WRT, lo); g[2 * p] = s[0].a; g[2 * p + 1] = s[1].a;
#elif VAR == 3 // only rho in global memory
    eos_dP_adj(s[0], lT, ph[p], WRT, lo); g[2 * p] = s[0].a; g[2 * p + 1] = lT.a;
#else          // only T in global memory
    eos_dP_adj(lr, s[1], ph[p], WRT, lo); g[2 * p] = lr.a; g[2 * p + 1] = s[1].a;
#endif
}
int main() {
    const int n = 1 << 14;
    const double rr[7] = {8.43, 7.018, 3.222, 3.470, 3.562, 3.983, 4.059};
    std::mt19937_64 gen(0x7c005);
    std::uniform_real_distribution<double> u(0, 1);
    std::vector<double> x(2 * n), g(2 * n);
    std::vector<int> ph(n);
    for (int i = 0; i < n; i++) { ph[i] = i % 7; x[2 * i] = rr[ph[i]] * (1 + u(gen)); x[2 * i + 1] = 300 + 2700 * u(gen); }
    double *dx, *dg; int* dp; aad::ad<double>* ds; cudaMalloc(&ds, 3 * n * sizeof(aad::ad<double>));
    cudaMalloc(&dx, 16 * n); cudaMalloc(&dg, 16 * n); cudaMalloc(&dp, 4 * n);
    cudaMemcpy(dx, x.data(), 16 * n, cudaMemcpyHostToDevice); cudaMemcpy(dp, ph.data(), 4 * n, cudaMemcpyHostToDevice);
    k<<<n / 128, 128>>>(dx, dp, dg, ds, n);
    cudaError_t e = cudaDeviceSynchronize();
    std::printf("WRT %d: %s\n", WRT, cudaGetErrorString(e));
    if (e != cudaSuccess) return 1;
    cudaMemcpy(g.data(), dg, 16 * n, cudaMemcpyDeviceToHost);
    double m = 0;
    for (int i = 0; i < n; i++) {
        aad::ad<double> r(x[2 * i]), T(x[2 * i + 1]), out; out.a = 1.0;
        eos_dP_adj(r, T, ph[i], WRT, out);
        for (int j = 0; j < 2; j++) { double h = j ? T.a : r.a; double d = g[2 * i + j]; m = std::fmax(m, std::fabs(d - h) / std::fmax(1.0, std::fabs(h))); }
    }
    std::printf("max rel dev vs host %.3g\n", m);
}
