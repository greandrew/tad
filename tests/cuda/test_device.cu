// tests/cuda/test_device.cu — DESIGN.md §8/§9 V4: forward functions and their adjoints run per
// thread on SoA arrays of 1e6 points, V2 (dot-product, dual<T> in the kernel) and V3 (contract)
// evaluated on device, results copied back and compared with the host serial run:
//   AAD_CUDA_FMAD=0 (--fmad=false): bitwise agreement for arithmetic-only functions; functions that
//                   call device math (sin, exp, pow, sqrt) may differ by the libm-vs-CUDA ulp and are
//                   held to 1e-14·max(1,|x|) — the mismatch count is reported;
//   AAD_CUDA_FMAD=1 (default contraction): ≤ 1e-14·max(1,|x|) for every thread-private leaf.
// Shared leaves (aad::shared, atomicAdd): ≤ 1e-12·scale·sqrt(contributors) against the host sum.
// The three uniform-parameter reduction strategies of §8 are checked and timed (the measurement
// the §8 open decision asked for). One executable, ctest name cuda_test_device.
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "src/forward/f_example.hpp"
#include "src/adjoint/f_example_adj.hpp"
#include "src/forward/chain.hpp"
#include "src/adjoint/chain_adj.hpp"
#include "src/forward/sf_substeps.hpp"
#include "src/adjoint/sf_substeps_adj.hpp"
#include "src/forward/ring_fractions.hpp"
#include "src/adjoint/ring_fractions_adj.hpp"

#include <cuda_runtime.h>
#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <random>
#include <vector>

using aad::ad;
using aad::dual;

namespace {

constexpr int N = 1000000;
constexpr int threads = 256;
constexpr int blocks = (N + threads - 1) / threads;
constexpr double tol_device = 1e-14;    // §9 V4: thread-private leaves with default contraction
constexpr double tol_shared = 1e-12;    // §9 V4: shared / reduced leaves, times scale·sqrt(contributors)
#if defined(AAD_CUDA_FMAD) && AAD_CUDA_FMAD
constexpr bool fmad_off = false;
#else
constexpr bool fmad_off = true;
#endif

#define CUDA_CHECK(call) do { cudaError_t e_ = (call); REQUIRE_MESSAGE(e_ == cudaSuccess, cudaGetErrorString(e_)); } while (0)

template <class T>
struct dev {
    T* p = nullptr;
    std::size_t n = 0;
    explicit dev(std::size_t count) : n(count) { cudaMalloc(&p, n * sizeof(T)); }
    explicit dev(const std::vector<T>& h) : dev(h.size()) { cudaMemcpy(p, h.data(), n * sizeof(T), cudaMemcpyHostToDevice); }
    ~dev() { cudaFree(p); }
    dev(const dev&) = delete;
    dev& operator=(const dev&) = delete;
    std::vector<T> download() const { std::vector<T> h(n); cudaMemcpy(h.data(), p, n * sizeof(T), cudaMemcpyDeviceToHost); return h; }
    void zero() { cudaMemset(p, 0, n * sizeof(T)); }
};

std::vector<double> uniform(std::mt19937_64& g, double lo, double hi, int n = N) {
    std::uniform_real_distribution<double> u(lo, hi);
    std::vector<double> v(n);
    for (auto& x : v) x = u(g);
    return v;
}

// Compare a device array with the host serial result. bitwise: exact; else relative 1e-14.
struct cmp_result { std::size_t mismatches = 0; double max_rel = 0.0; };
cmp_result compare(const std::vector<double>& d, const std::vector<double>& h, bool bitwise) {
    cmp_result r;
    for (std::size_t i = 0; i < d.size(); ++i) {
        const double rel = std::fabs(d[i] - h[i]) / std::max(1.0, std::fabs(h[i]));
        r.max_rel = std::max(r.max_rel, rel);
        const bool same = bitwise ? std::bit_cast<std::uint64_t>(d[i]) == std::bit_cast<std::uint64_t>(h[i])
                                  : rel <= tol_device;
        if (!same) ++r.mismatches;
    }
    return r;
}

// ---- kernels ---------------------------------------------------------------------------------

// f_example: value, adjoints (seed ybar), V2 residual and V3 flag per thread.
__global__ void k_f_example(const double* x1, const double* x2, const double* ybar, const double* xd1, const double* xd2,
                            double* y, double* g1, double* g2, double* v2_err, int* v3_ok) {
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= N) return;
    ad<double> a(x1[i]), b(x2[i]), out;
    out.a = ybar[i];
    f_example_adj(a, b, out);
    y[i] = out.v; g1[i] = a.a; g2[i] = b.a;
    // V3: seed consumed, value matches f<double>, inputs untouched; reseed → doubled
    const double fv = f_example(x1[i], x2[i]);
    bool ok = (out.a == 0.0) && (a.v == x1[i]) && (b.v == x2[i]) && (fabs(out.v - fv) <= 1e-14 * fmax(1.0, fabs(out.v)));
    out.a = ybar[i];
    f_example_adj(a, b, out);
    ok = ok && (out.a == 0.0) && (fabs(a.a - 2.0 * g1[i]) <= 1e-14 * fmax(1.0, fabs(g1[i]))) && (fabs(b.a - 2.0 * g2[i]) <= 1e-14 * fmax(1.0, fabs(g2[i])));
    v3_ok[i] = ok ? 1 : 0;
    // V2 in the kernel: dual<T> tangent against the adjoint
    const double ydot = f_example(dual<double>(x1[i], xd1[i]), dual<double>(x2[i], xd2[i])).d;
    const double lhs = ybar[i] * ydot, rhs = g1[i] * xd1[i] + g2[i] * xd2[i];
    v2_err[i] = fabs(lhs - rhs) / fmax(1.0, fmax(fabs(lhs), fabs(rhs)));
}

// chain: arithmetic only (+ - * /), the bitwise canary under --fmad=false.
__global__ void k_chain(const double* x, const double* yv, const double* ybar, double* out, double* gx, double* gy) {
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= N) return;
    ad<double> a(x[i]), b(yv[i]), o;
    o.a = ybar[i];
    chain_adj(a, b, o);
    out[i] = o.v; gx[i] = a.a; gy[i] = b.a;
}

// sf_substeps (L-Galaxies-AD): 3 in-out slots + 9 inputs per thread; seed on coldGas; the six
// uniform calibration parameters are accumulated thread-privately into per-thread slots.
__global__ void k_sf_substeps(const double* const* in, const double* ybar, double* post, double* grad) {
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= N) return;
    ad<double> c(in[0][i]), s(in[1][i]), h(in[2][i]);
    ad<double> p0(in[3][i]), p1(in[4][i]), p2(in[5][i]), u0(in[6][i]), u1(in[7][i]), u2(in[8][i]), u3(in[9][i]), u4(in[10][i]), u5(in[11][i]);
    c.a = ybar[i];
    sf_substeps_adj(c, s, h, p0, p1, p2, u0, u1, u2, u3, u4, u5);
    post[0 * N + i] = c.v; post[1 * N + i] = s.v; post[2 * N + i] = h.v;
    const double g[12] = {c.a, s.a, h.a, p0.a, p1.a, p2.a, u0.a, u1.a, u2.a, u3.a, u4.a, u5.a};
    for (int k = 0; k < 12; ++k) grad[k * N + i] = g[k];
}

// ring_fractions (L-Galaxies-AD): array output; seed on ring (i % 12).
__global__ void k_ring_fractions(const double* const* in, const double* ybar, double* frac_out, double* grad) {
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= N) return;
    ad<double> s0(in[0][i]), s1(in[1][i]), s2(in[2][i]), vm(in[3][i]), fr(in[4][i]), f[ring_count];
    f[i % ring_count].a = ybar[i];
    ring_fractions_adj(s0, s1, s2, vm, fr, f);
    for (int k = 0; k < ring_count; ++k) frac_out[k * N + i] = f[k].v;
    const double g[5] = {s0.a, s1.a, s2.a, vm.a, fr.a};
    for (int k = 0; k < 5; ++k) grad[k * N + i] = g[k];
}

// Shared-scattered leaves: N threads accumulate into K slots through aad::shared (atomicAdd).
constexpr int K = 97;
__global__ void k_shared(const double* x, const double* w, ad<double>* slot) {
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= N) return;
    ad<double> a(x[i]), z;
    z.a = w[i];
    adj(z) = aad::shared(slot[i % K]) * a + aad::shared(slot[(i + 1) % K]);
}

// Uniform-parameter reduction strategies (§8): each thread holds a private adjoint v[i] of one
// calibration parameter; the kernel wrapper reduces it into one global accumulator.
__global__ void k_reduce_atomic(const double* v, double* acc) {
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= N) return;
    atomicAdd(acc, v[i]);                                   // (a) one atomic per thread
}
__global__ void k_reduce_warp(const double* v, double* acc) {
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    double x = (i < N) ? v[i] : 0.0;
    for (int off = 16; off > 0; off >>= 1) x += __shfl_down_sync(0xffffffffu, x, off);
    if ((threadIdx.x & 31) == 0) atomicAdd(acc, x);         // (b) warp shuffle, one atomic per warp
}
__global__ void k_reduce_block(const double* v, double* acc) {
    __shared__ double warp_sum[threads / 32];
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    double x = (i < N) ? v[i] : 0.0;
    for (int off = 16; off > 0; off >>= 1) x += __shfl_down_sync(0xffffffffu, x, off);
    if ((threadIdx.x & 31) == 0) warp_sum[threadIdx.x >> 5] = x;
    __syncthreads();
    if (threadIdx.x < 32) {
        x = (threadIdx.x < threads / 32) ? warp_sum[threadIdx.x] : 0.0;
        for (int off = 16; off > 0; off >>= 1) x += __shfl_down_sync(0xffffffffu, x, off);
        if (threadIdx.x == 0) atomicAdd(acc, x);            // (c) block reduction, one atomic per block
    }
}

template <class Launch>
float time_ms(Launch&& launch, int reps) {
    cudaEvent_t t0, t1;
    cudaEventCreate(&t0); cudaEventCreate(&t1);
    launch();                                               // warm-up
    cudaEventRecord(t0);
    for (int r = 0; r < reps; ++r) launch();
    cudaEventRecord(t1);
    cudaEventSynchronize(t1);
    float ms = 0; cudaEventElapsedTime(&ms, t0, t1);
    cudaEventDestroy(t0); cudaEventDestroy(t1);
    return ms / reps;
}

}  // namespace

TEST_CASE("device: f_example and f_example_adj per thread on 1e6 points; V2 and V3 in the kernel") {
    std::mt19937_64 g(0x5e553001);
    const auto x1 = uniform(g, -2.0, 2.0), x2 = uniform(g, -2.0, 2.0), ybar = uniform(g, -1.0, 1.0);
    const auto xd1 = uniform(g, -1.0, 1.0), xd2 = uniform(g, -1.0, 1.0);
    dev<double> dx1(x1), dx2(x2), dyb(ybar), dxd1(xd1), dxd2(xd2), dy(N), dg1(N), dg2(N), dv2(N);
    dev<int> dv3(N);
    k_f_example<<<blocks, threads>>>(dx1.p, dx2.p, dyb.p, dxd1.p, dxd2.p, dy.p, dg1.p, dg2.p, dv2.p, dv3.p);
    CUDA_CHECK(cudaGetLastError());
    CUDA_CHECK(cudaDeviceSynchronize());
    const auto y = dy.download(), g1 = dg1.download(), g2 = dg2.download(), v2 = dv2.download();
    const auto v3 = dv3.download();

    std::vector<double> hy(N), hg1(N), hg2(N);
    for (int i = 0; i < N; ++i) {
        ad<double> a(x1[i]), b(x2[i]), o; o.a = ybar[i];
        f_example_adj(a, b, o);
        hy[i] = o.v; hg1[i] = a.a; hg2[i] = b.a;
    }
    // sin/cos come from CUDA device math, so bitwise agreement with glibc is not guaranteed even
    // with --fmad=false: report the mismatch count, require the 1e-14 tolerance.
    const auto cy = compare(y, hy, false), c1 = compare(g1, hg1, false), c2 = compare(g2, hg2, false);
    const auto by = compare(y, hy, true), b1 = compare(g1, hg1, true), b2 = compare(g2, hg2, true);
    MESSAGE("f_example fmad=" << doctest::String(fmad_off ? "off" : "on") << ": max rel dev y " << cy.max_rel << " g1 " << c1.max_rel << " g2 " << c2.max_rel
            << "; bitwise mismatches y " << by.mismatches << " g1 " << b1.mismatches << " g2 " << b2.mismatches << " of " << N);
    CHECK(cy.mismatches == 0);
    CHECK(c1.mismatches == 0);
    CHECK(c2.mismatches == 0);
    const double v2max = *std::max_element(v2.begin(), v2.end());
    const std::size_t v3bad = std::size_t(std::count(v3.begin(), v3.end(), 0));
    MESSAGE("device V2 max err " << v2max << "; V3 failures " << v3bad);
    CHECK(v2max <= 1e-12);
    CHECK(v3bad == 0);
}

TEST_CASE("device: chain (arithmetic only) is bitwise with --fmad=false, 1e-14 with contraction") {
    std::mt19937_64 g(0x5e553002);
    const auto x = uniform(g, -2.0, 2.0), yv = uniform(g, 0.5, 2.5), ybar = uniform(g, -1.0, 1.0);
    dev<double> dx(x), dy(yv), dyb(ybar), dout(N), dgx(N), dgy(N);
    k_chain<<<blocks, threads>>>(dx.p, dy.p, dyb.p, dout.p, dgx.p, dgy.p);
    CUDA_CHECK(cudaGetLastError());
    CUDA_CHECK(cudaDeviceSynchronize());
    const auto out = dout.download(), gx = dgx.download(), gy = dgy.download();
    std::vector<double> ho(N), hgx(N), hgy(N);
    for (int i = 0; i < N; ++i) { ad<double> a(x[i]), b(yv[i]), o; o.a = ybar[i]; chain_adj(a, b, o); ho[i] = o.v; hgx[i] = a.a; hgy[i] = b.a; }
    const auto co = compare(out, ho, fmad_off), cx = compare(gx, hgx, fmad_off), cy = compare(gy, hgy, fmad_off);
    MESSAGE("chain fmad=" << doctest::String(fmad_off ? "off (bitwise)" : "on (1e-14)") << ": mismatches out " << co.mismatches << " gx " << cx.mismatches
            << " gy " << cy.mismatches << "; max rel dev " << std::max({co.max_rel, cx.max_rel, cy.max_rel}));
    CHECK(co.mismatches == 0);
    CHECK(cx.mismatches == 0);
    CHECK(cy.mismatches == 0);
}

TEST_CASE("device: sf_substeps (L-Galaxies-AD, 3 in-out slots, 20 substeps) per thread") {
    std::mt19937_64 g(0x5e553003);
    const std::vector<std::vector<double>> in = {
        uniform(g, 1.0, 5.0), uniform(g, 1.0, 10.0), uniform(g, 5.0, 50.0),
        uniform(g, 150.0, 250.0), uniform(g, 150.0, 250.0), uniform(g, 0.005, 0.02),
        uniform(g, 0.03, 0.1), uniform(g, 0.1, 0.2), uniform(g, 3.0, 8.0), uniform(g, 80.0, 150.0), uniform(g, 2.0, 4.0), uniform(g, 1e6, 5e6)};
    const auto ybar = uniform(g, -1.0, 1.0);
    std::vector<dev<double>*> din;
    std::vector<const double*> ptrs;
    for (const auto& v : in) { din.push_back(new dev<double>(v)); ptrs.push_back(din.back()->p); }
    dev<const double*> dptrs(ptrs);
    dev<double> dyb(ybar), dpost(3 * std::size_t(N)), dgrad(12 * std::size_t(N));
    k_sf_substeps<<<blocks, threads>>>(dptrs.p, dyb.p, dpost.p, dgrad.p);
    CUDA_CHECK(cudaGetLastError());
    CUDA_CHECK(cudaDeviceSynchronize());
    const auto post = dpost.download(), grad = dgrad.download();
    std::vector<double> hpost(3 * std::size_t(N)), hgrad(12 * std::size_t(N));
    for (int i = 0; i < N; ++i) {
        ad<double> c(in[0][i]), s(in[1][i]), h(in[2][i]), p0(in[3][i]), p1(in[4][i]), p2(in[5][i]),
                   u0(in[6][i]), u1(in[7][i]), u2(in[8][i]), u3(in[9][i]), u4(in[10][i]), u5(in[11][i]);
        c.a = ybar[i];
        sf_substeps_adj(c, s, h, p0, p1, p2, u0, u1, u2, u3, u4, u5);
        hpost[0 * N + i] = c.v; hpost[1 * N + i] = s.v; hpost[2 * N + i] = h.v;
        const double gg[12] = {c.a, s.a, h.a, p0.a, p1.a, p2.a, u0.a, u1.a, u2.a, u3.a, u4.a, u5.a};
        for (int k = 0; k < 12; ++k) hgrad[k * N + i] = gg[k];
    }
    for (auto* d : din) delete d;
    const auto cp = compare(post, hpost, false), cg = compare(grad, hgrad, false);
    const auto bp = compare(post, hpost, true), bg = compare(grad, hgrad, true);
    MESSAGE("sf_substeps fmad=" << doctest::String(fmad_off ? "off" : "on") << ": max rel dev post " << cp.max_rel << " grad " << cg.max_rel
            << "; bitwise mismatches post " << bp.mismatches << "/" << 3 * N << " grad " << bg.mismatches << "/" << 12 * N);
    CHECK(cp.mismatches == 0);
    CHECK(cg.mismatches == 0);
}

TEST_CASE("device: ring_fractions (L-Galaxies-AD, composite call, array output) per thread") {
    std::mt19937_64 g(0x5e553004);
    const std::vector<std::vector<double>> in = {uniform(g, 0.3, 1.5), uniform(g, 0.3, 1.5), uniform(g, 0.3, 1.5), uniform(g, 100.0, 300.0), uniform(g, 0.1, 1.0)};
    const auto ybar = uniform(g, -1.0, 1.0);
    std::vector<dev<double>*> din;
    std::vector<const double*> ptrs;
    for (const auto& v : in) { din.push_back(new dev<double>(v)); ptrs.push_back(din.back()->p); }
    dev<const double*> dptrs(ptrs);
    dev<double> dyb(ybar), dfrac(ring_count * std::size_t(N)), dgrad(5 * std::size_t(N));
    k_ring_fractions<<<blocks, threads>>>(dptrs.p, dyb.p, dfrac.p, dgrad.p);
    CUDA_CHECK(cudaGetLastError());
    CUDA_CHECK(cudaDeviceSynchronize());
    const auto frac = dfrac.download(), grad = dgrad.download();
    std::vector<double> hfrac(ring_count * std::size_t(N)), hgrad(5 * std::size_t(N));
    for (int i = 0; i < N; ++i) {
        ad<double> s0(in[0][i]), s1(in[1][i]), s2(in[2][i]), vm(in[3][i]), fr(in[4][i]), f[ring_count];
        f[i % ring_count].a = ybar[i];
        ring_fractions_adj(s0, s1, s2, vm, fr, f);
        for (int k = 0; k < ring_count; ++k) hfrac[k * N + i] = f[k].v;
        const double gg[5] = {s0.a, s1.a, s2.a, vm.a, fr.a};
        for (int k = 0; k < 5; ++k) hgrad[k * N + i] = gg[k];
    }
    for (auto* d : din) delete d;
    const auto cf = compare(frac, hfrac, false), cg = compare(grad, hgrad, false);
    const auto bf = compare(frac, hfrac, true), bg = compare(grad, hgrad, true);
    MESSAGE("ring_fractions fmad=" << doctest::String(fmad_off ? "off" : "on") << ": max rel dev frac " << cf.max_rel << " grad " << cg.max_rel
            << "; bitwise mismatches frac " << bf.mismatches << "/" << ring_count * N << " grad " << bg.mismatches << "/" << 5 * N);
    CHECK(cf.mismatches == 0);
    CHECK(cg.mismatches == 0);
}

TEST_CASE("device: shared-scattered leaves accumulate through aad::shared (atomicAdd)") {
    std::mt19937_64 g(0x5e553005);
    const auto x = uniform(g, -2.0, 2.0), w = uniform(g, -1.0, 1.0);
    std::vector<ad<double>> slots(K);
    for (int k = 0; k < K; ++k) slots[k] = ad<double>(0.5 + 0.01 * k);
    dev<double> dx(x), dw(w);
    dev<ad<double>> dslot(slots);
    k_shared<<<blocks, threads>>>(dx.p, dw.p, dslot.p);
    CUDA_CHECK(cudaGetLastError());
    CUDA_CHECK(cudaDeviceSynchronize());
    const auto out = dslot.download();
    std::vector<double> hsum(K, 0.0);
    for (int i = 0; i < N; ++i) { hsum[i % K] += x[i] * w[i]; hsum[(i + 1) % K] += w[i]; }   // host serial, in order
    const double contributors = 2.0 * N / K;
    double max_err = 0.0, max_tol = 0.0;
    for (int k = 0; k < K; ++k) {
        const double err = std::fabs(out[k].a - hsum[k]);
        const double tol = tol_shared * std::max(1.0, std::fabs(hsum[k])) * std::sqrt(contributors);
        max_err = std::max(max_err, err); max_tol = std::max(max_tol, tol);
        CHECK(err <= tol);
        CHECK(out[k].v == slots[k].v);   // values untouched by the reverse statement
    }
    MESSAGE("shared leaves: " << K << " slots, ~" << int(contributors) << " contributors each; max abs err " << max_err << " (tol up to " << max_tol << ")");
}

TEST_CASE("device: uniform-parameter reduction strategies (§8 measurement)") {
    std::mt19937_64 g(0x5e553006);
    const auto v = uniform(g, -1.0, 1.0);
    double hsum = 0.0;
    for (double t : v) hsum += t;
    dev<double> dv(v), acc(1);
    struct strategy { const char* name; void (*kernel)(const double*, double*); int grid; };
    const strategy strategies[] = {{"atomic per thread", k_reduce_atomic, blocks}, {"warp shuffle + atomic per warp", k_reduce_warp, blocks},
                                   {"block reduce + atomic per block", k_reduce_block, blocks}};
    for (const auto& s : strategies) {
        acc.zero();
        s.kernel<<<s.grid, threads>>>(dv.p, acc.p);
        CUDA_CHECK(cudaGetLastError());
        CUDA_CHECK(cudaDeviceSynchronize());
        const double sum = acc.download()[0];
        const double tol = tol_shared * std::max(1.0, std::fabs(hsum)) * std::sqrt(double(N));
        const float ms = time_ms([&] { acc.zero(); s.kernel<<<s.grid, threads>>>(dv.p, acc.p); }, 20);
        MESSAGE(doctest::String(s.name) << ": sum " << sum << " host " << hsum << " err " << std::fabs(sum - hsum) << " (tol " << tol << "); "
                       << ms * 1e6 / N << " ns/point (" << ms << " ms per 1e6)");
        CHECK(std::fabs(sum - hsum) <= tol);
    }
}
