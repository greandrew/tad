// tests/cuda/test_device_loops.cu — V4 for the bounded-loop form (DESIGN.md R5): lambert_w<32>, a
// Newton iteration whose number of steps is decided at run time under a compile-time cap, run once
// per thread on device and compared with the host serial run. Same kernel and criteria as
// test_device_tierB.cu (DESIGN.md §9, condition-aware under FMA contraction).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "src/forward/lambert_w.hpp"
#include "src/adjoint/lambert_w_adj.hpp"

#include <cuda_runtime.h>
#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <random>
#include <vector>

using aad::ad;
using aad::dual;

namespace {

constexpr int threads = 128;
constexpr double tol_device = 1e-14;   // §9 V4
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
    explicit dev(std::size_t count) : n(count) { cudaMalloc(&p, n * sizeof(T)); cudaMemset(p, 0, n * sizeof(T)); }
    explicit dev(const std::vector<T>& h) : dev(h.size()) { cudaMemcpy(p, h.data(), n * sizeof(T), cudaMemcpyHostToDevice); }
    ~dev() { cudaFree(p); }
    dev(const dev&) = delete;
    dev& operator=(const dev&) = delete;
    std::vector<T> download() const { std::vector<T> h(n); cudaMemcpy(h.data(), p, n * sizeof(T), cudaMemcpyDeviceToHost); return h; }
};

// ---- one description per function (fields as in test_device_tierB.cu) ------------------------
struct lambert {
    static constexpr const char* name = "lambert_w<32>";
    static constexpr int NI = 1, NO = 1, NS = 2, points = 1 << 18;
    static constexpr bool math = true;
    static void domain(int, double& lo, double& hi) { lo = 0.0; hi = 20.0; }
    AAD_HD static bool is_io(int) { return false; }
    AAD_HD static bool is_const(int) { return false; }
    template <class S>
    AAD_HD static void fwd(const S* x, S* y) { y[0] = lambert_w<32>(x[0]); }
    AAD_HD static void adj(ad<double>* s, const double* x, const double* ybar, double* y) {
        s[0].v = x[0];
        s[1].a = ybar[0];
        lambert_w_adj<32>(s[0], s[1]);
        y[0] = s[1].v;
    }
};

// adjoint of input i after a call: the slot's .a (constants have none)
template <class Fn>
AAD_HD double grad_of(const ad<double>* s, int i) { return Fn::is_const(i) ? 0.0 : s[i].a; }

// ---- the per-thread V4 kernel -----------------------------------------------------------------
template <class Fn>
__global__ void k_v4(const double* x, const double* ybar, const double* xdot, ad<double>* slots,
                     double* g, double* y, double* v2, double* v3err, int* v3, double* ydot, int n) {
    const int p = blockIdx.x * blockDim.x + threadIdx.x;
    if (p >= n) return;
    constexpr int NI = Fn::NI, NO = Fn::NO;
    const double* xp = x + std::size_t(p) * NI;
    const double* yb = ybar + std::size_t(p) * NO;
    ad<double>* s = slots + std::size_t(p) * Fn::NS;
    for (int i = 0; i < Fn::NS; ++i) s[i] = ad<double>(0.0);
    double yv[NO];
    Fn::adj(s, xp, yb, yv);
    for (int k = 0; k < NO; ++k) y[std::size_t(p) * NO + k] = yv[k];
    for (int i = 0; i < NI; ++i) g[std::size_t(p) * NI + i] = grad_of<Fn>(s, i);
    // V3: value matches the forward on double; pure inputs keep their value (exact); reseed and call again:
    // pure-input adjoints doubled, in-out adjoints replaced. The relative errors go to the host, which
    // applies the bound (condition-aware under contraction, DESIGN.md §9).
    double yf[NO], err = 0;
    bool exact = true;
    Fn::template fwd<double>(xp, yf);
    for (int k = 0; k < NO; ++k) err = fmax(err, fabs(yv[k] - yf[k]) / fmax(1.0, fabs(yf[k])));
    for (int i = 0; i < NI; ++i) if (!Fn::is_io(i) && !Fn::is_const(i)) exact = exact && s[i].v == xp[i];
    Fn::adj(s, xp, yb, yv);
    for (int i = 0; i < NI; ++i) {
        if (Fn::is_const(i)) continue;
        const double g1 = g[std::size_t(p) * NI + i], g2 = s[i].a;
        err = fmax(err, (Fn::is_io(i) ? fabs(g2 - g1) : fabs(g2 - 2.0 * g1)) / fmax(1.0, fabs(g1)));
    }
    v3err[p] = err;
    v3[p] = exact ? 1 : 0;
    // V2 in the kernel: <ybar, ydot> from dual<double> against <xbar, xdot> from the first call
    dual<double> xd[NI], yd[NO];
    for (int i = 0; i < NI; ++i) xd[i] = dual<double>(xp[i], Fn::is_const(i) ? 0.0 : xdot[std::size_t(p) * NI + i]);
    Fn::template fwd<dual<double>>(xd, yd);
    double lhs = 0, rhs = 0;
    for (int k = 0; k < NO; ++k) { lhs += yb[k] * yd[k].d; ydot[std::size_t(p) * NO + k] = yd[k].d; }
    for (int i = 0; i < NI; ++i) rhs += g[std::size_t(p) * NI + i] * (Fn::is_const(i) ? 0.0 : xdot[std::size_t(p) * NI + i]);
    v2[p] = fabs(lhs - rhs) / fmax(1.0, fmax(fabs(lhs), fabs(rhs)));
}

template <class Fn>
void check_v4(std::uint64_t seed) {
    constexpr int NI = Fn::NI, NO = Fn::NO;
    const int n = Fn::points;
    std::mt19937_64 gen(seed);
    std::vector<double> x(std::size_t(n) * NI), ybar(std::size_t(n) * NO), xdot(std::size_t(n) * NI);
    for (int p = 0; p < n; ++p)
        for (int i = 0; i < NI; ++i) {
            double lo, hi;
            Fn::domain(i, lo, hi);
            x[std::size_t(p) * NI + i] = std::uniform_real_distribution<double>(lo, hi)(gen);
            xdot[std::size_t(p) * NI + i] = std::uniform_real_distribution<double>(-1.0, 1.0)(gen);
        }
    for (auto& v : ybar) v = std::uniform_real_distribution<double>(-1.0, 1.0)(gen);
    dev<double> dx(x), dyb(ybar), dxd(xdot), dg(std::size_t(n) * NI), dy(std::size_t(n) * NO), dv2(n), dv3e(n), dyd(std::size_t(n) * NO);
    dev<ad<double>> ds(std::size_t(n) * Fn::NS);
    dev<int> dv3(n);
    k_v4<Fn><<<(n + threads - 1) / threads, threads>>>(dx.p, dyb.p, dxd.p, ds.p, dg.p, dy.p, dv2.p, dv3e.p, dv3.p, dyd.p, n);
    CUDA_CHECK(cudaGetLastError());
    CUDA_CHECK(cudaDeviceSynchronize());
    const auto g = dg.download(), y = dy.download(), v2 = dv2.download();
    const auto v3 = dv3.download();
    const auto ydot = dyd.download();
    const auto v3e = dv3e.download();
    // the function's own sensitivity: device vs host deviation of the forward-mode tangent on the same points
    double tan_dev = 0;
    for (int p = 0; p < n; ++p) {
        dual<double> xd[NI], yd[NO];
        for (int i = 0; i < NI; ++i) xd[i] = dual<double>(x[std::size_t(p) * NI + i], Fn::is_const(i) ? 0.0 : xdot[std::size_t(p) * NI + i]);
        Fn::template fwd<dual<double>>(xd, yd);
        for (int k = 0; k < NO; ++k) {
            const double d = ydot[std::size_t(p) * NO + k];
            tan_dev = std::max(tan_dev, std::fabs(d - yd[k].d) / std::max(1.0, std::fabs(yd[k].d)));
        }
    }
    // host serial run of the same code
    std::vector<double> hg(std::size_t(n) * NI), hy(std::size_t(n) * NO);
    std::vector<ad<double>> hs(Fn::NS);
    for (int p = 0; p < n; ++p) {
        for (auto& s : hs) s = ad<double>(0.0);
        Fn::adj(hs.data(), &x[std::size_t(p) * NI], &ybar[std::size_t(p) * NO], &hy[std::size_t(p) * NO]);
        for (int i = 0; i < NI; ++i) hg[std::size_t(p) * NI + i] = grad_of<Fn>(hs.data(), i);
    }
    // condition factor (DESIGN.md §9): c = max(1, 10·d/1e-14) under contraction, d the tangent's deviation
    const double c = fmad_off ? 1.0 : std::max(1.0, 10.0 * tan_dev / tol_device);
    auto cmp = [&](const std::vector<double>& d, const std::vector<double>& h, std::size_t& tol_bad, std::size_t& bit_bad, double& max_rel) {
        for (std::size_t i = 0; i < d.size(); ++i) {
            const double rel = std::fabs(d[i] - h[i]) / std::max(1.0, std::fabs(h[i]));
            max_rel = std::max(max_rel, rel);
            tol_bad += rel > tol_device * c;
            bit_bad += std::bit_cast<std::uint64_t>(d[i]) != std::bit_cast<std::uint64_t>(h[i]);
        }
    };
    std::size_t tb = 0, bb = 0;
    double mr = 0;
    cmp(g, hg, tb, bb, mr);
    cmp(y, hy, tb, bb, mr);
    const double v2max = *std::max_element(v2.begin(), v2.end());
    const double v3max = *std::max_element(v3e.begin(), v3e.end());
    const std::size_t v3bad = std::count(v3.begin(), v3.end(), 0);
    MESSAGE(doctest::String(Fn::name) << " fmad=" << doctest::String(fmad_off ? "off" : "on") << ", " << n << " points: tangent dev " << tan_dev
            << " -> c = " << c << "; max rel dev vs host " << mr << " (bound " << tol_device * c << "), bitwise mismatches " << bb << "/"
            << g.size() + y.size() << "; V2 max residual " << v2max << " (bound " << 1e-12 * c << "); V3 max err " << v3max
            << " (bound " << tol_device * c << "), inputs changed at " << v3bad << " points");
    if (fmad_off && !Fn::math) CHECK(bb == 0);   // arithmetic only: bitwise without contraction
    CHECK(tb == 0);
    CHECK(v2max <= 1e-12 * c);
    CHECK(v3max <= tol_device * c);
    CHECK(v3bad == 0);
}

}  // namespace

TEST_CASE("device V4: lambert_w<32> (bounded loop, run-time trip count)") { check_v4<lambert>(0x7c001); }
