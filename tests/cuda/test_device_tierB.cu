// tests/cuda/test_device_tierB.cu — DESIGN.md §9 V4 for the installed Tier B adjoints (study Session B2):
// every function runs forward and adjoint per thread, one point per thread, with V2 (dot-product against
// dual<double> in the kernel) and V3 (seed consumed, value, pure inputs doubled / in-out slots replaced
// after a reseed) evaluated on device, and the adjoint values and gradients compared with the host
// serial run of the same code:
//   AAD_CUDA_FMAD=0 (--fmad=false): arithmetic-only functions bitwise; functions calling device math
//                   (sqrt, exp, atan2, hypot) within 1e-14·max(1,|x|), the bitwise mismatch count reported;
//   AAD_CUDA_FMAD=1 (default contraction): within 1e-14·c·max(1,|x|), c = max(1, 10·d/1e-14) with d the
//                   device-vs-host deviation of the dual<double> tangent (condition-aware, DESIGN.md §9).
// Each point's ad<double> slots live in global memory, one block of slots per thread, so an adjoint
// that accumulates through aad::shared (roe_flux classifies qL, qR as shared-scattered) runs its
// atomicAdd on valid, uncontended addresses. One executable, ctest name cuda_test_device_tierB.
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "src/forward/tierB/roe_flux.hpp"
#include "src/adjoint/roe_flux_adj.hpp"
#include "src/forward/tierB/burgers_steps.hpp"
#include "src/adjoint/burgers_steps_adj.hpp"
#include "src/forward/tierB/lorenz_rk4.hpp"
#include "src/adjoint/lorenz_rk4_adj.hpp"
#include "src/forward/tierB/stencil_inplace.hpp"
#include "src/adjoint/stencil_inplace_adj.hpp"
#include "src/forward/tierB/libor_pathwise.hpp"
#include "src/adjoint/libor_pathwise_adj.hpp"
#include "src/forward/tierB/piecewise_mix.hpp"
#include "src/adjoint/piecewise_mix_adj.hpp"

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

// ---- one description per function -------------------------------------------------------------
// NI inputs (pre-states of in-out slots included), NO outputs, NS ad<double> slots per point.
//   domain(i, lo, hi)      sampling range per input
//   is_io(i)               in-out slot: its adjoint is replaced, not accumulated (V3)
//   is_const(i)            R7 constant passed as data (no adjoint, zero tangent in V2)
//   fwd<S>(x, y)           the forward on S (double, dual<double>)
//   adj(s, x, ybar, y)     set the slots' values from x (restoring pre-states), seed the outputs, call the
//                          adjoint on the slots, write the outputs' values to y; input adjoints stay in s[i].a
struct roe {
    static constexpr const char* name = "roe_flux";
    static constexpr int NI = 6, NO = 3, NS = 9, points = 1 << 18;
    static constexpr bool math = true;
    static void domain(int i, double& lo, double& hi) { if (i % 3 == 1) { lo = -1.5; hi = 1.5; } else { lo = 0.2; hi = 2.0; } }
    AAD_HD static bool is_io(int) { return false; }
    AAD_HD static bool is_const(int) { return false; }
    template <class S>
    AAD_HD static void fwd(const S* x, S* y) {
        const S qL[3] = {x[0], x[1], x[2]}, qR[3] = {x[3], x[4], x[5]};
        S F[3];
        roe_flux(qL, qR, F);
        y[0] = F[0]; y[1] = F[1]; y[2] = F[2];
    }
    AAD_HD static void adj(ad<double>* s, const double* x, const double* ybar, double* y) {
        for (int i = 0; i < NI; ++i) s[i].v = x[i];
        for (int k = 0; k < NO; ++k) s[NI + k].a = ybar[k];
        roe_flux_adj(*reinterpret_cast<ad<double>(*)[3]>(s), *reinterpret_cast<ad<double>(*)[3]>(s + 3),
                     *reinterpret_cast<ad<double>(*)[3]>(s + 6));
        for (int k = 0; k < NO; ++k) y[k] = s[NI + k].v;
    }
};

struct burgers {
    static constexpr const char* name = "burgers_steps<16,16>";
    static constexpr int M = 16, NI = M, NO = 1, NS = M + 1, points = 1 << 18;
    static constexpr bool math = false;
    static void domain(int, double& lo, double& hi) { lo = -1.0; hi = 1.0; }
    AAD_HD static bool is_io(int) { return false; }
    AAD_HD static bool is_const(int) { return false; }
    template <class S>
    AAD_HD static void fwd(const S* x, S* y) { S u[M]; for (int i = 0; i < M; ++i) u[i] = x[i]; y[0] = burgers_steps<16>(u); }
    AAD_HD static void adj(ad<double>* s, const double* x, const double* ybar, double* y) {
        for (int i = 0; i < NI; ++i) s[i].v = x[i];
        s[NI].a = ybar[0];
        burgers_steps_adj<16>(*reinterpret_cast<ad<double>(*)[M]>(s), s[NI]);
        y[0] = s[NI].v;
    }
};

struct lorenz {
    static constexpr const char* name = "lorenz_rk4<32>";
    static constexpr int NI = 6, NO = 1, NS = 7, points = 1 << 18;
    static constexpr bool math = false;
    static void domain(int i, double& lo, double& hi) {
        const double l[6] = {-15, -15, 5, 8, 20, 2}, h[6] = {15, 15, 40, 12, 35, 3.5};
        lo = l[i]; hi = h[i];
    }
    AAD_HD static bool is_io(int) { return false; }
    AAD_HD static bool is_const(int) { return false; }
    template <class S>
    AAD_HD static void fwd(const S* x, S* y) { y[0] = lorenz_rk4<32>(x[0], x[1], x[2], x[3], x[4], x[5]); }
    AAD_HD static void adj(ad<double>* s, const double* x, const double* ybar, double* y) {
        for (int i = 0; i < NI; ++i) s[i].v = x[i];
        s[NI].a = ybar[0];
        lorenz_rk4_adj<32>(s[0], s[1], s[2], s[3], s[4], s[5], s[6]);
        y[0] = s[NI].v;
    }
};

struct stencil {
    static constexpr const char* name = "stencil_inplace<4,4>";
    static constexpr int n = 4, NI = 2 * n * n + 4 * n, NO = n * n, NS = NI, points = 1 << 18;
    static constexpr bool math = false;
    static void domain(int i, double& lo, double& hi) { if (i < n * n + 4 * n) { lo = -1.0; hi = 1.0; } else { lo = -10.0; hi = 10.0; } }
    AAD_HD static bool is_io(int i) { return i < n * n; }
    AAD_HD static bool is_const(int) { return false; }
    template <class S>
    AAD_HD static void fwd(const S* x, S* y) {
        S u[n * n], f[n * n], w[n], e[n], so[n], no[n];
        for (int k = 0; k < n * n; ++k) { u[k] = x[k]; f[k] = x[n * n + 4 * n + k]; }
        for (int i = 0; i < n; ++i) { w[i] = x[n * n + i]; e[i] = x[n * n + n + i]; so[i] = x[n * n + 2 * n + i]; no[i] = x[n * n + 3 * n + i]; }
        stencil_inplace<4>(u, w, e, so, no, f);
        for (int k = 0; k < n * n; ++k) y[k] = u[k];
    }
    // the outputs are the in-out slots themselves: seed them, read the post-state back
    AAD_HD static void adj(ad<double>* s, const double* x, const double* ybar, double* y) {
        for (int i = 0; i < NI; ++i) s[i].v = x[i];
        for (int k = 0; k < n * n; ++k) s[k].a = ybar[k];
        ad<double>* b = s + n * n;
        stencil_inplace_adj<4>(*reinterpret_cast<ad<double>(*)[n * n]>(s), *reinterpret_cast<ad<double>(*)[n]>(b),
                               *reinterpret_cast<ad<double>(*)[n]>(b + n), *reinterpret_cast<ad<double>(*)[n]>(b + 2 * n),
                               *reinterpret_cast<ad<double>(*)[n]>(b + 3 * n), *reinterpret_cast<ad<double>(*)[n * n]>(b + 4 * n));
        for (int k = 0; k < n * n; ++k) y[k] = s[k].v;
    }
};

struct libor {
    static constexpr const char* name = "libor_pathwise<4>";
    static constexpr int Nmat = 4, N = Nmat + 40, NI = 2 * N - 1 + Nmat, NO = 1, NS = 2 * N, points = 1 << 16;
    static constexpr bool math = true;
    static void domain(int i, double& lo, double& hi) {
        if (i < N) { lo = 0.02; hi = 0.08; } else if (i < 2 * N - 1) { lo = 0.1; hi = 0.3; } else { lo = -2.0; hi = 2.0; }
    }
    AAD_HD static bool is_io(int) { return false; }
    AAD_HD static bool is_const(int i) { return i >= 2 * N - 1; }   // the path's normals Z
    template <class S>
    AAD_HD static void fwd(const S* x, S* y) {
        S L0[N], lam[N - 1], Z[Nmat];
        for (int i = 0; i < N; ++i) L0[i] = x[i];
        for (int i = 0; i < N - 1; ++i) lam[i] = x[N + i];
        for (int k = 0; k < Nmat; ++k) Z[k] = x[2 * N - 1 + k];
        y[0] = libor_pathwise<Nmat>(L0, lam, Z);
    }
    AAD_HD static void adj(ad<double>* s, const double* x, const double* ybar, double* y) {
        for (int i = 0; i < 2 * N - 1; ++i) s[i].v = x[i];
        double Z[Nmat];
        for (int k = 0; k < Nmat; ++k) Z[k] = x[2 * N - 1 + k];
        s[2 * N - 1].a = ybar[0];
        libor_pathwise_adj(*reinterpret_cast<ad<double>(*)[N]>(s), *reinterpret_cast<ad<double>(*)[N - 1]>(s + N), Z, s[2 * N - 1]);
        y[0] = s[2 * N - 1].v;
    }
};

struct piecewise {
    static constexpr const char* name = "piecewise_mix";
    static constexpr int NI = 3, NO = 1, NS = 4, points = 1 << 18;
    static constexpr bool math = true;
    static void domain(int, double& lo, double& hi) { lo = -2.0; hi = 2.0; }
    AAD_HD static bool is_io(int) { return false; }
    AAD_HD static bool is_const(int) { return false; }
    template <class S>
    AAD_HD static void fwd(const S* x, S* y) { y[0] = piecewise_mix(x[0], x[1], x[2]); }
    AAD_HD static void adj(ad<double>* s, const double* x, const double* ybar, double* y) {
        for (int i = 0; i < NI; ++i) s[i].v = x[i];
        s[NI].a = ybar[0];
        piecewise_mix_adj(s[0], s[1], s[2], s[3]);
        y[0] = s[NI].v;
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

TEST_CASE("device V4: roe_flux (shared-scattered qL, qR through aad::shared)") { check_v4<roe>(0x7b001); }
TEST_CASE("device V4: burgers_steps<16,16>") { check_v4<burgers>(0x7b002); }
TEST_CASE("device V4: lorenz_rk4<32>") { check_v4<lorenz>(0x7b003); }
TEST_CASE("device V4: stencil_inplace<4,4> (in-out array)") { check_v4<stencil>(0x7b004); }
TEST_CASE("device V4: libor_pathwise<4>") { check_v4<libor>(0x7b005); }
TEST_CASE("device V4: piecewise_mix") { check_v4<piecewise>(0x7b006); }
