// tests/cuda/test_device_tierC.cu — DESIGN.md §9 V4 for the installed host-and-device (AAD_HD) MAGRATHEA
// adjoints: debye3, rkf45_hnew, mode8_loglik, eos_press, eos_dP (wrt ρ and T), eos_density, eos_dTdm,
// hydro_rhs, rkf45_step. The host-only functions (evolve_step, integrate_layer, shot_residual) have no V4.
// Every function runs forward and adjoint per thread, one point per thread, with V2 (dot product against
// dual<double>, condition-aware as on host: bound max(1e-12, 10·d)·scale, d the tangent's own rounding from
// three random splits) and V3 (seeds consumed, value against the forward on double, pure inputs unchanged,
// adjoints doubled after a reseed) evaluated on device, and the adjoint values and gradients compared with
// the host serial run of the same code. Every one of these functions calls §7 math, so none is held bitwise;
// the bound is condition-aware (DESIGN.md §9, amendment of 2026-09-29): max(1e-14, 10·d)·c, with d the largest
// host V2 split defect over the test's points (the function's own same-path rounding, as V2 measures it):
//   AAD_CUDA_FMAD=0 (--fmad=false): c = 1 (the gate);
//   AAD_CUDA_FMAD=1 (default contraction): c = max(1, 10·d/1e-14), d the device-vs-host deviation of the
//                   dual<double> tangent (reported; the in-kernel V2/V3 bounds also × c).
// nvcc 13.0: at NVVM -O2/-O3 (the default) some of these kernels fault (illegal address in expression-node leaf
// access) when a leaf lives in global memory; -G, -Xcicc -O0/-O1 run them (host builds of the same code are clean
// under ASan, UBSan and valgrind). The CMake target builds this file with -G (tests/CMakeLists.txt).
// Units: MAGRATHEA works in cgs (m ~ 1e27 g, r ~ 1e8 cm, P ~ 1e10–1e13 µbar, dT/dm ~ 1e-20 K/g), where
// max(1, |x|) says nothing about a derivative of size 1e-25. Every slot is therefore compared in a fixed unit
// of its quantity (sc(i): m in 1e27 g, P in 1e10 µbar, T in 1e3 K, ...): inputs and tangents are multiplied by
// the unit on the way in, outputs divided on the way out, output seeds divided and input adjoints multiplied
// (the chain rule of a diagonal linear map); the adjoints themselves run on MAGRATHEA's units.
// All arguments are thread-private (no aad::shared, no atomics): each point's ad<double> slots live in
// global memory, one block per thread, so nothing is reduced across threads. Integer arguments (phase, wrt,
// dir) vary per point. One executable, ctest name cuda_test_device_tierC.
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "src/forward/tierC/debye3.hpp"
#include "src/adjoint/debye3_adj.hpp"
#include "src/forward/tierC/rkf45_hnew.hpp"
#include "src/adjoint/rkf45_hnew_adj.hpp"
#include "src/forward/tierC/mode8_loglik.hpp"
#include "src/adjoint/mode8_loglik_adj.hpp"
#include "src/forward/tierC/eos_press.hpp"
#include "src/adjoint/eos_press_adj.hpp"
#include "src/forward/tierC/eos_dP.hpp"
#include "src/adjoint/eos_dP_adj.hpp"
#include "src/forward/tierC/eos_density.hpp"
#include "src/adjoint/eos_density_adj.hpp"
#include "src/forward/tierC/eos_dTdm.hpp"
#include "src/adjoint/eos_dTdm_adj.hpp"
#include "src/forward/tierC/hydro_rhs.hpp"
#include "src/adjoint/hydro_rhs_adj.hpp"
#include "src/forward/tierC/rkf45_step.hpp"
#include "src/adjoint/rkf45_step_adj.hpp"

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
constexpr int points = 1 << 14;
constexpr int splits = 3;              // V2's random splits, as on host
constexpr double tol_device = 1e-14;   // §9 V4, functions calling §7 math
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

double uni(std::mt19937_64& g, double lo, double hi) { return std::uniform_real_distribution<double>(lo, hi)(g); }

// reference densities m_mol / V0 of the seven phases, g/cm^3
double rho_ref(int p) {
    const double r[7] = {8.43, 7.018, 3.222, 3.470, 3.562, 3.983, 4.059};
    return r[p];
}
// a thermodynamic state of phase p: density, temperature, pressure in microbar
void state(std::mt19937_64& g, int p, double& rho, double& T, double& P) {
    rho = rho_ref(p) * uni(g, 1.0, 2.0);
    T = uni(g, 300, 3000);
    P = eos_press(rho, T, p) * 1e10;
}
// the ice phases 7-11 (Ih, Dummy, VI, VII, X): a pressure in the phase's range, a hydrosphere temperature (VI and
// VII on both sides of their 300 K reference), the density from eos_density
void state_ice(std::mt19937_64& g, int p, double& rho, double& T, double& P) {
    const double Plo[5] = {1e5, 2.1e9, 6.4e9, 2.1e10, 3.1e11}, Phi[5] = {2e9, 6.3e9, 2.2e10, 3e11, 8e11};
    const double Tlo[5] = {150, 150, 220, 230, 300}, Thi[5] = {270, 270, 350, 450, 500};
    P = uni(g, Plo[p - 7], Phi[p - 7]);
    T = uni(g, Tlo[p - 7], Thi[p - 7]);
    rho = eos_density(P, T, -1.0, p);
}
// point i's phase and state: the seven core and mantle phases, or (ICE) the five ice phases
template <bool ICE>
int phase_of(int i) { return ICE ? 7 + i % 5 : i % 7; }
template <bool ICE>
int cycle_of(int i) { return ICE ? i / 5 : i / 7; }
template <bool ICE>
void state_t(std::mt19937_64& g, int p, double& rho, double& T, double& P) {
    if (ICE) state_ice(g, p, rho, T, P);
    else state(g, p, rho, T, P);
}

template <int N>
AAD_HD ad<double> (&arr(ad<double>* s))[N] { return *reinterpret_cast<ad<double>(*)[N]>(s); }

// ---- one description per function -------------------------------------------------------------
// NI inputs (slots 0..NI-1), NO outputs (slots NI..NI+NO-1), NK integer arguments per point.
//   input(g, i, x, k)   physical inputs and integer arguments of point i (host)
//   sc(j)               unit of slot j (inputs, then outputs)
//   is_const(i)         R7 constant passed as data: no adjoint, zero tangent in V2
//   fwd<S>(x, k, y)     the forward on S (double, dual<double>), physical units
//   adj(s, k)           the adjoint on the slots (values and output seeds set by the caller)
struct f_debye3 {
    static constexpr const char* name = "debye3";
    static constexpr int NI = 1, NO = 1, NK = 1;
    static void input(std::mt19937_64& g, int, double* x, int*) { x[0] = std::exp(uni(g, -18, 7)); }   // all five regions
    AAD_HD static double sc(int) { return 1.0; }
    AAD_HD static bool is_const(int) { return false; }
    template <class S> AAD_HD static void fwd(const S* x, const int*, S* y) { y[0] = debye3(x[0]); }
    AAD_HD static void adj(ad<double>* s, const int*) { debye3_adj(s[0], s[1]); }
};
struct f_hnew {
    static constexpr const char* name = "rkf45_hnew";
    static constexpr int NI = 8, NO = 1, NK = 1;   // h, y[3], err[3], eps_rel (R7 constant) | h_new
    static void input(std::mt19937_64& g, int, double* x, int*) {
        x[0] = uni(g, 1e20, 1e25);
        x[1] = uni(g, 1e8, 6e8);
        x[2] = uni(g, 1e10, 4e12);
        x[3] = uni(g, 300, 3000);
        x[7] = 1e-12;
        const double f = std::exp(uni(g, -8, 4));
        for (int j = 0; j < 3; j++) x[4 + j] = f * uni(g, -1, 1) * (x[7] * x[1 + j] + 1e-15);
    }
    AAD_HD static double sc(int j) { const double u[9] = {1e24, 1e8, 1e10, 1e3, 1e-4, 1e-2, 1e-9, 1, 1e24}; return u[j]; }
    AAD_HD static bool is_const(int i) { return i == 7; }
    template <class S> AAD_HD static void fwd(const S* x, const int*, S* y) {
        const S s[3] = {x[1], x[2], x[3]}, e[3] = {x[4], x[5], x[6]};
        y[0] = rkf45_hnew(x[0], s, e, x[7]);
    }
    AAD_HD static void adj(ad<double>* s, const int*) { rkf45_hnew_adj(s[0], arr<3>(s + 1), arr<3>(s + 4), s[7].v, s[8]); }
};
struct f_loglik {
    static constexpr const char* name = "mode8_loglik";
    static constexpr int NI = 2, NO = 1, NK = 1;   // M, R (observations: TRAPPIST-1 f, R7 constants)
    static void input(std::mt19937_64& g, int, double* x, int*) { x[0] = uni(g, 0.8, 1.3); x[1] = uni(g, 0.9, 1.2); }
    AAD_HD static double sc(int) { return 1.0; }
    AAD_HD static bool is_const(int) { return false; }
    template <class S> AAD_HD static void fwd(const S* x, const int*, S* y) { y[0] = mode8_loglik(x[0], x[1], S(1.039), S(0.031), S(1.045), S(0.013)); }
    AAD_HD static void adj(ad<double>* s, const int*) { mode8_loglik_adj(s[0], s[1], 1.039, 0.031, 1.045, 0.013, s[2]); }
};
template <bool ICE = false>
struct f_press {
    static constexpr const char* name = ICE ? "eos_press (ice)" : "eos_press";
    static constexpr int NI = 2, NO = 1, NK = 1;   // rho, T | P (GPa); k: phase
    static void input(std::mt19937_64& g, int i, double* x, int* k) { double P; k[0] = phase_of<ICE>(i); state_t<ICE>(g, k[0], x[0], x[1], P); }
    AAD_HD static double sc(int j) { const double u[3] = {1, 1e3, 1}; return u[j]; }
    AAD_HD static bool is_const(int) { return false; }
    template <class S> AAD_HD static void fwd(const S* x, const int* k, S* y) { y[0] = eos_press(x[0], x[1], k[0]); }
    AAD_HD static void adj(ad<double>* s, const int* k) { eos_press_adj(s[0], s[1], k[0], s[2]); }
};
template <int WRT, bool ICE = false>
struct f_dP {
    static constexpr const char* name = WRT == 0 ? (ICE ? "eos_dP (wrt rho, ice)" : "eos_dP (wrt rho)") : (ICE ? "eos_dP (wrt T, ice)" : "eos_dP (wrt T)");
    static constexpr int NI = 2, NO = 1, NK = 1;   // rho, T | dP/drho or dP/dT; k: phase
    static void input(std::mt19937_64& g, int i, double* x, int* k) { double P; k[0] = phase_of<ICE>(i); state_t<ICE>(g, k[0], x[0], x[1], P); }
    AAD_HD static double sc(int j) { const double u[3] = {1, 1e3, WRT == 0 ? 1.0 : 1e-3}; return u[j]; }
    AAD_HD static bool is_const(int) { return false; }
    template <class S> AAD_HD static void fwd(const S* x, const int* k, S* y) { y[0] = eos_dP(x[0], x[1], k[0], WRT); }
    AAD_HD static void adj(ad<double>* s, const int* k) { eos_dP_adj(s[0], s[1], k[0], WRT, s[2]); }
};
template <bool ICE = false>
struct f_density {
    static constexpr const char* name = ICE ? "eos_density (ice)" : "eos_density";
    static constexpr int NI = 3, NO = 1, NK = 1;   // P, T, rho_guess | rho; k: phase
    static void input(std::mt19937_64& g, int i, double* x, int* k) {
        double rho;
        k[0] = phase_of<ICE>(i);
        state_t<ICE>(g, k[0], rho, x[1], x[0]);
        x[2] = cycle_of<ICE>(i) % 2 ? 0.97 * rho : -1.0;   // a guess, or none (-1)
    }
    AAD_HD static double sc(int j) { const double u[4] = {1e10, 1e3, 1, 1}; return u[j]; }
    AAD_HD static bool is_const(int) { return false; }
    template <class S> AAD_HD static void fwd(const S* x, const int* k, S* y) { y[0] = eos_density(x[0], x[1], x[2], k[0]); }
    AAD_HD static void adj(ad<double>* s, const int* k) { eos_density_adj(s[0], s[1], s[2], k[0], s[3]); }
};
template <bool ICE = false>
struct f_dTdm {
    static constexpr const char* name = ICE ? "eos_dTdm (ice)" : "eos_dTdm";
    static constexpr int NI = 4, NO = 1, NK = 1;   // m, r, rho, T | dT/dm; k: phase
    static void input(std::mt19937_64& g, int i, double* x, int* k) {
        double P;
        k[0] = phase_of<ICE>(i);
        state_t<ICE>(g, k[0], x[2], x[3], P);
        x[0] = ICE ? uni(g, 3e27, 6.2e27) : uni(g, 1e26, 5e27);
        x[1] = ICE ? uni(g, 5e8, 6.7e8) : uni(g, 1e8, 6e8);
    }
    AAD_HD static double sc(int j) { const double u[5] = {1e27, 1e8, 1, 1e3, 1e-20}; return u[j]; }
    AAD_HD static bool is_const(int) { return false; }
    template <class S> AAD_HD static void fwd(const S* x, const int* k, S* y) { y[0] = eos_dTdm(x[0], x[1], x[2], x[3], k[0]); }
    AAD_HD static void adj(ad<double>* s, const int* k) { eos_dTdm_adj(s[0], s[1], s[2], s[3], k[0], s[4]); }
};
template <bool ICE = false>
struct f_rhs {
    static constexpr const char* name = ICE ? "hydro_rhs (ice)" : "hydro_rhs";
    static constexpr int NI = 6, NO = 4, NK = 2;   // x, y[3] (r, P, T), Mtot, rho_guess | dydx[3], rho; k: phase, dir
    static void input(std::mt19937_64& g, int i, double* x, int* k) {
        double rho;
        k[0] = phase_of<ICE>(i);
        k[1] = cycle_of<ICE>(i) % 2 ? 1 : -1;
        state_t<ICE>(g, k[0], rho, x[3], x[2]);
        x[0] = ICE ? uni(g, 1e24, 3e27) : uni(g, 1e26, 5e27);    // mass coordinate
        x[1] = ICE ? uni(g, 5e8, 6.7e8) : uni(g, 1e8, 6e8);      // r
        x[4] = ICE ? 6.2051158e27 : 6e27;                        // Mtot
        x[5] = 0.98 * rho;            // density guess
    }
    AAD_HD static double sc(int j) { const double u[10] = {1e27, 1e8, 1e10, 1e3, 1e27, 1, 1e-19, 1e-17, 1e-20, 1}; return u[j]; }
    AAD_HD static bool is_const(int) { return false; }
    template <class S> AAD_HD static void fwd(const S* x, const int* k, S* y) {
        const S s[3] = {x[1], x[2], x[3]};
        S d[3];
        y[3] = hydro_rhs(x[0], s, x[4], x[5], k[1], k[0], d);
        y[0] = d[0];
        y[1] = d[1];
        y[2] = d[2];
    }
    AAD_HD static void adj(ad<double>* s, const int* k) {
        ad<double> d[3];   // output order: dydx[3] then rho
        for (int j = 0; j < 3; j++) d[j].a = s[6 + j].a;
        hydro_rhs_adj(s[0], arr<3>(s + 1), s[4], s[5], k[1], k[0], d, s[9]);
        for (int j = 0; j < 3; j++) { s[6 + j].v = d[j].v; s[6 + j].a = d[j].a; }
    }
};
template <bool ICE = false>
struct f_step {
    static constexpr const char* name = ICE ? "rkf45_step (ice)" : "rkf45_step";
    // t, h, y[3], k1[3], Mtot, rho_guess | y1[3], dydt_out[3], rho; k: phase, dir. The error estimate is a
    // non-differentiated output (DESIGN §4, R7): not a slot; its device values are reported, not gated.
    static constexpr int NI = 10, NO = 7, NK = 2;
    static void input(std::mt19937_64& g, int i, double* x, int* k) {
      for (int attempt = 0; attempt < 100; ++attempt) {   // a start state whose derivative is finite
        double p[6];
        f_rhs<ICE>::input(g, i, p, k);     // t, r, P, T, Mtot, guess
        x[0] = ICE ? uni(g, 1e24, 3e27) : uni(g, 1e26, 3e27);    // keep the pressure change of one step well below P
        x[2] = ICE ? uni(g, 5e8, 6.7e8) : uni(g, 3e8, 6e8);
        x[3] = p[2];
        x[4] = p[3];
        x[8] = p[4];
        double y[3] = {x[2], x[3], x[4]}, d[3];
        x[9] = hydro_rhs(x[0], y, x[8], p[5], k[1], k[0], d);   // start derivative and its density
        x[5] = d[0];
        x[6] = d[1];
        x[7] = d[2];
        x[1] = ICE ? uni(g, 1e19, 1e21) : uni(g, 1e20, 1e22);    // step
        if (std::isfinite(x[9]) && std::isfinite(x[5]) && std::isfinite(x[6]) && std::isfinite(x[7])) return;
      }
    }
    AAD_HD static double sc(int j) {
        const double u[17] = {1e27, 1e24, 1e8, 1e10, 1e3, 1e-19, 1e-17, 1e-20, 1e27, 1, 1e8, 1e10, 1e3, 1e-19, 1e-17, 1e-20, 1};
        return u[j];
    }
    AAD_HD static bool is_const(int) { return false; }
    template <class S> AAD_HD static void fwd(const S* x, const int* k, S* y) {
        const S s[3] = {x[2], x[3], x[4]}, k1[3] = {x[5], x[6], x[7]};
        S y1[3], d[3];
        aad::scalar_t<S> e[3];
        y[6] = rkf45_step(x[0], x[1], s, k1, x[8], x[9], k[1], k[0], y1, e, d);
        for (int j = 0; j < 3; j++) {
            y[j] = y1[j];
            y[3 + j] = d[j];
        }
    }
    AAD_HD static void adj(ad<double>* s, const int* k) {
        double e[3];
        rkf45_step_adj(s[0], s[1], arr<3>(s + 2), arr<3>(s + 5), s[8], s[9], k[1], k[0], arr<3>(s + 10), e, arr<3>(s + 13), s[16]);
    }
};

// ---- per-thread V4 kernel (scaled units; see the header) ----------------------------------------
template <class Fn>
AAD_HD void set_and_call(ad<double>* s, const double* x, const int* k, const double* ybar_s, double* y_s) {
    for (int i = 0; i < Fn::NI; ++i) s[i].v = x[i];
    for (int j = 0; j < Fn::NO; ++j) s[Fn::NI + j].a = ybar_s[j] / Fn::sc(Fn::NI + j);
    Fn::adj(s, k);
    for (int j = 0; j < Fn::NO; ++j) y_s[j] = s[Fn::NI + j].v / Fn::sc(Fn::NI + j);
}
template <class Fn>
AAD_HD double grad_s(const ad<double>* s, int i) { return Fn::is_const(i) ? 0.0 : s[i].a * Fn::sc(i); }

// ẏ (scaled) for the scaled tangent ẋ
template <class Fn>
AAD_HD void tangent(const double* x, const int* k, const double* xd_s, double* yd_s) {
    dual<double> xd[Fn::NI], yd[Fn::NO];
    for (int i = 0; i < Fn::NI; ++i) xd[i] = dual<double>(x[i], Fn::is_const(i) ? 0.0 : xd_s[i] * Fn::sc(i));
    Fn::template fwd<dual<double>>(xd, k, yd);
    for (int j = 0; j < Fn::NO; ++j) yd_s[j] = yd[j].d / Fn::sc(Fn::NI + j);
}

template <class Fn>
__global__ void k_v4(const double* x, const int* kk, const double* ybar, const double* xdot, const double* usplit, ad<double>* slots,
                     double* g, double* y, double* v2err, double* v2d, double* v3err, int* v3, double* ydot, int n) {
    const int p = blockIdx.x * blockDim.x + threadIdx.x;
    if (p >= n) return;
    constexpr int NI = Fn::NI, NO = Fn::NO, NS = NI + NO;
    const double* xp = x + std::size_t(p) * NI;
    const int* k = kk + std::size_t(p) * Fn::NK;
    const double* yb = ybar + std::size_t(p) * NO;
    const double* xd = xdot + std::size_t(p) * NI;
    ad<double>* s = slots + std::size_t(p) * NS;
    for (int i = 0; i < NS; ++i) s[i] = ad<double>(0.0);
    double yv[NO];
    set_and_call<Fn>(s, xp, k, yb, yv);
    for (int j = 0; j < NO; ++j) y[std::size_t(p) * NO + j] = yv[j];
    for (int i = 0; i < NI; ++i) g[std::size_t(p) * NI + i] = grad_s<Fn>(s, i);
    // V3: seeds consumed (exact), value against the forward on double, pure inputs unchanged (exact); reseed
    // and call again: input adjoints doubled. Relative errors (scaled units) go to the host.
    bool exact = true;
    for (int j = 0; j < NO; ++j) exact = exact && s[NI + j].a == 0.0;
    for (int i = 0; i < NI; ++i) exact = exact && s[i].v == xp[i];
    double yf[NO], err = 0;
    Fn::template fwd<double>(xp, k, yf);
    for (int j = 0; j < NO; ++j) err = fmax(err, fabs(yv[j] - yf[j] / Fn::sc(NI + j)) / fmax(1.0, fabs(yv[j])));
    set_and_call<Fn>(s, xp, k, yb, yv);
    for (int i = 0; i < NI; ++i) {
        if (Fn::is_const(i)) continue;
        const double g1 = g[std::size_t(p) * NI + i], g2 = grad_s<Fn>(s, i);
        err = fmax(err, fabs(g2 - 2.0 * g1) / fmax(1.0, fabs(g1)));
    }
    v3err[p] = err;
    v3[p] = exact ? 1 : 0;
    // V2: <ȳ, ẏ> from dual<double> against <x̄, ẋ> from the first call; d from random splits (same path)
    double ydv[NO], lhs = 0, rhs = 0;
    tangent<Fn>(xp, k, xd, ydv);
    for (int j = 0; j < NO; ++j) { lhs += yb[j] * ydv[j]; ydot[std::size_t(p) * NO + j] = ydv[j]; }
    for (int i = 0; i < NI; ++i) rhs += g[std::size_t(p) * NI + i] * (Fn::is_const(i) ? 0.0 : xd[i]);
    const double scale = fmax(1.0, fmax(fabs(lhs), fabs(rhs)));
    double dsplit = 0;
    for (int r = 0; r < splits; ++r) {
        const double* u = usplit + (std::size_t(p) * splits + r) * NI;
        double xr[NI], yu[NO], yr[NO], split = 0;
        for (int i = 0; i < NI; ++i) xr[i] = xd[i] - u[i];
        tangent<Fn>(xp, k, u, yu);
        tangent<Fn>(xp, k, xr, yr);
        for (int j = 0; j < NO; ++j) split += yb[j] * (yu[j] + yr[j]);
        dsplit = fmax(dsplit, fabs(lhs - split));
    }
    v2err[p] = fabs(lhs - rhs) / scale;
    v2d[p] = dsplit / scale;
}

template <class Fn>
void check_v4(std::uint64_t seed) {
    constexpr int NI = Fn::NI, NO = Fn::NO, NK = Fn::NK, NS = NI + NO;
    const int n = points;
    cudaFuncAttributes attr{};
    CUDA_CHECK(cudaFuncGetAttributes(&attr, k_v4<Fn>));
    std::mt19937_64 gen(seed);
    std::vector<double> x(std::size_t(n) * NI), ybar(std::size_t(n) * NO), xdot(std::size_t(n) * NI), us(std::size_t(n) * splits * NI);
    std::vector<int> k(std::size_t(n) * NK, 0);
    for (int p = 0; p < n; ++p) Fn::input(gen, p, &x[std::size_t(p) * NI], &k[std::size_t(p) * NK]);
    for (auto& v : xdot) v = uni(gen, -1.0, 1.0);
    for (auto& v : ybar) v = uni(gen, -1.0, 1.0);
    for (auto& v : us) v = uni(gen, -1.0, 1.0);
    dev<double> dx(x), dyb(ybar), dxd(xdot), dus(us), dg(std::size_t(n) * NI), dy(std::size_t(n) * NO), dv2(n), dv2d(n), dv3e(n),
        dyd(std::size_t(n) * NO);
    dev<int> dk(k), dv3(n);
    dev<ad<double>> ds(std::size_t(n) * NS);
    k_v4<Fn><<<(n + threads - 1) / threads, threads>>>(dx.p, dk.p, dyb.p, dxd.p, dus.p, ds.p, dg.p, dy.p, dv2.p, dv2d.p, dv3e.p, dv3.p, dyd.p, n);
    CUDA_CHECK(cudaGetLastError());
    CUDA_CHECK(cudaDeviceSynchronize());
    const auto g = dg.download(), y = dy.download(), v2 = dv2.download(), v2d = dv2d.download(), ydot = dyd.download(), v3e = dv3e.download();
    const auto v3 = dv3.download();
    // host serial run of the same code, and the function's own sensitivity: the device-vs-host deviation of
    // the forward-mode tangent on the same points and tangents
    std::vector<double> hg(std::size_t(n) * NI), hy(std::size_t(n) * NO);
    std::vector<ad<double>> hs(NS);
    std::vector<double> hdefect(n, 0.0);
    double tan_dev = 0;
    std::size_t nonfinite = 0;
    for (int p = 0; p < n; ++p) {
        for (auto& s : hs) s = ad<double>(0.0);
        set_and_call<Fn>(hs.data(), &x[std::size_t(p) * NI], &k[std::size_t(p) * NK], &ybar[std::size_t(p) * NO], &hy[std::size_t(p) * NO]);
        for (int i = 0; i < NI; ++i) hg[std::size_t(p) * NI + i] = grad_s<Fn>(hs.data(), i);
        double hd[NO];
        tangent<Fn>(&x[std::size_t(p) * NI], &k[std::size_t(p) * NK], &xdot[std::size_t(p) * NI], hd);
        {   // the host V2 split defect d_p (same splits as the kernel): the function's own rounding at p
            double lhs = 0, rhs = 0, dsplit = 0;
            for (int j = 0; j < NO; ++j) lhs += ybar[std::size_t(p) * NO + j] * hd[j];
            for (int i = 0; i < NI; ++i) rhs += hg[std::size_t(p) * NI + i] * (Fn::is_const(i) ? 0.0 : xdot[std::size_t(p) * NI + i]);
            const double scale = std::max({1.0, std::fabs(lhs), std::fabs(rhs)});
            for (int r = 0; r < splits; ++r) {
                const double* u = &us[(std::size_t(p) * splits + r) * NI];
                double xr[NI], yu[NO], yr[NO], sp = 0;
                for (int i = 0; i < NI; ++i) xr[i] = xdot[std::size_t(p) * NI + i] - u[i];
                tangent<Fn>(&x[std::size_t(p) * NI], &k[std::size_t(p) * NK], u, yu);
                tangent<Fn>(&x[std::size_t(p) * NI], &k[std::size_t(p) * NK], xr, yr);
                for (int j = 0; j < NO; ++j) sp += ybar[std::size_t(p) * NO + j] * (yu[j] + yr[j]);
                dsplit = std::max(dsplit, std::fabs(lhs - sp));
            }
            hdefect[p] = dsplit / scale;
        }
        for (int j = 0; j < NO; ++j) {
            const double d = ydot[std::size_t(p) * NO + j];
            if (!(std::isfinite(d) && std::isfinite(hd[j]))) { ++nonfinite; continue; }
            tan_dev = std::max(tan_dev, std::fabs(d - hd[j]) / std::max(1.0, std::fabs(hd[j])));
        }
    }
    // condition factor (DESIGN.md §9): c = max(1, 10·d/1e-14) under contraction; 1 with --fmad=false
    const double c = fmad_off ? 1.0 : std::max(1.0, 10.0 * tan_dev / tol_device);
    std::size_t tb = 0, bb = 0, nan_mismatch = 0, fixed_over = 0;
    double mr = 0, ratio = 0, dmax_host = 0;
    for (double d : hdefect) if (std::isfinite(d)) dmax_host = std::max(dmax_host, d);
    auto cmp = [&](const std::vector<double>& d, const std::vector<double>& h) {
        for (std::size_t i = 0; i < d.size(); ++i) {
            if (std::isnan(d[i]) || std::isnan(h[i])) { nan_mismatch += std::isnan(d[i]) != std::isnan(h[i]); continue; }
            const double rel = std::fabs(d[i] - h[i]) / std::max(1.0, std::fabs(h[i]));
            const double bound = std::max(tol_device, 10.0 * dmax_host) * c;   // DESIGN §9 V4, amended 2026-09-29
            mr = std::max(mr, rel);
            ratio = std::max(ratio, rel / bound);
            tb += rel > bound;
            fixed_over += rel > tol_device * c;   // the pre-amendment criterion, reported
            bb += std::bit_cast<std::uint64_t>(d[i]) != std::bit_cast<std::uint64_t>(h[i]);
        }
    };
    cmp(g, hg);
    cmp(y, hy);
    double v2max = 0, v2ratio = 0, dmax = 0;
    std::size_t v2bad = 0;
    for (int p = 0; p < n; ++p) {
        if (!std::isfinite(v2[p])) continue;
        const double bound = std::max(1e-12, 10.0 * v2d[p]) * c;
        v2max = std::max(v2max, v2[p]);
        dmax = std::max(dmax, v2d[p]);
        v2ratio = std::max(v2ratio, v2[p] / bound);
        v2bad += v2[p] > bound;
    }
    double v3max = 0;
    for (double e : v3e) if (std::isfinite(e)) v3max = std::max(v3max, e);
    const std::size_t v3bad = std::count(v3.begin(), v3.end(), 0);
    int dev_id = 0;
    cudaGetDevice(&dev_id);
    cudaDeviceProp prop{};
    cudaGetDeviceProperties(&prop, dev_id);
    MESSAGE(doctest::String(Fn::name) << " on " << prop.name << ", fmad=" << doctest::String(fmad_off ? "off" : "on") << ", " << n
            << " points, kernel local frame " << int(attr.localSizeBytes) << " B: tangent dev " << tan_dev << " -> c = " << c << "; max rel dev vs host " << mr
            << ", max host split defect d " << dmax_host << ", max dev/bound " << ratio << " (bound max(1e-14, 10 d)·c), over bound " << tb
            << " (over the fixed 1e-14·c: " << fixed_over << "), bitwise mismatches " << bb << "/" << g.size() + y.size() << ", NaN mismatches " << nan_mismatch
            << "; V2 max residual " << v2max << ", max split defect d " << dmax << ", max residual/bound " << v2ratio << " (bound max(1e-12, 10d)·"
            << c << "); V3 max err " << v3max << " (bound " << tol_device * c << "), seeds/inputs changed at " << v3bad << " points");
    CHECK(tb == 0);
    CHECK(nan_mismatch == 0);
    CHECK(v2bad == 0);
    CHECK(v3max <= tol_device * c);
    CHECK(v3bad == 0);
    CHECK(nonfinite < std::size_t(n) * NO / 2);
}

}  // namespace

TEST_CASE("device V4: debye3") { check_v4<f_debye3>(0x7c001); }
TEST_CASE("device V4: rkf45_hnew") { check_v4<f_hnew>(0x7c002); }
TEST_CASE("device V4: mode8_loglik") { check_v4<f_loglik>(0x7c003); }
TEST_CASE("device V4: eos_press") { check_v4<f_press<>>(0x7c004); }
TEST_CASE("device V4: eos_dP wrt rho") { check_v4<f_dP<0>>(0x7c005); }
TEST_CASE("device V4: eos_dP wrt T") { check_v4<f_dP<1>>(0x7c006); }
TEST_CASE("device V4: eos_density") { check_v4<f_density<>>(0x7c007); }
TEST_CASE("device V4: eos_dTdm") { check_v4<f_dTdm<>>(0x7c008); }
TEST_CASE("device V4: hydro_rhs") { check_v4<f_rhs<>>(0x7c009); }
TEST_CASE("device V4: rkf45_step") { check_v4<f_step<>>(0x7c00a); }
// the ice phases of the legacy hydrosphere (7-11)
TEST_CASE("device V4: eos_press (ice)") { check_v4<f_press<true>>(0x7c104); }
TEST_CASE("device V4: eos_dP wrt rho (ice)") { check_v4<f_dP<0, true>>(0x7c105); }
TEST_CASE("device V4: eos_dP wrt T (ice)") { check_v4<f_dP<1, true>>(0x7c106); }
TEST_CASE("device V4: eos_density (ice)") { check_v4<f_density<true>>(0x7c107); }
TEST_CASE("device V4: eos_dTdm (ice)") { check_v4<f_dTdm<true>>(0x7c108); }
TEST_CASE("device V4: hydro_rhs (ice)") { check_v4<f_rhs<true>>(0x7c109); }
TEST_CASE("device V4: rkf45_step (ice)") { check_v4<f_step<true>>(0x7c10a); }
