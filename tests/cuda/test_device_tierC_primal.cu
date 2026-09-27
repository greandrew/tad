// tests/cuda/test_device_tierC_primal.cu — the host-and-device (AAD_HD) MAGRATHEA forward functions
// (debye3, eos_press, eos_dP, eos_density, eos_dTdm, hydro_rhs, rkf45_step, rkf45_hnew, mode8_loglik)
// run on device, one point per thread, on double and dual<double>, and are compared with the host run of
// the same code. Primal only: no adjoint exists yet. CUDA device math is not glibc, so values differ in
// the last bits; a data-dependent branch (the Newton iteration count of eos_density) can amplify that.
// Tolerances are relative to |host| per function and apply to the values and to the dual<double>
// tangents; the observed maxima are printed.
// One executable, ctest name cuda_test_device_tierC_primal.
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "src/forward/tierC/debye3.hpp"
#include "src/forward/tierC/eos_press.hpp"
#include "src/forward/tierC/eos_dP.hpp"
#include "src/forward/tierC/eos_density.hpp"
#include "src/forward/tierC/eos_dTdm.hpp"
#include "src/forward/tierC/hydro_rhs.hpp"
#include "src/forward/tierC/rkf45_step.hpp"
#include "src/forward/tierC/rkf45_hnew.hpp"
#include "src/forward/tierC/mode8_loglik.hpp"

#include <cuda_runtime.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <random>
#include <vector>

using aad::dual;

namespace {

constexpr int threads = 128;
constexpr int points = 2048;

#define CUDA_CHECK(call) do { cudaError_t e_ = (call); REQUIRE_MESSAGE(e_ == cudaSuccess, cudaGetErrorString(e_)); } while (0)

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

// ---- one description per function: NX double inputs, NK integer inputs, NY outputs ----------------
//   input(g, i, x, k)   inputs of point i (host)
//   fwd<S>(x, k, y)      the forward function on S (double, dual<double>)
struct f_debye3 {
    static constexpr const char* name = "debye3";
    static constexpr int NX = 1, NK = 1, NY = 1;
    static constexpr double tol = 1e-14;
    static void input(std::mt19937_64& g, int, double* x, int*) { x[0] = std::exp(uni(g, -10, 4)); }
    template <class S> AAD_HD static void fwd(const S* x, const int*, S* y) { y[0] = debye3(x[0]); }
};
struct f_press {
    static constexpr const char* name = "eos_press";
    static constexpr int NX = 2, NK = 1, NY = 1;
    static constexpr double tol = 1e-14;
    static void input(std::mt19937_64& g, int i, double* x, int* k) { double P; k[0] = i % 7; state(g, k[0], x[0], x[1], P); }
    template <class S> AAD_HD static void fwd(const S* x, const int* k, S* y) { y[0] = eos_press(x[0], x[1], k[0]); }
};
struct f_dP {
    static constexpr const char* name = "eos_dP";
    static constexpr int NX = 2, NK = 2, NY = 1;
    static constexpr double tol = 1e-12;
    static void input(std::mt19937_64& g, int i, double* x, int* k) {
        double P;
        k[0] = i % 7;
        k[1] = (i / 7) % 2;
        state(g, k[0], x[0], x[1], P);
    }
    template <class S> AAD_HD static void fwd(const S* x, const int* k, S* y) { y[0] = eos_dP(x[0], x[1], k[0], k[1]); }
};
struct f_density {
    static constexpr const char* name = "eos_density";
    static constexpr int NX = 3, NK = 1, NY = 1;
    static constexpr double tol = 1e-13;
    static void input(std::mt19937_64& g, int i, double* x, int* k) {
        double rho;
        k[0] = i % 7;
        state(g, k[0], rho, x[1], x[0]);
        x[2] = (i / 7) % 2 ? 0.97 * rho : -1.0;
    }
    template <class S> AAD_HD static void fwd(const S* x, const int* k, S* y) { y[0] = eos_density(x[0], x[1], x[2], k[0]); }
};
struct f_dTdm {
    static constexpr const char* name = "eos_dTdm";
    static constexpr int NX = 4, NK = 1, NY = 1;
    static constexpr double tol = 1e-13;
    static void input(std::mt19937_64& g, int i, double* x, int* k) {
        double P;
        k[0] = i % 7;
        state(g, k[0], x[2], x[3], P);
        x[0] = uni(g, 1e26, 5e27);
        x[1] = uni(g, 1e8, 6e8);
    }
    template <class S> AAD_HD static void fwd(const S* x, const int* k, S* y) { y[0] = eos_dTdm(x[0], x[1], x[2], x[3], k[0]); }
};
struct f_rhs {
    static constexpr const char* name = "hydro_rhs";
    static constexpr int NX = 6, NK = 2, NY = 4;
    static constexpr double tol = 1e-13;
    static void input(std::mt19937_64& g, int i, double* x, int* k) {
        double rho;
        k[0] = i % 7;
        k[1] = (i / 7) % 2 ? 1 : -1;
        state(g, k[0], rho, x[3], x[2]);
        x[0] = uni(g, 1e26, 5e27);    // mass coordinate
        x[1] = uni(g, 1e8, 6e8);      // r
        x[4] = 6e27;                  // Mtot
        x[5] = 0.98 * rho;            // density guess
    }
    template <class S> AAD_HD static void fwd(const S* x, const int* k, S* y) {
        const S s[3] = {x[1], x[2], x[3]};
        S d[3];
        y[3] = hydro_rhs(x[0], s, x[4], x[5], k[1], k[0], d);
        y[0] = d[0];
        y[1] = d[1];
        y[2] = d[2];
    }
};
struct f_step {
    static constexpr const char* name = "rkf45_step";
    static constexpr int NX = 10, NK = 2, NY = 10;
    static constexpr double tol = 1e-12;
    // the error estimate (outputs 3-5, not differentiated) is a difference of two solutions, mostly
    // rounding: it is compared against 1e-7 |y1|
    static double scale(const double* h, int j) { return j >= 3 && j < 6 ? std::max(std::fabs(h[j]), 1e-7 * std::fabs(h[j - 3])) : std::fabs(h[j]); }
    static void input(std::mt19937_64& g, int i, double* x, int* k) {
        f_rhs::input(g, i, x, k);     // t, r, P, T, Mtot, guess
        x[0] = uni(g, 1e26, 3e27);    // keep the pressure change of one step well below P
        x[1] = uni(g, 3e8, 6e8);
        double y[3] = {x[1], x[2], x[3]}, d[3];
        x[9] = hydro_rhs(x[0], y, x[4], x[5], k[1], k[0], d);   // start derivative and its density
        x[6] = d[0];
        x[7] = d[1];
        x[8] = d[2];
        x[5] = uni(g, 1e20, 1e22);    // step
    }
    template <class S> AAD_HD static void fwd(const S* x, const int* k, S* y) {
        const S s[3] = {x[1], x[2], x[3]}, k1[3] = {x[6], x[7], x[8]};
        S y1[3], d[3];
        aad::scalar_t<S> e[3];   // not differentiated: no tangent
        y[9] = rkf45_step(x[0], x[5], s, k1, x[4], x[9], k[1], k[0], y1, e, d);
        for (int j = 0; j < 3; j++) {
            y[j] = y1[j];
            y[3 + j] = S(e[j]);
            y[6 + j] = d[j];
        }
    }
};
struct f_hnew {
    static constexpr const char* name = "rkf45_hnew";
    static constexpr int NX = 8, NK = 1, NY = 1;
    static constexpr double tol = 1e-14;
    static void input(std::mt19937_64& g, int, double* x, int*) {
        x[0] = uni(g, 1e20, 1e25);
        x[1] = uni(g, 1e8, 6e8);
        x[2] = uni(g, 1e10, 4e12);
        x[3] = uni(g, 300, 3000);
        x[7] = 1e-12;
        const double f = std::exp(uni(g, -8, 4));
        for (int j = 0; j < 3; j++) x[4 + j] = f * uni(g, -1, 1) * (x[7] * x[1 + j] + 1e-15);
    }
    template <class S> AAD_HD static void fwd(const S* x, const int*, S* y) {
        const S s[3] = {x[1], x[2], x[3]}, e[3] = {x[4], x[5], x[6]};
        y[0] = rkf45_hnew(x[0], s, e, x[7]);
    }
};
struct f_loglik {
    static constexpr const char* name = "mode8_loglik";
    static constexpr int NX = 2, NK = 1, NY = 1;
    static constexpr double tol = 1e-14;
    static void input(std::mt19937_64& g, int, double* x, int*) { x[0] = uni(g, 0.9, 1.2); x[1] = uni(g, 0.95, 1.1); }
    template <class S> AAD_HD static void fwd(const S* x, const int*, S* y) {
        y[0] = mode8_loglik(x[0], x[1], S(1.039), S(0.031), S(1.045), S(0.013));
    }
};

// ---- kernels: point i reads x[i*NX ...], k[i*NK ...]; the dual run seeds the tangent of input i % NX
template <class F>
__global__ void run_double(const double* x, const int* k, double* y, int n) {
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < n) F::fwd(x + i * F::NX, k + i * F::NK, y + i * F::NY);
}
template <class F>
__global__ void run_dual(const double* x, const int* k, double* y, int n) {
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n) return;
    dual<double> xs[F::NX], ys[F::NY];
    for (int j = 0; j < F::NX; j++) xs[j] = dual<double>(x[i * F::NX + j], j == i % F::NX ? 1.0 : 0.0);
    F::fwd(xs, k + i * F::NK, ys);
    for (int j = 0; j < F::NY; j++) {
        y[2 * (i * F::NY + j)] = ys[j].v;
        y[2 * (i * F::NY + j) + 1] = ys[j].d;
    }
}

template <class T>
T* upload(const std::vector<T>& h) {
    T* p = nullptr;
    cudaMalloc(&p, h.size() * sizeof(T));
    cudaMemcpy(p, h.data(), h.size() * sizeof(T), cudaMemcpyHostToDevice);
    return p;
}

double rel(double d, double h, double scale) {
    if (d == h || (std::isnan(d) && std::isnan(h))) return 0;
    return std::fabs(d - h) / std::max(1e-300, scale);
}

// denominator of the comparison of output j: |host| by default
template <class F>
double scale_of(const double* h, int j) {
    if constexpr (requires { F::scale(h, j); }) return F::scale(h, j);
    else return std::fabs(h[j]);
}

template <class F>
void check() {
    std::mt19937_64 gen(20260926);
    std::vector<double> x(points * F::NX);
    std::vector<int> k(points * F::NK, 0);
    for (int i = 0; i < points; i++) F::input(gen, i, &x[i * F::NX], &k[i * F::NK]);
    double* dx = upload(x);
    int* dk = upload(k);
    double* dy = nullptr;
    double* dz = nullptr;
    CUDA_CHECK(cudaMalloc(&dy, points * F::NY * sizeof(double)));
    CUDA_CHECK(cudaMalloc(&dz, 2 * points * F::NY * sizeof(double)));
    const int blocks = (points + threads - 1) / threads;
    run_double<F><<<blocks, threads>>>(dx, dk, dy, points);
    run_dual<F><<<blocks, threads>>>(dx, dk, dz, points);
    CUDA_CHECK(cudaGetLastError());
    CUDA_CHECK(cudaDeviceSynchronize());
    std::vector<double> y(points * F::NY), z(2 * points * F::NY);
    CUDA_CHECK(cudaMemcpy(y.data(), dy, y.size() * sizeof(double), cudaMemcpyDeviceToHost));
    CUDA_CHECK(cudaMemcpy(z.data(), dz, z.size() * sizeof(double), cudaMemcpyDeviceToHost));
    cudaFree(dx);
    cudaFree(dk);
    cudaFree(dy);
    cudaFree(dz);
    double dev_v = 0, dev_d = 0;
    int bitwise = 0, finite = 0;
    for (int i = 0; i < points; i++) {
        double h[F::NY];
        F::fwd(&x[i * F::NX], &k[i * F::NK], h);
        dual<double> xs[F::NX], hs[F::NY];
        for (int j = 0; j < F::NX; j++) xs[j] = dual<double>(x[i * F::NX + j], j == i % F::NX ? 1.0 : 0.0);
        F::fwd(xs, &k[i * F::NK], hs);
        double hv[F::NY];
        for (int j = 0; j < F::NY; j++) hv[j] = hs[j].v;
        const double xseed = std::fabs(x[i * F::NX + i % F::NX]);
        for (int j = 0; j < F::NY; j++) {
            const double d = y[i * F::NY + j];
            bitwise += (d == h[j] || (std::isnan(d) && std::isnan(h[j]))) ? 1 : 0;
            finite += std::isfinite(h[j]) ? 1 : 0;
            const double sc = scale_of<F>(h, j);
            dev_v = std::max(dev_v, rel(d, h[j], sc));
            CHECK(rel(d, h[j], sc) <= F::tol);
            CHECK(rel(z[2 * (i * F::NY + j)], hs[j].v, sc) <= F::tol);
            // tangent: relative to max(|host tangent|, value scale / |seeded input|), so that a tangent that
            // vanishes on the host (d rho / d rho_guess at a converged Newton solve) is measured on the
            // scale of its output
            const double dsc = std::max(std::fabs(hs[j].d), xseed > 0 ? scale_of<F>(hv, j) / xseed : 0.0);
            dev_d = std::max(dev_d, rel(z[2 * (i * F::NY + j) + 1], hs[j].d, dsc));
            CHECK(rel(z[2 * (i * F::NY + j) + 1], hs[j].d, dsc) <= F::tol);
        }
    }
    CHECK(finite > points * F::NY / 2);
    std::printf("%-13s device vs host: max rel %.2e (tolerance %.0e), bitwise %d/%d, dual tangent max rel %.2e\n", F::name,
                dev_v, F::tol, bitwise, points * F::NY, dev_d);
}

}  // namespace

TEST_CASE("debye3 on device") { check<f_debye3>(); }
TEST_CASE("eos_press on device") { check<f_press>(); }
TEST_CASE("eos_dP on device") { check<f_dP>(); }
TEST_CASE("eos_density on device") { check<f_density>(); }
TEST_CASE("eos_dTdm on device") { check<f_dTdm>(); }
TEST_CASE("hydro_rhs on device") { check<f_rhs>(); }
TEST_CASE("rkf45_step on device") { check<f_step>(); }
TEST_CASE("rkf45_hnew on device") { check<f_hnew>(); }
TEST_CASE("mode8_loglik on device") { check<f_loglik>(); }
