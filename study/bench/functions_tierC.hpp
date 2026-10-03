// study/bench/functions_tierC.hpp — Tier C (MAGRATHEA, Stage A) wrappers for the study's timing harness
// (study/PROTOCOL.md §8; Session C3). Same interface as functions_tierB.hpp, plus a sample(g, p, x) hook:
// Tier C inputs must be physically consistent (a density and temperature on one EOS phase, a pressure from
// that EOS, a start derivative k1 = f(t, y)), so every entry draws its own points instead of a box. Integer
// arguments (phase, wrt, dir) travel as doubles in the input vector and have no gradient. Every
// differentiated output is seeded with 1; non-differentiated outputs (err, h_next, ctl) are not outputs here.
// The nine AAD_HD functions run on host and device; the three host-only composites (evolve_step,
// integrate_layer, shot_residual) on host, from states of a converged Earth-like MAGRATHEA model (the
// experimenter's C1/C2 states), with small random perturbations so that no two points are identical.
#pragma once
#include <aad/aad.hpp>
#include "src/forward/tierC/debye3.hpp"
#include "src/forward/tierC/rkf45_hnew.hpp"
#include "src/forward/tierC/mode8_loglik.hpp"
#include "src/forward/tierC/eos_press.hpp"
#include "src/forward/tierC/eos_dP.hpp"
#include "src/forward/tierC/eos_density.hpp"
#include "src/forward/tierC/eos_dTdm.hpp"
#include "src/forward/tierC/hydro_rhs.hpp"
#include "src/forward/tierC/rkf45_step.hpp"
#include "src/adjoint/debye3_adj.hpp"
#include "src/adjoint/rkf45_hnew_adj.hpp"
#include "src/adjoint/mode8_loglik_adj.hpp"
#include "src/adjoint/eos_press_adj.hpp"
#include "src/adjoint/eos_dP_adj.hpp"
#include "src/adjoint/eos_density_adj.hpp"
#include "src/adjoint/eos_dTdm_adj.hpp"
#include "src/adjoint/hydro_rhs_adj.hpp"
#include "src/adjoint/rkf45_step_adj.hpp"
#ifndef __CUDACC__
#include "src/forward/tierC/evolve_step.hpp"
#include "src/forward/tierC/integrate_layer.hpp"
#include "src/forward/tierC/shot_residual.hpp"
#include "src/adjoint/evolve_step_adj.hpp"
#include "src/adjoint/integrate_layer_adj.hpp"
#include "src/adjoint/shot_residual_adj.hpp"
#endif

#include <array>
#include <cmath>
#include <random>

namespace study::tierC {

using aad::ad;

inline double uni(std::mt19937_64& g, double lo, double hi) { return std::uniform_real_distribution<double>(lo, hi)(g); }
// reference densities m_mol / V0 of the seven phases (g/cm^3); a state on phase p: rho, T, P (microbar)
inline void state(std::mt19937_64& g, int p, double& rho, double& T, double& P) {
    const double r[7] = {8.43, 7.018, 3.222, 3.470, 3.562, 3.983, 4.059};
    rho = r[p] * uni(g, 1.0, 2.0);
    T = uni(g, 300, 3000);
    P = eos_press(rho, T, p) * 1e10;
}
// Stage B (C4): the ice phases 7-11 (Ih, Dummy, VI, VII, X) of the legacy hydrosphere, each in its own pressure
// range and at hydrosphere temperatures (VI and VII on both sides of their 300 K reference); rho = eos_density
inline void state_ice(std::mt19937_64& g, int p, double& rho, double& T, double& P) {
    const double Plo[5] = {1e5, 2.1e9, 6.4e9, 2.1e10, 3.1e11}, Phi[5] = {2e9, 6.3e9, 2.2e10, 3e11, 8e11};
    const double Tlo[5] = {150, 150, 220, 230, 300}, Thi[5] = {270, 270, 350, 450, 500};
    P = uni(g, Plo[p - 7], Phi[p - 7]);
    T = uni(g, Tlo[p - 7], Thi[p - 7]);
    rho = eos_density(P, T, -1.0, p);
}
// the phase of point p and its state: the seven core and mantle phases (C3), or the five ice phases (C4)
template <bool ICE>
inline int phase_of(std::size_t p) { return ICE ? 7 + int(p % 5) : int(p % 7); }
template <bool ICE>
inline std::size_t cycle_of(std::size_t p) { return ICE ? p / 5 : p / 7; }
template <bool ICE>
inline void state_t(std::mt19937_64& g, int p, double& rho, double& T, double& P) {
    if (ICE) state_ice(g, p, rho, T, P);
    else state(g, p, rho, T, P);
}

// ---- leaves and EOS ---------------------------------------------------------------------------
struct debye3_fn {
    static constexpr const char* name = "debye3";
    static constexpr int n_in = 1, n_out = 1;
    static void sample(std::mt19937_64& g, std::size_t, double* x) { x[0] = std::exp(uni(g, -18, 7)); }   // all five regions
    AAD_HD static void primal(const double* x, double* y) { y[0] = debye3(x[0]); }
    AAD_HD static void adjoint(const double* x, double* g, double* y) {
        ad<double> a(x[0]), out;
        out.a = 1.0;
        debye3_adj(a, out);
        g[0] = a.a;
        y[0] = out.v;
    }
};
struct rkf45_hnew_fn {
    static constexpr const char* name = "rkf45_hnew";
    static constexpr int n_in = 7, n_out = 1;   // h, y[3], err[3]; eps_rel = 1e-12 (R7)
    static void sample(std::mt19937_64& g, std::size_t, double* x) {
        x[0] = uni(g, 1e20, 1e25);
        x[1] = uni(g, 1e8, 6e8);
        x[2] = uni(g, 1e10, 4e12);
        x[3] = uni(g, 300, 3000);
        const double f = std::exp(uni(g, -8, 4));
        for (int j = 0; j < 3; j++) x[4 + j] = f * uni(g, -1, 1) * (1e-12 * x[1 + j] + 1e-15);
    }
    AAD_HD static void primal(const double* x, double* y) {
        const double s[3] = {x[1], x[2], x[3]}, e[3] = {x[4], x[5], x[6]};
        y[0] = rkf45_hnew(x[0], s, e, 1e-12);
    }
    AAD_HD static void adjoint(const double* x, double* g, double* y) {
        ad<double> h(x[0]), s[3], e[3], out;
        for (int j = 0; j < 3; j++) { s[j] = ad<double>(x[1 + j]); e[j] = ad<double>(x[4 + j]); }
        out.a = 1.0;
        rkf45_hnew_adj(h, s, e, 1e-12, out);
        g[0] = h.a;
        for (int j = 0; j < 3; j++) { g[1 + j] = s[j].a; g[4 + j] = e[j].a; }
        y[0] = out.v;
    }
};
struct mode8_loglik_fn {
    static constexpr const char* name = "mode8_loglik";
    static constexpr int n_in = 2, n_out = 1;
    static void sample(std::mt19937_64& g, std::size_t, double* x) { x[0] = uni(g, 0.8, 1.3); x[1] = uni(g, 0.9, 1.2); }
    AAD_HD static void primal(const double* x, double* y) { y[0] = mode8_loglik(x[0], x[1], 1.039, 0.031, 1.045, 0.013); }
    AAD_HD static void adjoint(const double* x, double* g, double* y) {
        ad<double> M(x[0]), R(x[1]), out;
        out.a = 1.0;
        mode8_loglik_adj(M, R, 1.039, 0.031, 1.045, 0.013, out);
        g[0] = M.a;
        g[1] = R.a;
        y[0] = out.v;
    }
};
template <bool ICE = false>
struct eos_press_fn_t {
    static constexpr const char* name = ICE ? "eos_press_ice" : "eos_press";
    static constexpr const char* base = "eos_press";
    static constexpr int n_in = 3, n_out = 1;   // rho, T, phase
    static void sample(std::mt19937_64& g, std::size_t p, double* x) { double P; x[2] = double(phase_of<ICE>(p)); state_t<ICE>(g, int(x[2]), x[0], x[1], P); }
    AAD_HD static void primal(const double* x, double* y) { y[0] = eos_press(x[0], x[1], int(x[2])); }
    AAD_HD static void adjoint(const double* x, double* g, double* y) {
        ad<double> r(x[0]), T(x[1]), out;
        out.a = 1.0;
        eos_press_adj(r, T, int(x[2]), out);
        g[0] = r.a; g[1] = T.a; g[2] = 0;
        y[0] = out.v;
    }
};
using eos_press_fn = eos_press_fn_t<false>;
template <bool ICE = false>
struct eos_dP_fn_t {
    static constexpr const char* name = ICE ? "eos_dP_ice" : "eos_dP";
    static constexpr const char* base = "eos_dP";
    static constexpr int n_in = 4, n_out = 1;   // rho, T, phase, wrt (alternating 0, 1)
    static void sample(std::mt19937_64& g, std::size_t p, double* x) {
        double P;
        x[2] = double(phase_of<ICE>(p));
        x[3] = double(cycle_of<ICE>(p) % 2);
        state_t<ICE>(g, int(x[2]), x[0], x[1], P);
    }
    AAD_HD static void primal(const double* x, double* y) { y[0] = eos_dP(x[0], x[1], int(x[2]), int(x[3])); }
    AAD_HD static void adjoint(const double* x, double* g, double* y) {
        ad<double> r(x[0]), T(x[1]), out;
        out.a = 1.0;
        eos_dP_adj(r, T, int(x[2]), int(x[3]), out);
        g[0] = r.a; g[1] = T.a; g[2] = g[3] = 0;
        y[0] = out.v;
    }
};
using eos_dP_fn = eos_dP_fn_t<false>;
template <bool ICE = false>
struct eos_density_fn_t {
    static constexpr const char* name = ICE ? "eos_density_ice" : "eos_density";
    static constexpr const char* base = "eos_density";
    static constexpr int n_in = 4, n_out = 1;   // P, T, rho_guess, phase
    static void sample(std::mt19937_64& g, std::size_t p, double* x) {
        double rho;
        x[3] = double(phase_of<ICE>(p));
        state_t<ICE>(g, int(x[3]), rho, x[1], x[0]);
        x[2] = cycle_of<ICE>(p) % 2 ? 0.97 * rho : -1.0;   // a guess (as in the ODE, one step's change), or none
    }
    AAD_HD static void primal(const double* x, double* y) { y[0] = eos_density(x[0], x[1], x[2], int(x[3])); }
    AAD_HD static void adjoint(const double* x, double* g, double* y) {
        ad<double> P(x[0]), T(x[1]), gs(x[2]), out;
        out.a = 1.0;
        eos_density_adj(P, T, gs, int(x[3]), out);
        g[0] = P.a; g[1] = T.a; g[2] = gs.a; g[3] = 0;
        y[0] = out.v;
    }
};
using eos_density_fn = eos_density_fn_t<false>;
template <bool ICE = false>
struct eos_dTdm_fn_t {
    static constexpr const char* name = ICE ? "eos_dTdm_ice" : "eos_dTdm";
    static constexpr const char* base = "eos_dTdm";
    static constexpr int n_in = 5, n_out = 1;   // m, r, rho, T, phase
    static void sample(std::mt19937_64& g, std::size_t p, double* x) {
        double P;
        x[4] = double(phase_of<ICE>(p));
        state_t<ICE>(g, int(x[4]), x[2], x[3], P);
        x[0] = ICE ? uni(g, 3e27, 6.2e27) : uni(g, 1e26, 5e27);
        x[1] = ICE ? uni(g, 5e8, 6.7e8) : uni(g, 1e8, 6e8);
    }
    AAD_HD static void primal(const double* x, double* y) { y[0] = eos_dTdm(x[0], x[1], x[2], x[3], int(x[4])); }
    AAD_HD static void adjoint(const double* x, double* g, double* y) {
        ad<double> m(x[0]), r(x[1]), rho(x[2]), T(x[3]), out;
        out.a = 1.0;
        eos_dTdm_adj(m, r, rho, T, int(x[4]), out);
        g[0] = m.a; g[1] = r.a; g[2] = rho.a; g[3] = T.a; g[4] = 0;
        y[0] = out.v;
    }
};
using eos_dTdm_fn = eos_dTdm_fn_t<false>;
template <bool ICE = false>
struct hydro_rhs_fn_t {
    static constexpr const char* name = ICE ? "hydro_rhs_ice" : "hydro_rhs";
    static constexpr const char* base = "hydro_rhs";
    static constexpr int n_in = 8, n_out = 4;   // x, y[3], Mtot, rho_guess, phase, dir | dydx[3], rho
    static void sample(std::mt19937_64& g, std::size_t p, double* x) {
        double rho;
        x[6] = double(phase_of<ICE>(p));
        x[7] = cycle_of<ICE>(p) % 2 ? 1.0 : -1.0;
        state_t<ICE>(g, int(x[6]), rho, x[3], x[2]);
        x[0] = ICE ? uni(g, 1e24, 3e27) : uni(g, 1e26, 5e27);
        x[1] = ICE ? uni(g, 5e8, 6.7e8) : uni(g, 1e8, 6e8);
        x[4] = ICE ? 6.2051158e27 : 6e27;
        x[5] = 0.98 * rho;
    }
    AAD_HD static void primal(const double* x, double* y) {
        const double s[3] = {x[1], x[2], x[3]};
        double d[3];
        y[3] = hydro_rhs(x[0], s, x[4], x[5], int(x[7]), int(x[6]), d);
        y[0] = d[0]; y[1] = d[1]; y[2] = d[2];
    }
    AAD_HD static void adjoint(const double* x, double* g, double* y) {
        ad<double> m(x[0]), s[3] = {ad<double>(x[1]), ad<double>(x[2]), ad<double>(x[3])}, Mt(x[4]), gs(x[5]), d[3], out;
        for (int j = 0; j < 3; j++) d[j].a = 1.0;
        out.a = 1.0;
        hydro_rhs_adj(m, s, Mt, gs, int(x[7]), int(x[6]), d, out);
        g[0] = m.a; g[1] = s[0].a; g[2] = s[1].a; g[3] = s[2].a; g[4] = Mt.a; g[5] = gs.a; g[6] = g[7] = 0;
        y[0] = d[0].v; y[1] = d[1].v; y[2] = d[2].v; y[3] = out.v;
    }
};
using hydro_rhs_fn = hydro_rhs_fn_t<false>;
template <bool ICE = false>
struct rkf45_step_fn_t {
    static constexpr const char* name = ICE ? "rkf45_step_ice" : "rkf45_step";
    static constexpr const char* base = "rkf45_step";
    // t, h, y[3], k1[3], Mtot, rho_guess, phase, dir | y1[3], dydt_out[3], rho (err: not differentiated)
    static constexpr int n_in = 12, n_out = 7;
    static void sample(std::mt19937_64& g, std::size_t p, double* x) {
        double q[8];
        hydro_rhs_fn_t<ICE>::sample(g, p, q);
        x[10] = q[6];
        x[11] = q[7];
        x[0] = ICE ? uni(g, 1e24, 3e27) : uni(g, 1e26, 3e27);   // keep the pressure change of one step well below P
        x[2] = ICE ? uni(g, 5e8, 6.7e8) : uni(g, 3e8, 6e8);
        x[3] = q[2];
        x[4] = q[3];
        x[8] = q[4];
        const double y[3] = {x[2], x[3], x[4]};
        double d[3];
        x[9] = hydro_rhs(x[0], y, x[8], q[5], int(x[11]), int(x[10]), d);
        x[5] = d[0]; x[6] = d[1]; x[7] = d[2];
        x[1] = ICE ? uni(g, 1e19, 1e21) : uni(g, 1e20, 1e22);
    }
    AAD_HD static void primal(const double* x, double* y) {
        const double s[3] = {x[2], x[3], x[4]}, k1[3] = {x[5], x[6], x[7]};
        double y1[3], e[3], d[3];
        y[6] = rkf45_step(x[0], x[1], s, k1, x[8], x[9], int(x[11]), int(x[10]), y1, e, d);
        for (int j = 0; j < 3; j++) { y[j] = y1[j]; y[3 + j] = d[j]; }
    }
    AAD_HD static void adjoint(const double* x, double* g, double* y) {
        ad<double> t(x[0]), h(x[1]), s[3], k1[3], Mt(x[8]), gs(x[9]), y1[3], d[3], out;
        for (int j = 0; j < 3; j++) { s[j] = ad<double>(x[2 + j]); k1[j] = ad<double>(x[5 + j]); y1[j].a = 1.0; d[j].a = 1.0; }
        out.a = 1.0;
        double e[3];
        rkf45_step_adj(t, h, s, k1, Mt, gs, int(x[11]), int(x[10]), y1, e, d, out);
        g[0] = t.a; g[1] = h.a;
        for (int j = 0; j < 3; j++) { g[2 + j] = s[j].a; g[5 + j] = k1[j].a; }
        g[8] = Mt.a; g[9] = gs.a; g[10] = g[11] = 0;
        for (int j = 0; j < 3; j++) { y[j] = y1[j].v; y[3 + j] = d[j].v; }
        y[6] = out.v;
    }
};
using rkf45_step_fn = rkf45_step_fn_t<false>;

#ifndef __CUDACC__
// ---- host-only composites ----------------------------------------------------------------------
// evolve_step: one adaptive step of the suggested length (first attempt accepted) from three states of the
// Earth-like model (Brg outside-in reuse 0, Fe hcp inside-out reuse 1, Fo outside-in reuse 1), eps_rel 1e-12,
// t1 = t0 + 20 h; inputs jittered by 1e-6 relative (r, P, T) so that the points differ.
struct evolve_step_fn {
    static constexpr const char* name = "evolve_step";
    static constexpr std::size_t points = 1024;
    // t0, y0[3], h, t1, dydt_in[3], rho_guess, Mtot, reuse, dir, phase | y[3], dydt_out[3], t, rho
    static constexpr int n_in = 14, n_out = 8;
    static void sample(std::mt19937_64& g, std::size_t p, double* x) {
        // t0, r, P, T, h, k1[3], rho, Mtot, reuse, dir, phase
        const double s[3][13] = {
            {3.45e27, 392577939.02909106, 1123688676190.1467, 424.12947257294832, 2.7835562276572896e+25, -9.6416047891801359e-20,
             5.6395166742279844e-16, 4.3580372116707233e-26, 5.3553644192913179, 5.9722e27, 0, -1, 5},
            {3e26, 170489731.48810592, 3628549463375.0361, 579.94060053255907, 7.2531501695573342e+24, 1.9335691513293742e-19,
             -1.8857941066460142e-15, -8.6689035264544675e-26, 14.159045384584212, 5.9722e27, 1, 1, 0},
            {4.4999999999999998e+26, 599226680.18992662, 96970953381.168259, 320.20779700462549, 3.2106947856296093e+25,
             -6.4413349795898967e-20, 2.2746442890982943e-16, 3.9873302047779969e-26, 3.440582430532745, 5.9722e27, 1, -1, 2}};
        const double* q = s[p % 3];
        x[0] = q[0];
        for (int j = 0; j < 3; j++) x[1 + j] = q[1 + j] * (1 + 1e-6 * uni(g, -1, 1));
        x[4] = q[4] * (p % 3 == 2 ? 0.013 : 1.0);   // Fo: the step of the hidden spec that its first attempt accepts
        x[5] = q[0] + 20 * q[4];
        for (int j = 0; j < 3; j++) x[6 + j] = q[5 + j];
        x[9] = q[8];
        x[10] = q[9];
        x[11] = q[10];
        x[12] = q[11];
        x[13] = q[12];
    }
    static double eps(const double* x) { return x[11] == 0 ? 1e-12 : 1e-8; }
    static void primal(const double* x, double* y) {
        const double y0[3] = {x[1], x[2], x[3]}, din[3] = {x[6], x[7], x[8]};
        double yy[3], d[3], t, hn;
        int st = -1;
        y[7] = evolve_step(x[0], y0, x[4], x[5], din, int(x[11]), x[9], x[10], eps(x), int(x[12]), int(x[13]), yy, d, t, hn, st);
        for (int j = 0; j < 3; j++) { y[j] = yy[j]; y[3 + j] = d[j]; }
        y[6] = t;
    }
    static void adjoint(const double* x, double* g, double* y) {
        ad<double> t0(x[0]), y0[3], h(x[4]), t1(x[5]), din[3], gs(x[9]), Mt(x[10]), yy[3], d[3], t, out;
        for (int j = 0; j < 3; j++) { y0[j] = ad<double>(x[1 + j]); din[j] = ad<double>(x[6 + j]); yy[j].a = 1.0; d[j].a = 1.0; }
        t.a = 1.0;
        out.a = 1.0;
        double hn;
        int st = -1;
        evolve_step_adj(t0, y0, h, t1, din, int(x[11]), gs, Mt, eps(x), int(x[12]), int(x[13]), yy, d, t, hn, st, out);
        g[0] = t0.a; g[4] = h.a; g[5] = t1.a; g[9] = gs.a; g[10] = Mt.a; g[11] = g[12] = g[13] = 0;
        for (int j = 0; j < 3; j++) { g[1 + j] = y0[j].a; g[6 + j] = din[j].a; y[j] = yy[j].v; y[3 + j] = d[j].v; }
        y[6] = t.v;
        y[7] = out.v;
    }
};

// integrate_layer: the two layers of a Stage A shot at the Earth-like root — the whole mantle outside-in from
// the surface (190 steps, four phase switches located on the boundaries, the final-step clip at the
// core-mantle boundary) and the core inside-out from the centre to the fitting point; ODE tolerance 1e-12.
// Stage B (C4), WHICH == 2: the hydrosphere of Rice's median planet (1.039 M_earth, 0.307/0.624/0.069, 218 K)
// outside-in from the surface — Ice Ih, Dummy, VI, VII, three located switches.
template <int WHICH>
struct integrate_layer_fn {
    static constexpr const char* name = WHICH == 0 ? "integrate_layer_mantle" : WHICH == 1 ? "integrate_layer_core" : "integrate_layer_water";
    static constexpr const char* base = "integrate_layer";
    static constexpr std::size_t points = 8;
    static constexpr int n_in = 8, n_out = 4;   // m0, y0[3], h0, rho0, m_end, Mtot | m, r, P, T
    static constexpr int dir = WHICH == 1 ? 1 : -1, layer = WHICH == 0 ? 1 : WHICH == 1 ? 0 : 2, phase0 = WHICH == 0 ? 2 : WHICH == 1 ? 0 : 7;
    static constexpr double P_stop = WHICH == 1 ? 1e5 : 1e15, tol = 1e-12;
    static void sample(std::mt19937_64& g, std::size_t, double* x) {
        const std::array<double, 8> mantle = {0, 627777825.43872023, 1e5, 300, 38968505624521000, 3.2216970699172753, 4.0312350000000001e+27, 5.9722e27};
        const std::array<double, 8> core = {1e14, 11705.053506211831, 4494394793979.0498, 616.74608539221947, 2.5e13, 14.886451291215568,
                                            1.1944400000000001e+27, 5.9722e27};
        const std::array<double, 8> water = {0, 664919796.34522021, 1e5, 218, 47201018668277272, 0.92102755436654993, 4.2815299020000038e+26,
                                             6.2051158e27};
        const auto& q = WHICH == 0 ? mantle : WHICH == 1 ? core : water;
        for (int i = 0; i < 8; i++) x[i] = q[i];
        x[1] *= 1 + 1e-6 * uni(g, -1, 1);   // r at the start: a different, equally valid trial point
    }
    static void primal(const double* x, double* y) {
        const double y0[3] = {x[1], x[2], x[3]};
        double o[4], c[4];
        integrate_layer(x[0], y0, x[4], x[5], x[6], x[7], P_stop, tol, dir, layer, phase0, o, c);
        for (int j = 0; j < 4; j++) y[j] = o[j];
    }
    static void adjoint(const double* x, double* g, double* y) {
        ad<double> m0(x[0]), y0[3] = {ad<double>(x[1]), ad<double>(x[2]), ad<double>(x[3])}, h0(x[4]), r0(x[5]), me(x[6]), Mt(x[7]), o[4];
        for (int j = 0; j < 4; j++) o[j].a = 1.0;
        double c[4];
        integrate_layer_adj(m0, y0, h0, r0, me, Mt, P_stop, tol, dir, layer, phase0, o, c);
        g[0] = m0.a; g[1] = y0[0].a; g[2] = y0[1].a; g[3] = y0[2].a; g[4] = h0.a; g[5] = r0.a; g[6] = me.a; g[7] = Mt.a;
        for (int j = 0; j < 4; j++) y[j] = o[j].v;
    }
};

// shot_residual: one shot F(Rp, Pc, Tc; M, fc) near the roots of the Earth-like (1, 0.325) and TRAPPIST-1
// f-like (1.039, 0.30) planets (x* perturbed by 1e-6 relative: a late hybrids iterate), Tsurf 300 K,
// P0 1e5 microbar, ODE tolerance 1e-12.
struct shot_residual_fn {
    static constexpr const char* name = "shot_residual";
    static constexpr std::size_t points = 4;
    static constexpr int n_in = 5, n_out = 3;
    static void sample(std::mt19937_64& g, std::size_t p, double* x) {
        const double e[5] = {627777825.43872023, 4343730776337.6748, 610.03110387903405, 1.0, 0.325};
        const double t[5] = {638754829.95621336, 4363852816725.9941, 609.48044794936925, 1.039, 0.30};
        const double* q = p % 2 ? t : e;
        for (int i = 0; i < 5; i++) x[i] = q[i] * (i < 3 ? 1 + 1e-6 * uni(g, -1, 1) : 1.0);
    }
    // Stage B's signature: the two-layer planet is fm = 1 - fc (the water layer massless, skipped)
    static void primal(const double* x, double* y) {
        shot_residual(x[0], x[1], x[2], x[3], x[4], 1.0 - x[4], 300.0, 1e5, 1e-12, *reinterpret_cast<double(*)[3]>(y));
    }
    static void adjoint(const double* x, double* g, double* y) {
        ad<double> a[5] = {ad<double>(x[0]), ad<double>(x[1]), ad<double>(x[2]), ad<double>(x[3]), ad<double>(x[4])}, fm(1.0 - x[4]), F[3];
        for (int j = 0; j < 3; j++) F[j].a = 1.0;
        shot_residual_adj(a[0], a[1], a[2], a[3], a[4], fm, 300.0, 1e5, 1e-12, F);
        for (int i = 0; i < 5; i++) g[i] = a[i].a;
        g[4] -= fm.a;
        for (int j = 0; j < 3; j++) y[j] = F[j].v;
    }
};

// Stage B (C4): one three-layer shot F(Rp, Pc, Tc; M, fc, fm) near the roots of B1 (Rice's median, 0.307/0.624) and
// B2 (0.47/0.368, Ice VII above 300 K), 218 K, legacy hydrosphere, P0 1e5 microbar, ODE tolerance 1e-12.
struct shot_residual_B_fn {
    static constexpr const char* name = "shot_residual_B";
    static constexpr const char* base = "shot_residual";
    static constexpr std::size_t points = 4;
    static constexpr int n_in = 6, n_out = 3;
    static void sample(std::mt19937_64& g, std::size_t p, double* x) {
        const double b1[6] = {664919796.34522021, 4393545561936.3188, 533.05205975497233, 1.039, 0.307, 0.624};
        const double b2[6] = {666399002.53287649, 5113784017205.1895, 755.62920996122784, 1.039, 0.47, 0.368};
        const double* q = p % 2 ? b2 : b1;
        for (int i = 0; i < 6; i++) x[i] = q[i] * (i < 3 ? 1 + 1e-6 * uni(g, -1, 1) : 1.0);
    }
    static void primal(const double* x, double* y) {
        shot_residual(x[0], x[1], x[2], x[3], x[4], x[5], 218.0, 1e5, 1e-12, *reinterpret_cast<double(*)[3]>(y));
    }
    static void adjoint(const double* x, double* g, double* y) {
        ad<double> a[6] = {ad<double>(x[0]), ad<double>(x[1]), ad<double>(x[2]), ad<double>(x[3]), ad<double>(x[4]), ad<double>(x[5])}, F[3];
        for (int j = 0; j < 3; j++) F[j].a = 1.0;
        shot_residual_adj(a[0], a[1], a[2], a[3], a[4], a[5], 218.0, 1e5, 1e-12, F);
        for (int i = 0; i < 6; i++) g[i] = a[i].a;
        for (int j = 0; j < 3; j++) y[j] = F[j].v;
    }
};
#endif

// Host and device (one thread per point).
template <class Visitor>
void study_functions_tierC(Visitor& v) {
    v.template run<debye3_fn>();
    v.template run<rkf45_hnew_fn>();
    v.template run<mode8_loglik_fn>();
    v.template run<eos_press_fn>();
    v.template run<eos_dP_fn>();
    v.template run<eos_density_fn>();
    v.template run<eos_dTdm_fn>();
    v.template run<hydro_rhs_fn>();
    v.template run<rkf45_step_fn>();
    // Stage B (C4): the ice phases
    v.template run<eos_press_fn_t<true>>();
    v.template run<eos_dP_fn_t<true>>();
    v.template run<eos_density_fn_t<true>>();
    v.template run<eos_dTdm_fn_t<true>>();
    v.template run<hydro_rhs_fn_t<true>>();
    v.template run<rkf45_step_fn_t<true>>();
}
#ifndef __CUDACC__
// Host only.
template <class Visitor>
void study_functions_tierC_host(Visitor& v) {
    v.template run<evolve_step_fn>();
    v.template run<integrate_layer_fn<0>>();
    v.template run<integrate_layer_fn<1>>();
    v.template run<shot_residual_fn>();
    // Stage B (C4)
    v.template run<integrate_layer_fn<2>>();
    v.template run<shot_residual_B_fn>();
}
#endif

}  // namespace study::tierC
