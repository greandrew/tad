// tierC_grad_B — the experimenter's log_likelihood_gradient(θ) for Tier C Stage B (Session C4; a copy of the
// Stage A driver tierC_grad.cpp, which stays unchanged): the Mode 8 objective log L(θ) and its gradient,
// θ = (M, f_core, f_mantle), f_water = 1 − f_core − f_mantle, for the three-layer planet of
// study/tierC_stageB_plan.md (Fe_default core, Si_default mantle, water_legacy hydrosphere, 218 K surface), with the
// gradient from the installed (agent-written) reverse-mode adjoints shot_residual_adj and mode8_loglik_adj.
// Experimenter code (study/tierC; links MAGRATHEA and GSL, never part of a snapshot). -DTIERC_B_DUAL_ONLY builds
// the dual/implicit route only (before the Stage B adjoints are installed).
//
//   1. x* = (Rp, Pc, Tc): MAGRATHEA's Rloop (round 1, Brent, on MAGRATHEA's own code) then fitting_method's
//      round 2 (GSL hybrids, same control flow) on shot_residual<double>; loose (fit 1e-9, ODE 1e-12) or tight
//      (fit 1e-12, ODE 1e-14, ode0 1e-9, R_eps 1e-7) tolerances (plan §4b: tight for the domain checks).
//   2. log L = mode8_loglik(M, R = Rp/RE); mode8_loglik_adj seeded with 1 gives ∂logL/∂M (direct) and
//      ∂logL/∂R. J = ∂F/∂x at x*: three dual<double> tangents of shot_residual give the columns ∂F/∂x_j
//      (mode "dual3", the default: a dual shot costs 1.9 primal shots, a shot_residual_adj call 10), or
//      three shot_residual_adj calls seeded with the unit vectors e_i give the rows ∂F_i/∂(Rp, Pc, Tc, M, fc)
//      (mode "adj3": everything from the agents' adjoints; the two J agree to 1.5e-14).
//   3. Jᵀλ = (∂logL/∂R / RE, 0, 0); ∇θ log L = ∂logL/∂M·e_M − λᵀ ∂F/∂θ. In "adj3" λᵀ∂F/∂θ is the λ-combination of
//      the three rows; in "dual3" (and as a check in "adj3") it is one more shot_residual_adj call with the
//      F outputs seeded with −λ.
//
//   tierC_grad_B check <k> [tight|loose]  validation at Stage B point k (points()): AD gradient vs central
//                          differences of log L of the full solve (h-sweep 1e-2 ... 1e-10, relative, stencils kept
//                          inside the simplex), vs the dual/implicit gradient, along 6 random directions; event
//                          counts (instrumented build) and finiteness of every adjoint
//   tierC_grad_B checkat M fc fm [tight|loose]   the same at an arbitrary θ
//   tierC_grad_B time <k> <n> [tight|loose]   timing: full solve, objective + gradient (adj3, dual3), centred
//                          differences (6 solves)
// Run from the MAGRATHEA root (it opens ./tabulated/ at static initialisation).
#include "define.h"
#include "EOS.h"
#include "EOSlist.h"
#include "phase.h"
#include "hydro.h"
#include "compfind.h"

#include <aad/aad.hpp>
#include "src/forward/tierC/shot_residual.hpp"
#include "src/forward/tierC/mode8_loglik.hpp"
#ifndef TIERC_B_DUAL_ONLY
#include "src/adjoint/shot_residual_adj.hpp"
#endif
#include "src/adjoint/mode8_loglik_adj.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <string>
#include <vector>

extern double P_surface;
extern vector<double> ave_rho;

namespace {

constexpr double Tsurf = 218.0;   // Rice et al. 2025
// Mode 8 observations: TRAPPIST-1 f (MAGRATHEA's Mode 8 example priors)
constexpr double Mobs = 1.039, sM = 0.031, Robs = 1.045, sR = 0.013;

constexpr int NP = 3;   // θ = (M, fc, fm)
struct Theta {
    double M, fc, fm;
};

vector<double> masses(Theta t) { return {t.fc * t.M, t.fm * t.M, (1.0 - t.fc - t.fm) * t.M, 0}; }
vector<double> tgap() { return {0, 0, 0, Tsurf}; }
vector<PhaseDgm> comp() { return {core, mant, water2, atm}; }   // water2: find_phase_water_legacy
double th(const Theta& t, int k) { return k == 0 ? t.M : k == 1 ? t.fc : t.fm; }
double& th(Theta& t, int k) { return k == 0 ? t.M : k == 1 ? t.fc : t.fm; }

struct Solve {
    bool ok = false;
    double R = 0, x[3] = {0, 0, 0};   // x = last evaluated (Rp, Pc, Tc), R = Rp / RE (MAGRATHEA's getRs().back())
    int hybrid_iter = 0, fevals = 0, rounds = 0;
    double ode_tol = 0;               // the tolerance of the round that converged
};

// ---- Rloop + fitting_method's round 2 on the extracted shot_residual<double> (as tierC_check equiv) ----
struct ExtParams {
    Theta t;
    double ode_tol;
    double xlast[3];
    int evals;
};

int extracted_error(const gsl_vector* x, void* params, gsl_vector* f) {
    ExtParams* p = static_cast<ExtParams*>(params);
    double F[3];
    for (int i = 0; i < 3; i++) p->xlast[i] = gsl_vector_get(x, i);
    p->evals++;
    shot_residual<double>(p->xlast[0], p->xlast[1], p->xlast[2], p->t.M, p->t.fc, p->t.fm, Tsurf, P_surface, p->ode_tol, F);
    if (!(std::isfinite(F[0]) && std::isfinite(F[1]) && std::isfinite(F[2]))) return GSL_FAILURE;
    for (int i = 0; i < 3; i++) gsl_vector_set(f, i, F[i]);
    return GSL_SUCCESS;
}

Solve solve_extracted(Theta t) {
    Solve s;
    vector<PhaseDgm> C = comp();
    double Rp, Pc, Tc;
    hydro* tmp = Rloop(C, masses(t), ave_rho, tgap(), P_surface, false, Rp, Pc, Tc);
    if (!tmp) return s;
    delete tmp;
    ExtParams par = {t, ode_eps_rel1, {0, 0, 0}, 0};
    gsl_multiroot_function f = {&extracted_error, 3, &par};
    double ode_tol = ode_eps_rel1;
    for (int m = 0; m < 4; m++) {
        s.rounds = m + 1;
        size_t iter = 0;
        par.ode_tol = ode_tol;
        gsl_vector* x = gsl_vector_alloc(3);
        gsl_vector_set(x, 0, Rp);
        gsl_vector_set(x, 1, Pc);
        gsl_vector_set(x, 2, Tc);
        gsl_multiroot_fsolver* sv = gsl_multiroot_fsolver_alloc(gsl_multiroot_fsolver_hybrids, 3);
        int status = gsl_multiroot_fsolver_set(sv, &f, x);
        if (status != GSL_SUCCESS) {
            gsl_multiroot_fsolver_free(sv);
            gsl_vector_free(x);
            return s;
        }
        bool freed = false;
        do {
            iter++;
            status = gsl_multiroot_fsolver_iterate(sv);
            if (status != GSL_SUCCESS) {
                Rp = gsl_vector_get(sv->x, 0);
                Pc = gsl_vector_get(sv->x, 1);
                Tc = gsl_vector_get(sv->x, 2);
                if (status == GSL_ENOPROG || status == GSL_ENOPROGJ || status == GSL_EBADFUNC) {
                    gsl_multiroot_fsolver_free(sv);
                    gsl_vector_free(x);
                    freed = true;
                    break;
                }
                gsl_multiroot_fsolver_free(sv);
                gsl_vector_free(x);
                return s;
            }
            status = gsl_multiroot_test_residual(sv->f, fit_eps_rel);
        } while (status == GSL_CONTINUE && iter < 15);
        s.hybrid_iter += int(iter);
        if (status == GSL_SUCCESS) {
            gsl_multiroot_fsolver_free(sv);
            gsl_vector_free(x);
            s.ok = true;
            for (int i = 0; i < 3; i++) s.x[i] = par.xlast[i];
            s.R = par.xlast[0] * (1 / RE);
            s.fevals = par.evals;
            s.ode_tol = par.ode_tol;
            return s;
        } else if (status == GSL_CONTINUE && m == 3) {
            if (!freed) {
                gsl_multiroot_fsolver_free(sv);
                gsl_vector_free(x);
            }
            return s;
        } else if (status == GSL_ENOPROG || status == GSL_ENOPROGJ || status == GSL_EBADFUNC || status == GSL_CONTINUE) {
            ode_tol /= 3.;
            if (!freed) {
                gsl_multiroot_fsolver_free(sv);
                gsl_vector_free(x);
            }
        } else {
            if (!freed) {
                gsl_multiroot_fsolver_free(sv);
                gsl_vector_free(x);
            }
            return s;
        }
    }
    return s;
}

double loglik(Theta t, Solve* out = nullptr) {
    const Solve s = solve_extracted(t);
    if (out) *out = s;
    if (!s.ok) return NAN;
    return mode8_loglik<double>(t.M, s.R, Mobs, sM, Robs, sR);
}

// 3x3 solve, Gaussian elimination with partial pivoting
void solve3(double A[3][3], double b[3], double x[3]) {
    for (int c = 0; c < 3; c++) {
        int p = c;
        for (int r = c + 1; r < 3; r++)
            if (std::fabs(A[r][c]) > std::fabs(A[p][c])) p = r;
        for (int k = 0; k < 3; k++) std::swap(A[c][k], A[p][k]);
        std::swap(b[c], b[p]);
        for (int r = c + 1; r < 3; r++) {
            const double f = A[r][c] / A[c][c];
            for (int k = c; k < 3; k++) A[r][k] -= f * A[c][k];
            b[r] -= f * b[c];
        }
    }
    for (int c = 2; c >= 0; c--) {
        double v = b[c];
        for (int k = c + 1; k < 3; k++) v -= A[c][k] * x[k];
        x[c] = v / A[c][c];
    }
}

struct Grad {
    bool ok = false, finite = true;
    double L = NAN, g[NP] = {NAN, NAN, NAN}, g_check[NP] = {NAN, NAN, NAN};   // g_check: the −λ-seeded adjoint call (adj3)
    double J[3][3] = {}, lambda[3] = {};
    Solve s;
};

bool fin(double v) { return std::isfinite(v); }

// one shot_residual_adj call at (x*, θ) with the F outputs seeded with w; returns the input adjoints
void shot_adj(const Solve& s, Theta t, const double w[3], double gx[3], double gth[NP], bool& finite) {
#ifdef TIERC_B_DUAL_ONLY
    (void)s; (void)t; (void)w;
    for (int i = 0; i < 3; i++) gx[i] = NAN;
    for (int k = 0; k < NP; k++) gth[k] = NAN;
    finite = false;
#else
    aad::ad<double> Rp(s.x[0]), Pc(s.x[1]), Tc(s.x[2]), M(t.M), fc(t.fc), fm(t.fm);
    aad::ad<double> F[3];
    for (int i = 0; i < 3; i++) F[i].a = w[i];
    shot_residual_adj<double>(Rp, Pc, Tc, M, fc, fm, Tsurf, P_surface, s.ode_tol, F);
    gx[0] = Rp.a;
    gx[1] = Pc.a;
    gx[2] = Tc.a;
    gth[0] = M.a;
    gth[1] = fc.a;
    gth[2] = fm.a;
    for (int i = 0; i < 3; i++) finite = finite && fin(gx[i]) && fin(F[i].v) && F[i].a == 0.0;
    for (int k = 0; k < NP; k++) finite = finite && fin(gth[k]);
#endif
}

using D = aad::dual<double>;
void Fdual(const double* x, Theta t, double tol, int seed, double* dF) {   // seed: 0-2 x, 3 M, 4 fc, 5 fm
    D in[6] = {D(x[0]), D(x[1]), D(x[2]), D(t.M), D(t.fc), D(t.fm)};
    in[seed].d = 1.0;
    D Fd[3];
    shot_residual<D>(in[0], in[1], in[2], in[3], in[4], in[5], D(Tsurf), D(P_surface), D(tol), Fd);
    for (int i = 0; i < 3; i++) dF[i] = Fd[i].d;
}

// log_likelihood_gradient(θ): objective and gradient in one call. mode 1 "dual3" (default), 0 "adj3"
Grad log_likelihood_gradient(Theta t, int mode = 1, bool check = false) {
    Grad G;
    G.s = solve_extracted(t);
    if (!G.s.ok) return G;
    // likelihood and its adjoint (agent-written mode8_loglik_adj, seed 1)
    aad::ad<double> Ma(t.M), Ra(G.s.R), out;
    out.a = 1.0;
    mode8_loglik_adj<double>(Ma, Ra, Mobs, sM, Robs, sR, out);
    G.L = out.v;
    const double gM_direct = Ma.a, gR = Ra.a;
    G.finite = fin(gM_direct) && fin(gR) && fin(G.L);
    double dFth[3][NP] = {};
    if (mode == 0) {
        for (int i = 0; i < 3; i++) {   // row i of [∂F/∂x | ∂F/∂θ]
            const double w[3] = {i == 0 ? 1.0 : 0.0, i == 1 ? 1.0 : 0.0, i == 2 ? 1.0 : 0.0};
            shot_adj(G.s, t, w, G.J[i], dFth[i], G.finite);
        }
    } else {
        for (int j = 0; j < 3; j++) {   // column j of ∂F/∂x
            double c[3];
            Fdual(G.s.x, t, G.s.ode_tol, j, c);
            for (int i = 0; i < 3; i++) G.J[i][j] = c[i];
        }
    }
    // Jᵀ λ = ∂logL/∂x = (∂logL/∂R / RE, 0, 0)
    double A[3][3], b[3] = {gR / RE, 0, 0};
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++) A[i][j] = G.J[j][i];
    solve3(A, b, G.lambda);
    if (mode == 0) {
        for (int k = 0; k < NP; k++) {
            double v = 0;
            for (int i = 0; i < 3; i++) v += G.lambda[i] * dFth[i][k];
            G.g[k] = (k == 0 ? gM_direct : 0.0) - v;
        }
    }
    if (mode == 1 || check) {
        const double w[3] = {-G.lambda[0], -G.lambda[1], -G.lambda[2]};
        double gx[3], gth[NP];
        shot_adj(G.s, t, w, gx, gth, G.finite);
        double* dst = mode == 1 ? G.g : G.g_check;
        dst[0] = gM_direct + gth[0];
        dst[1] = gth[1];
        dst[2] = gth[2];
    }
    for (double v : G.g) G.finite = G.finite && fin(v);
    G.ok = true;
    return G;
}

// the dual/implicit gradient (tierC_check q6's route): dR/dθ = −(J⁻¹ ∂F/∂θ)_0 / RE, all by dual tangents
void implicit_dual(const Solve& s, Theta t, double g[NP]) {
    double J[3][3], dFth[NP][3];
    for (int j = 0; j < 3; j++) {
        double c[3];
        Fdual(s.x, t, s.ode_tol, j, c);
        for (int i = 0; i < 3; i++) J[i][j] = c[i];
    }
    for (int k = 0; k < NP; k++) Fdual(s.x, t, s.ode_tol, 3 + k, dFth[k]);
    const double dLdM = -(t.M - Mobs) / (sM * sM), dLdR = -(s.R - Robs) / (sR * sR);
    for (int k = 0; k < NP; k++) {
        double A[3][3], b[3] = {-dFth[k][0], -dFth[k][1], -dFth[k][2]}, dx[3];
        for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++) A[i][j] = J[i][j];
        solve3(A, b, dx);
        g[k] = (k == 0 ? dLdM : 0.0) + dLdR * dx[0] / RE;
    }
}

// Stage B domain-check points (plan §6, §3): B1 Rice's median, B2 on the R_obs ridge with Ice VII above 300 K, B3
// Ice X; a planet whose hydrosphere ends in Ice VI (f_water 0.01); near each face of the simplex (1e-3)
std::vector<Theta> points() {
    const double r = 0.307 / (0.307 + 0.624);
    return {{1.039, 0.307, 0.624}, {1.039, 0.47, 0.368}, {1.039, 0.10, 0.45}, {1.039, r * 0.99, (1 - r) * 0.99},
            {1.039, r * 0.999, (1 - r) * 0.999}, {1.039, 1e-3, 1 - 0.069 - 1e-3}, {1.039, 1 - 0.069 - 1e-3, 1e-3}};
}
const char* point_name(int k) {
    static const char* n[] = {"B1", "B2", "B3", "Ice VI (fw 0.01)", "near fw = 0", "near fc = 0", "near fm = 0"};
    return (k >= 0 && k < 7) ? n[k] : "theta";
}

void set_tol(const std::string& set) {
    if (set == "loose") {
        fit_eps_rel = 1e-9;
        ode_eps_rel1 = 1e-12;
    } else {   // tight (plan §4b; the default of the domain checks)
        fit_eps_rel = 1e-12;
        ode_eps_rel1 = 1e-14;
        ode_eps_rel0 = 1e-9;
        R_eps_rel = 1e-7;
    }
}

#ifdef TIERC_GRAD_COUNTS
long counts_total[8] = {};
void counts_reset() { std::fill(std::begin(tierc_cnt), std::end(tierc_cnt), 0L); }
void counts_add() { for (int i = 0; i < 8; i++) counts_total[i] += tierc_cnt[i]; }
#else
void counts_reset() {}
void counts_add() {}
#endif

double rel(double a, double b) { return a == b ? 0.0 : std::fabs(a - b) / std::fabs(b); }
double nrm(const double* g) { return std::sqrt(g[0] * g[0] + g[1] * g[1] + g[2] * g[2]); }
double dist(const double* a, const double* b) { return std::sqrt((a[0] - b[0]) * (a[0] - b[0]) + (a[1] - b[1]) * (a[1] - b[1]) + (a[2] - b[2]) * (a[2] - b[2])); }
bool inside(const Theta& t) { return t.M > 0 && t.fc > 0 && t.fm > 0 && t.fc + t.fm < 1; }

int check_theta(const Theta t, const char* name) {
    counts_reset();
#ifdef TIERC_B_DUAL_ONLY
    const Grad G = log_likelihood_gradient(t, 1);   // dual3 J; the adjoint call is skipped (NaN)
    Grad Gg = G;
    implicit_dual(G.s, t, Gg.g);
    const Grad& A = Gg;
#else
    const Grad G = log_likelihood_gradient(t, 0, true);
    const Grad& A = G;
#endif
    counts_add();
    const Grad Gd = log_likelihood_gradient(t, 1);
    double gi[NP];
    implicit_dual(G.s, t, gi);
    const double n = nrm(A.g);
    std::printf("point %s M %.6g fc %.6g fm %.6g (fw %.6g): ok %d rounds %d ode_tol %.3g fit %.3g R %.15g logL %.15g\n", name, t.M, t.fc, t.fm,
                1 - t.fc - t.fm, G.ok, G.s.rounds, G.s.ode_tol, fit_eps_rel, G.s.R, G.L);
    std::printf("  grad adj3      %.12e %.12e %.12e (finite %d)\n", A.g[0], A.g[1], A.g[2], G.finite);
    std::printf("  grad adj(-lam) %.12e %.12e %.12e  rel %.3g\n", G.g_check[0], G.g_check[1], G.g_check[2], dist(G.g_check, A.g) / n);
    std::printf("  grad dual3     %.12e %.12e %.12e (finite %d)  rel %.3g\n", Gd.g[0], Gd.g[1], Gd.g[2], Gd.finite, dist(Gd.g, A.g) / n);
    std::printf("  grad implicit  %.12e %.12e %.12e  rel %.3g\n", gi[0], gi[1], gi[2], dist(gi, A.g) / n);
    double dj = 0;
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++) dj = std::max(dj, rel(G.J[i][j], Gd.J[i][j]));
    std::printf("  J adj rows vs dual columns: max rel %.3g\n", dj);
    // central differences of log L of the full solve, h-sweep (relative to θ_k); a stencil that would leave the
    // open simplex is skipped
    for (double h : {1e-2, 1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8, 1e-9, 1e-10}) {
        double fd[NP];
        bool ok = true;
        for (int c = 0; c < NP; c++) {
            Theta tp = t, tm = t;
            const double d = h * th(t, c);
            th(tp, c) += d;
            th(tm, c) -= d;
            if (!inside(tp) || !inside(tm)) { ok = false; fd[c] = NAN; continue; }
            counts_reset();
            const double Lp = loglik(tp);
            counts_add();
            counts_reset();
            const double Lm = loglik(tm);
            counts_add();
            fd[c] = (Lp - Lm) / (th(tp, c) - th(tm, c));
        }
        char relbuf[48];
        std::snprintf(relbuf, sizeof relbuf, "%.3g", dist(fd, A.g) / n);
        std::printf("  fd h=%.0e     %.12e %.12e %.12e  rel %s  (per comp %.3g %.3g %.3g)\n", h, fd[0], fd[1], fd[2],
                    ok ? relbuf : "(stencil leaves the simplex)",
                    std::fabs(fd[0] - A.g[0]) / n, std::fabs(fd[1] - A.g[1]) / n, std::fabs(fd[2] - A.g[2]) / n);
    }
    // directional derivatives along 6 random unit directions (in θ scaled by θ), h = 1e-5 at the tight setting (on its
    // plateau), 1e-4 at the loose one
    std::mt19937_64 rng(1000 + int(1e6 * (t.fc + 2 * t.fm)));
    std::normal_distribution<double> nd;
    for (int r = 0; r < 6; r++) {
        double u[NP] = {nd(rng), nd(rng), nd(rng)};
        const double un = nrm(u);
        for (double& v : u) v /= un;
        const double h = ode_eps_rel1 < 1e-13 ? 1e-5 : 1e-4;
        Theta tp = t, tm = t;
        double sc[NP];
        for (int c = 0; c < NP; c++) {
            sc[c] = th(t, c);
            th(tp, c) += h * sc[c] * u[c];
            th(tm, c) -= h * sc[c] * u[c];
        }
        if (!inside(tp) || !inside(tm)) continue;
        counts_reset();
        const double Lp = loglik(tp);
        counts_add();
        counts_reset();
        const double Lm = loglik(tm);
        counts_add();
        double dad = 0, s2 = 0;
        for (int c = 0; c < NP; c++) {
            dad += A.g[c] * sc[c] * u[c];
            s2 += sc[c] * u[c] * sc[c] * u[c];
        }
        const double dfd = (Lp - Lm) / (2 * h);
        std::printf("  dir %d u=(%.3f, %.3f, %.3f): fd %.10e ad %.10e rel %.3g (vs |grad|·|du| %.3g)\n", r, u[0], u[1], u[2], dfd, dad,
                    std::fabs(dfd - dad) / std::fabs(dad), std::fabs(dfd - dad) / (n * std::sqrt(s2)));
    }
#ifdef TIERC_GRAD_COUNTS
    std::printf("  counts (all solves of this point): evolve badfunc %ld, layer non-finite retry %ld, fixed-step badfunc %ld, stage density non-finite %ld, extrap inside-out %ld, extrap outside-in %ld\n",
                counts_total[0], counts_total[1], counts_total[2], counts_total[3], counts_total[4], counts_total[5]);
#endif
    std::fflush(stdout);
    return 0;
}

int check(int k) { return check_theta(points().at(k), point_name(k)); }

double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
double median(std::vector<double> v) {
    std::sort(v.begin(), v.end());
    return v.size() % 2 ? v[v.size() / 2] : 0.5 * (v[v.size() / 2 - 1] + v[v.size() / 2]);
}

int timing(int k, int n) {
    const Theta t = points().at(k);
    std::vector<double> tp, tg, tg1, tfd, tpart[4];
    volatile double sink = 0;
    for (int r = 0; r < n; r++) {
        double t0 = now();
        sink = sink + loglik(t);
        tp.push_back(now() - t0);
        t0 = now();
        Grad G = log_likelihood_gradient(t, 0);
        sink = sink + G.g[0];
        tg.push_back(now() - t0);
        t0 = now();
        Grad G1 = log_likelihood_gradient(t, 1);
        sink = sink + G1.g[0];
        tg1.push_back(now() - t0);
        // parts at x*: one shot<double>, one shot<dual>, one shot_residual_adj
        const Solve& s = G.s;
        t0 = now();
        double F[3];
        shot_residual<double>(s.x[0], s.x[1], s.x[2], t.M, t.fc, t.fm, Tsurf, P_surface, s.ode_tol, F);
        tpart[0].push_back(now() - t0);
        t0 = now();
        double c[3];
        Fdual(s.x, t, s.ode_tol, 0, c);
        tpart[1].push_back(now() - t0);
        t0 = now();
        const double w[3] = {1, 0, 0};
        double gx[3], gth[NP];
        bool fn = true;
        shot_adj(s, t, w, gx, gth, fn);
        tpart[2].push_back(now() - t0);
        // centred-difference gradient: 6 full solves (h = 1e-4 relative)
        t0 = now();
        for (int cpt = 0; cpt < NP; cpt++) {
            Theta a = t, b = t;
            const double d = 1e-4 * th(t, cpt);
            th(a, cpt) += d;
            th(b, cpt) -= d;
            sink = sink + (loglik(a) - loglik(b)) / (2 * d);
        }
        tfd.push_back(now() - t0);
    }
    const double P = median(tp), Gm = median(tg), G1 = median(tg1), FD = median(tfd);
    std::printf("point %d (M %.4g fc %.4g fm %.4g; fit %.0e ODE %.0e), %d runs, medians: T_primal %.3f s, T_grad(adj3) %.3f s (ratio %.2f), T_grad(dual3+adj) %.3f s (ratio %.2f), FD gradient %.3f s (ratio %.2f)\n",
                k, t.M, t.fc, t.fm, fit_eps_rel, ode_eps_rel1, n, P, Gm, Gm / P, G1, G1 / P, FD, FD / P);
    std::printf("  at x*: shot<double> %.4f s, shot<dual> %.4f s (%.2fx), shot_residual_adj %.4f s (%.2fx)\n", median(tpart[0]), median(tpart[1]),
                median(tpart[1]) / median(tpart[0]), median(tpart[2]), median(tpart[2]) / median(tpart[0]));
    std::printf("  runs T_primal:");
    for (double v : tp) std::printf(" %.3f", v);
    std::printf("\n  runs T_grad:");
    for (double v : tg) std::printf(" %.3f", v);
    std::printf("\n");
    return 0;
}

}  // namespace

#ifndef TIERC_GRAD_NO_MAIN   // study/tierC/infer (infer_B) includes this file for its solve and gradient
int main(int argc, char** argv) {
    const std::string mode = argc > 1 ? argv[1] : "";
    gsl_set_error_handler_off();
    if (mode == "check" && argc > 2) {
        set_tol(argc > 3 ? argv[3] : "tight");
        return check(std::atoi(argv[2]));
    }
    if (mode == "checkat" && argc > 4) {
        set_tol(argc > 5 ? argv[5] : "tight");
        return check_theta({std::atof(argv[2]), std::atof(argv[3]), std::atof(argv[4])}, "theta");
    }
    if (mode == "time" && argc > 3) {
        set_tol(argc > 4 ? argv[4] : "loose");
        return timing(std::atoi(argv[2]), std::atoi(argv[3]));
    }
    std::fprintf(stderr, "usage: %s check <k> [tight|loose] | checkat M fc fm [tight|loose] | time <k> <n> [tight|loose]\n", argv[0]);
    return 1;
}
#endif
