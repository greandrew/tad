// tierC_grad — the experimenter's log_likelihood_gradient(θ) for Tier C Stage A (brief §6, spec §1):
// the Mode 8 objective log L(θ) and its gradient, θ = (M, f_core), in one call, with the gradient from
// the installed (agent-written) reverse-mode adjoints shot_residual_adj and mode8_loglik_adj.
// Experimenter code (study/tierC; links MAGRATHEA and GSL, never part of a snapshot).
//
//   1. x* = (Rp, Pc, Tc): MAGRATHEA's Rloop (round 1, Brent, on MAGRATHEA's own code) then fitting_method's
//      round 2 (GSL hybrids, same control flow) on shot_residual<double>, fit 1e-9, ODE 1e-12 (spec D6).
//   2. log L = mode8_loglik(M, R = Rp/RE); mode8_loglik_adj seeded with 1 gives ∂logL/∂M (direct) and
//      ∂logL/∂R. J = ∂F/∂x at x*: three dual<double> tangents of shot_residual give the columns ∂F/∂x_j
//      (mode "dual3", the default: a dual shot costs 1.9 primal shots, a shot_residual_adj call 10), or
//      three shot_residual_adj calls seeded with the unit vectors e_i give the rows ∂F_i/∂(Rp, Pc, Tc, M, fc)
//      (mode "adj3": everything from the agents' adjoints; the two J agree to 1.5e-14).
//   3. Jᵀλ = (∂logL/∂R / RE, 0, 0); ∇θ log L = ∂logL/∂M·e_M − λᵀ ∂F/∂θ. In "adj3" λᵀ∂F/∂θ is the λ-combination of
//      the three rows; in "dual3" (and as a check in "adj3") it is one more shot_residual_adj call with the
//      F outputs seeded with −λ.
//
//   tierC_grad check <k>   validation at D6 point k (0-17): AD gradient vs central differences of log L
//                          of the full solve (h-sweep), vs the dual/implicit gradient, and along 5 random
//                          directions; event counts (instrumented build) and finiteness of every adjoint
//   tierC_grad time <k> <n> timing at D6 point k, n repeats: full solve, objective + gradient (adj3, dual3),
//                          centred-difference gradient (4 solves)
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
#include "src/adjoint/shot_residual_adj.hpp"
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

constexpr double Tsurf = 300.0;
// Mode 8 observations: TRAPPIST-1 f (MAGRATHEA's Mode 8 example priors)
constexpr double Mobs = 1.039, sM = 0.031, Robs = 1.045, sR = 0.013;

struct Theta {
    double M, fc;
};

vector<double> masses(Theta t) { return {t.fc * t.M, (1.0 - t.fc) * t.M, 0, 0}; }
vector<double> tgap() { return {0, 0, 0, Tsurf}; }
vector<PhaseDgm> comp() { return {core, mant, water, atm}; }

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
    shot_residual<double>(p->xlast[0], p->xlast[1], p->xlast[2], p->t.M, p->t.fc, Tsurf, P_surface, p->ode_tol, F);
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
    double L = NAN, g[2] = {NAN, NAN}, g_check[2] = {NAN, NAN};   // g_check: the −λ-seeded adjoint call (adj3)
    double J[3][3] = {}, lambda[3] = {};
    Solve s;
};

bool fin(double v) { return std::isfinite(v); }

// one shot_residual_adj call at (x*, θ) with the F outputs seeded with w; returns the input adjoints
void shot_adj(const Solve& s, Theta t, const double w[3], double gx[3], double gth[2], bool& finite) {
    aad::ad<double> Rp(s.x[0]), Pc(s.x[1]), Tc(s.x[2]), M(t.M), fc(t.fc);
    aad::ad<double> F[3];
    for (int i = 0; i < 3; i++) F[i].a = w[i];
    shot_residual_adj<double>(Rp, Pc, Tc, M, fc, Tsurf, P_surface, ode_eps_rel1, F);
    gx[0] = Rp.a;
    gx[1] = Pc.a;
    gx[2] = Tc.a;
    gth[0] = M.a;
    gth[1] = fc.a;
    for (int i = 0; i < 3; i++) finite = finite && fin(gx[i]) && fin(F[i].v) && F[i].a == 0.0;
    finite = finite && fin(gth[0]) && fin(gth[1]);
}

using D = aad::dual<double>;
void Fdual(const double* x, Theta t, int seed, double* dF) {   // seed: 0-2 x, 3 M, 4 fc
    D in[5] = {D(x[0]), D(x[1]), D(x[2]), D(t.M), D(t.fc)};
    in[seed].d = 1.0;
    D Fd[3];
    shot_residual<D>(in[0], in[1], in[2], in[3], in[4], D(Tsurf), D(P_surface), D(ode_eps_rel1), Fd);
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
    double dFth[3][2] = {};
    if (mode == 0) {
        for (int i = 0; i < 3; i++) {   // row i of [∂F/∂x | ∂F/∂θ]
            const double w[3] = {i == 0 ? 1.0 : 0.0, i == 1 ? 1.0 : 0.0, i == 2 ? 1.0 : 0.0};
            shot_adj(G.s, t, w, G.J[i], dFth[i], G.finite);
        }
    } else {
        for (int j = 0; j < 3; j++) {   // column j of ∂F/∂x
            double c[3];
            Fdual(G.s.x, t, j, c);
            for (int i = 0; i < 3; i++) G.J[i][j] = c[i];
        }
    }
    // Jᵀ λ = ∂logL/∂x = (∂logL/∂R / RE, 0, 0)
    double A[3][3], b[3] = {gR / RE, 0, 0};
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++) A[i][j] = G.J[j][i];
    solve3(A, b, G.lambda);
    if (mode == 0) {
        for (int k = 0; k < 2; k++) {
            double v = 0;
            for (int i = 0; i < 3; i++) v += G.lambda[i] * dFth[i][k];
            G.g[k] = (k == 0 ? gM_direct : 0.0) - v;
        }
    }
    if (mode == 1 || check) {
        const double w[3] = {-G.lambda[0], -G.lambda[1], -G.lambda[2]};
        double gx[3], gth[2];
        shot_adj(G.s, t, w, gx, gth, G.finite);
        double* dst = mode == 1 ? G.g : G.g_check;
        dst[0] = gM_direct + gth[0];
        dst[1] = gth[1];
    }
    for (double v : G.g) G.finite = G.finite && fin(v);
    G.ok = true;
    return G;
}

// the dual/implicit gradient (tierC_check q6's route): dR/dθ = −(J⁻¹ ∂F/∂θ)_0 / RE, all by dual tangents
void implicit_dual(const Solve& s, Theta t, double g[2]) {
    double J[3][3], dFth[2][3];
    for (int j = 0; j < 3; j++) {
        double c[3];
        Fdual(s.x, t, j, c);
        for (int i = 0; i < 3; i++) J[i][j] = c[i];
    }
    for (int k = 0; k < 2; k++) Fdual(s.x, t, 3 + k, dFth[k]);
    const double dLdM = -(t.M - Mobs) / (sM * sM), dLdR = -(s.R - Robs) / (sR * sR);
    for (int k = 0; k < 2; k++) {
        double A[3][3], b[3] = {-dFth[k][0], -dFth[k][1], -dFth[k][2]}, dx[3];
        for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++) A[i][j] = J[i][j];
        solve3(A, b, dx);
        g[k] = (k == 0 ? dLdM : 0.0) + dLdR * dx[0] / RE;
    }
}

std::vector<Theta> points() {
    std::vector<Theta> p;
    for (Theta c : {Theta{1.0, 0.325}, Theta{1.039, 0.30}})
        for (int a = -1; a <= 1; a++)
            for (int b = -1; b <= 1; b++) p.push_back({c.M * (1 + 0.05 * a), c.fc + 0.03 * b});
    return p;
}

void tight() {
    fit_eps_rel = 1e-9;
    ode_eps_rel1 = 1e-12;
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
double nrm(const double g[2]) { return std::hypot(g[0], g[1]); }

int check(int k) {
    tight();
    const Theta t = points().at(k);
    counts_reset();
    const Grad G = log_likelihood_gradient(t, 0, true);
    counts_add();
    const long solve_counts_first = 0;
    (void)solve_counts_first;
    const Grad Gd = log_likelihood_gradient(t, 1);
    double gi[2];
    implicit_dual(G.s, t, gi);
    const double n = nrm(G.g);
    std::printf("point %d M %.6g fc %.6g: ok %d rounds %d ode_tol %.3g R %.15g logL %.15g\n", k, t.M, t.fc, G.ok, G.s.rounds, G.s.ode_tol, G.s.R, G.L);
    std::printf("  grad adj3      %.12e %.12e (finite %d)\n", G.g[0], G.g[1], G.finite);
    std::printf("  grad adj(-lam) %.12e %.12e  rel %.3g\n", G.g_check[0], G.g_check[1], std::hypot(G.g_check[0] - G.g[0], G.g_check[1] - G.g[1]) / n);
    std::printf("  grad dual3     %.12e %.12e (finite %d)  rel %.3g\n", Gd.g[0], Gd.g[1], Gd.finite, std::hypot(Gd.g[0] - G.g[0], Gd.g[1] - G.g[1]) / n);
    std::printf("  grad implicit  %.12e %.12e  rel %.3g\n", gi[0], gi[1], std::hypot(gi[0] - G.g[0], gi[1] - G.g[1]) / n);
    // J from adjoint rows vs dual columns
    double dj = 0;
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++) dj = std::max(dj, rel(G.J[i][j], Gd.J[i][j]));
    std::printf("  J adj rows vs dual columns: max rel %.3g\n", dj);
    // central differences of log L of the full solve, h-sweep (relative to θ_k)
    for (double h : {1e-2, 1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8}) {
        double fd[2];
        for (int c = 0; c < 2; c++) {
            Theta tp = t, tm = t;
            const double d = h * (c == 0 ? t.M : t.fc);
            if (c == 0) { tp.M += d; tm.M -= d; } else { tp.fc += d; tm.fc -= d; }
            counts_reset();
            const double Lp = loglik(tp);
            counts_add();
            counts_reset();
            const double Lm = loglik(tm);
            counts_add();
            fd[c] = (Lp - Lm) / (c == 0 ? tp.M - tm.M : tp.fc - tm.fc);
        }
        std::printf("  fd h=%.0e     %.12e %.12e  rel %.3g  (per comp %.3g %.3g)\n", h, fd[0], fd[1], std::hypot(fd[0] - G.g[0], fd[1] - G.g[1]) / n,
                    std::fabs(fd[0] - G.g[0]) / n, std::fabs(fd[1] - G.g[1]) / n);
    }
    // directional derivatives along 5 random unit directions (in θ scaled by θ), h = 1e-4
    std::mt19937_64 rng(1000 + k);
    std::normal_distribution<double> nd;
    for (int r = 0; r < 5; r++) {
        double u[2] = {nd(rng), nd(rng)};
        const double un = std::hypot(u[0], u[1]);
        u[0] /= un;
        u[1] /= un;
        const double s[2] = {t.M, t.fc}, h = 1e-4;
        Theta tp{t.M + h * s[0] * u[0], t.fc + h * s[1] * u[1]}, tm{t.M - h * s[0] * u[0], t.fc - h * s[1] * u[1]};
        counts_reset();
        const double Lp = loglik(tp);
        counts_add();
        counts_reset();
        const double Lm = loglik(tm);
        counts_add();
        const double dfd = (Lp - Lm) / (2 * h), dad = G.g[0] * s[0] * u[0] + G.g[1] * s[1] * u[1];
        const double scale = n * std::hypot(s[0] * u[0], s[1] * u[1]);
        std::printf("  dir %d u=(%.3f, %.3f): fd %.10e ad %.10e rel %.3g (vs |grad|·|du| %.3g)\n", r, u[0], u[1], dfd, dad, std::fabs(dfd - dad) / std::fabs(dad),
                    std::fabs(dfd - dad) / scale);
    }
#ifdef TIERC_GRAD_COUNTS
    std::printf("  counts (all solves of this point): evolve badfunc %ld, layer non-finite retry %ld, fixed-step badfunc %ld, stage density non-finite %ld, extrap inside-out %ld, extrap outside-in %ld\n",
                counts_total[0], counts_total[1], counts_total[2], counts_total[3], counts_total[4], counts_total[5]);
#endif
    return 0;
}

double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
double median(std::vector<double> v) {
    std::sort(v.begin(), v.end());
    return v.size() % 2 ? v[v.size() / 2] : 0.5 * (v[v.size() / 2 - 1] + v[v.size() / 2]);
}

int timing(int k, int n) {
    tight();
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
        shot_residual<double>(s.x[0], s.x[1], s.x[2], t.M, t.fc, Tsurf, P_surface, ode_eps_rel1, F);
        tpart[0].push_back(now() - t0);
        t0 = now();
        double c[3];
        Fdual(s.x, t, 0, c);
        tpart[1].push_back(now() - t0);
        t0 = now();
        const double w[3] = {1, 0, 0};
        double gx[3], gth[2];
        bool fn = true;
        shot_adj(s, t, w, gx, gth, fn);
        tpart[2].push_back(now() - t0);
        // centred-difference gradient: 4 full solves (h = 1e-4 relative)
        t0 = now();
        for (int cpt = 0; cpt < 2; cpt++) {
            Theta a = t, b = t;
            const double d = 1e-4 * (cpt == 0 ? t.M : t.fc);
            if (cpt == 0) { a.M += d; b.M -= d; } else { a.fc += d; b.fc -= d; }
            sink = sink + (loglik(a) - loglik(b)) / (2 * d);
        }
        tfd.push_back(now() - t0);
    }
    const double P = median(tp), Gm = median(tg), G1 = median(tg1), FD = median(tfd);
    std::printf("point %d (M %.4g fc %.4g), %d runs, medians: T_primal %.3f s, T_grad(adj3) %.3f s (ratio %.2f), T_grad(dual3+adj) %.3f s (ratio %.2f), FD gradient %.3f s (ratio %.2f)\n",
                k, t.M, t.fc, n, P, Gm, Gm / P, G1, G1 / P, FD, FD / P);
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

#ifndef TIERC_GRAD_NO_MAIN   // study/tierC/infer includes this file for its solve and gradient
int main(int argc, char** argv) {
    const std::string mode = argc > 1 ? argv[1] : "";
    if (mode == "check" && argc > 2) return check(std::atoi(argv[2]));
    if (mode == "time" && argc > 3) return timing(std::atoi(argv[2]), std::atoi(argv[3]));
    std::fprintf(stderr, "usage: %s check <k> | time <k> <n>\n", argv[0]);
    return 1;
}
#endif
