// tierC_check — Tier C whole-model checks on the extracted MAGRATHEA functions (experimenter code,
// study/tierC; references ~/Downloads/Magrathea and links GSL, never part of a snapshot).
//
//   tierC_check equiv   (a) MAGRATHEA's own fitting_method and (b) MAGRATHEA's Rloop (round 1) followed by
//                       a copy of fitting_method's round 2 (GSL hybrids, same control flow) on the extracted
//                       shot_residual<double>, at the nominal points of spec D6 and their 3x3
//                       neighbourhoods; compares R, Pc, Tc, R_core, and F at the last trial point.
//   tierC_check q6      dual<double> through shot_residual at x*: dF/dtheta against central differences
//                       of shot_residual<double> (h = 1e-4, 1e-6 relative), J = dF/dx, and dR/dtheta by
//                       the implicit-function rule against central differences of the full solve.
//   tierC_counts counts (instrumented build) brief section 8 counts at theta and theta +- h, h = 1e-4, 1e-6
//                       relative in M and in fc: the full solve, the final shot, and the shot at fixed x*.
// Run from the MAGRATHEA root (it opens ./tabulated/ at static initialisation).
#include "define.h"
#include "EOS.h"
#include "EOSlist.h"
#include "phase.h"
#include "hydro.h"
#include "compfind.h"
#ifdef TIERC_COUNTS
#include "golden.h"
#endif

#include <aad/aad.hpp>
#include "src/forward/tierC/shot_residual.hpp"

#include <cstdio>
#include <cstring>
#include <string>
#include <vector>

extern double P_surface;
extern vector<double> ave_rho;

namespace {

constexpr double Tsurf = 300.0;

struct Theta {
    double M, fc;
};

vector<double> masses(Theta t) { return {t.fc * t.M, (1.0 - t.fc) * t.M, 0, 0}; }
vector<double> tgap() { return {0, 0, 0, Tsurf}; }
vector<PhaseDgm> comp() { return {core, mant, water, atm}; }

struct Solve {
    bool ok = false;
    double R = 0, Rcore = 0, x[3] = {0, 0, 0};   // x = last evaluated (Rp, Pc, Tc)
    int hybrid_iter = 0, fevals = 0, rounds = 0;
};

// ---- (a) MAGRATHEA's own solver ----------------------------------------------------------------
Solve solve_magrathea(Theta t) {
    Solve s;
    vector<PhaseDgm> C = comp();
    hydro* h = fitting_method(C, masses(t), tgap(), ave_rho, P_surface, false);
    if (!h) return s;
    vector<double> Rs = h->getRs();
    s.ok = true;
    s.R = Rs.back();
    s.Rcore = Rs[0];
    s.x[0] = h->totalR();
    s.x[1] = h->getP(0);
    s.x[2] = h->getT(0);
    delete h;
    return s;
}

// ---- (b) Rloop + fitting_method's round 2 on the extracted shot_residual<double> ----------------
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

// R_core: the outside-in mantle integration of shot_residual at x, as MAGRATHEA sets R_Comp[0]
double rcore_extracted(Theta t, const double* x, double ode_tol) {
    const double Mc = t.fc * t.M, Mm = (1.0 - t.fc) * t.M, Mtot = (Mc + Mm) * ME;
    double Mfit = 0.2 * Mtot;
    if (std::fabs(Mc * ME - Mfit) / Mtot < 1E-4 && Mm * ME > 5E-4 * Mtot) Mfit = Mfit + 2E-4 * Mtot;
    const double yo[3] = {x[0], P_surface, Tsurf};
    const int ph = magrathea_find_phase(1, P_surface, Tsurf);
    const double rs = eos_density(P_surface, Tsurf, -1.0, ph);
#ifdef TIERC_FAITHFUL   // the 58b9137 headers: one output array of 8
    double out[8];
    integrate_layer(Mtot - Mtot, yo, P_surface * std::pow(x[0], 4.0) / (1000 * G * Mtot), rs, std::min(Mtot - Mfit, Mm * ME), Mtot, 1E15,
                    ode_tol, -1, 1, ph, out);
#else
    double out[4], ctl[4];
    integrate_layer(Mtot - Mtot, yo, P_surface * std::pow(x[0], 4.0) / (1000 * G * Mtot), rs, std::min(Mtot - Mfit, Mm * ME), Mtot, 1E15,
                    ode_tol, -1, 1, ph, out, ctl);
#endif
    return out[1];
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
            s.R = par.xlast[0] * (1 / RE);   // getRs(): rb.back() * (1/RE)
            s.Rcore = rcore_extracted(t, par.xlast, par.ode_tol) * (1 / RE);
            s.fevals = par.evals;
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

// MAGRATHEA's F at x (fitting_error on the unmodified code)
bool F_magrathea(Theta t, const double* xv, double tol, double* F) {
    vector<double> Mc = masses(t);
    const double Mtot = accumulate(Mc.begin(), Mc.end(), 0.0) * ME;
    double Mfit = 0.2 * Mtot;
    if (std::fabs(Mc[0] * ME - Mfit) / Mtot < 1E-4 && Mc[1] * ME > 5E-4 * Mtot) Mfit += 0 * ME + 2E-4 * Mtot;
    struct loop_params par = {{Mfit, tol, P_surface}, comp(), Mc, tgap(), false, NULL};
    gsl_vector* x = gsl_vector_alloc(3);
    gsl_vector* f = gsl_vector_alloc(3);
    for (int i = 0; i < 3; i++) gsl_vector_set(x, i, xv[i]);
    const int st = fitting_error(x, &par, f);
    for (int i = 0; i < 3; i++) F[i] = gsl_vector_get(f, i);
    gsl_vector_free(x);
    gsl_vector_free(f);
    delete par.model;
    return st == GSL_SUCCESS;
}

double rel(double a, double b) { return a == b ? 0.0 : std::fabs(a - b) / std::fabs(b); }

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

// ------------------------------------------------------------------------------------------------
int equiv() {
    tight();
    std::printf("# (a) MAGRATHEA fitting_method vs (b) Rloop + hybrids on shot_residual<double>; fit_eps_rel 1e-9, ode_eps_rel1 1e-12\n");
    std::printf("# %-8s %-6s %-22s %-10s %-10s %-10s %-10s %-10s %s\n", "M", "fc", "R_a (R_earth)", "dR", "dPc", "dTc", "dRcore", "dF(x_a)",
                "iters/evals/rounds");
    double worst = 0;
    int bitwise = 0, n = 0;
    for (Theta t : points()) {
        const Solve a = solve_magrathea(t);
        const Solve b = solve_extracted(t);
        double Fa[3], Fb[3];
        F_magrathea(t, a.x, ode_eps_rel1, Fa);
        shot_residual<double>(a.x[0], a.x[1], a.x[2], t.M, t.fc, Tsurf, P_surface, ode_eps_rel1, Fb);
        double dF = 0;
        for (int i = 0; i < 3; i++) dF = std::max(dF, std::fabs(Fa[i] - Fb[i]));
        const double d[4] = {rel(b.R, a.R), rel(b.x[1], a.x[1]), rel(b.x[2], a.x[2]), rel(b.Rcore, a.Rcore)};
        n++;
        bitwise += (d[0] == 0 && d[1] == 0 && d[2] == 0 && d[3] == 0) ? 1 : 0;
        for (double v : d) worst = std::max(worst, v);
        std::printf("  %-8.6g %-6.4g %.17g %-10.3g %-10.3g %-10.3g %-10.3g %-10.3g %d/%d/%d%s\n", t.M, t.fc, a.R, d[0], d[1], d[2], d[3], dF,
                    b.hybrid_iter, b.fevals, b.rounds, (a.ok && b.ok) ? "" : "  FAILED");
    }
    std::printf("# %d/%d points bitwise identical (R, Pc, Tc, R_core); max relative difference %.3g\n", bitwise, n, worst);
    return 0;
}

// ------------------------------------------------------------------------------------------------
using D = aad::dual<double>;

void Fdual(const double* x, Theta t, int seed, double* F, double* dF) {   // seed: 0-2 x, 3 M, 4 fc
    D in[5] = {D(x[0]), D(x[1]), D(x[2]), D(t.M), D(t.fc)};
    in[seed].d = 1.0;
    D Fd[3];
    shot_residual<D>(in[0], in[1], in[2], in[3], in[4], D(Tsurf), D(P_surface), D(ode_eps_rel1), Fd);
    for (int i = 0; i < 3; i++) {
        F[i] = Fd[i].v;
        dF[i] = Fd[i].d;
    }
}

void Fdouble(const double* x, Theta t, double (&F)[3]) {
    shot_residual<double>(x[0], x[1], x[2], t.M, t.fc, Tsurf, P_surface, ode_eps_rel1, F);
}

// 3x3 solve by Cramer's rule (J is well conditioned enough for a check)
void solve3(const double J[3][3], const double* b, double* x) {
    auto det = [](const double A[3][3]) {
        return A[0][0] * (A[1][1] * A[2][2] - A[1][2] * A[2][1]) - A[0][1] * (A[1][0] * A[2][2] - A[1][2] * A[2][0])
             + A[0][2] * (A[1][0] * A[2][1] - A[1][1] * A[2][0]);
    };
    const double d = det(J);
    for (int c = 0; c < 3; c++) {
        double A[3][3];
        for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++) A[i][j] = j == c ? b[i] : J[i][j];
        x[c] = det(A) / d;
    }
}

int q6() {
    tight();
    for (Theta t : {Theta{1.0, 0.325}, Theta{1.039, 0.30}}) {
        const Solve s = solve_extracted(t);
        std::printf("# point M=%g fc=%g: R = %.17g R_earth, x* = (%.17g, %.17g, %.17g)\n", t.M, t.fc, s.R, s.x[0], s.x[1], s.x[2]);
        double F0[3], J[3][3], dFth[2][3], tmp[3];
        for (int j = 0; j < 3; j++) {
            Fdual(s.x, t, j, F0, tmp);
            for (int i = 0; i < 3; i++) J[i][j] = tmp[i];
        }
        for (int j = 0; j < 2; j++) Fdual(s.x, t, 3 + j, F0, dFth[j]);
        double Fv[3];
        Fdouble(s.x, t, Fv);
        std::printf("  F(x*) = (%.3g, %.3g, %.3g); dual value bitwise equal to double: %s\n", Fv[0], Fv[1], Fv[2],
                    (Fv[0] == F0[0] && Fv[1] == F0[1] && Fv[2] == F0[2]) ? "yes" : "NO");
        const char* pname[2] = {"M", "fc"};
        for (int j = 0; j < 2; j++) {
            std::printf("  dF/d%-2s dual = (% .10e, % .10e, % .10e)\n", pname[j], dFth[j][0], dFth[j][1], dFth[j][2]);
            for (double hr : {1e-4, 1e-5, 1e-6, 1e-7}) {
                Theta tp = t, tm = t;
                const double h = hr * (j == 0 ? t.M : t.fc);
                if (j == 0) { tp.M += h; tm.M -= h; } else { tp.fc += h; tm.fc -= h; }
                double Fp[3], Fm[3], cd[3], err = 0;
                Fdouble(s.x, tp, Fp);
                Fdouble(s.x, tm, Fm);
                for (int i = 0; i < 3; i++) {
                    cd[i] = (Fp[i] - Fm[i]) / ((j == 0 ? tp.M - tm.M : tp.fc - tm.fc));
                    err = std::max(err, std::fabs(cd[i] - dFth[j][i]) / std::max(1e-300, std::fabs(dFth[j][i])));
                }
                std::printf("    h=%.0e central   = (% .10e, % .10e, % .10e)  max rel diff %.2e\n", hr, cd[0], cd[1], cd[2], err);
            }
        }
        for (int j = 0; j < 3; j++) {
            std::printf("  dF/dx%d dual = (% .10e, % .10e, % .10e)\n", j, J[0][j], J[1][j], J[2][j]);
            for (double hr : {1e-6, 1e-8}) {
                double xp[3] = {s.x[0], s.x[1], s.x[2]}, xm[3] = {s.x[0], s.x[1], s.x[2]};
                const double h = hr * s.x[j];
                xp[j] += h;
                xm[j] -= h;
                double Fp[3], Fm[3], err = 0, cd[3];
                Fdouble(xp, t, Fp);
                Fdouble(xm, t, Fm);
                for (int i = 0; i < 3; i++) {
                    cd[i] = (Fp[i] - Fm[i]) / (xp[j] - xm[j]);
                    err = std::max(err, std::fabs(cd[i] - J[i][j]) / std::max(1e-300, std::fabs(J[i][j])));
                }
                std::printf("    h=%.0e central   = (% .10e, % .10e, % .10e)  max rel diff %.2e\n", hr, cd[0], cd[1], cd[2], err);
            }
        }
        // implicit-function rule: dx/dtheta = -J^-1 dF/dtheta
        for (int j = 0; j < 2; j++) {
            double b[3] = {-dFth[j][0], -dFth[j][1], -dFth[j][2]}, dx[3];
            solve3(J, b, dx);
            const double dR = dx[0] * (1 / RE);
            std::printf("  dR/d%-2s implicit (dual) = %.12f\n", pname[j], dR);
            for (double hr : {1e-4, 1e-5, 1e-6}) {
                Theta tp = t, tm = t;
                const double h = hr * (j == 0 ? t.M : t.fc);
                if (j == 0) { tp.M += h; tm.M -= h; } else { tp.fc += h; tm.fc -= h; }
                const Solve sp = solve_extracted(tp), sm = solve_extracted(tm);
                const double cd = (sp.R - sm.R) / (j == 0 ? tp.M - tm.M : tp.fc - tm.fc);
                std::printf("    h=%.0e central of the full solve = %.12f  rel diff %.2e\n", hr, cd, std::fabs(cd - dR) / std::fabs(dR));
            }
        }
    }
    return 0;
}

// ------------------------------------------------------------------------------------------------
#ifdef TIERC_COUNTS
struct Counts {
    GoldenCounts c;
    double R;
};
GoldenCounts diff(const GoldenCounts& a, const GoldenCounts& b) {
    GoldenCounts d;
    const long* pa = &a.density_calls;
    const long* pb = &b.density_calls;
    long* pd = &d.density_calls;
    for (size_t i = 0; i < sizeof(GoldenCounts) / sizeof(long); i++) pd[i] = pa[i] - pb[i];
    return d;
}
void print_counts(const char* tag, const GoldenCounts& c, double R) {
    std::printf("  %-26s R=%.15f fit_evals=%ld evolve=%ld ok=%ld rej=%ld fixed=%ld/%ld switch=%ld rhs=%ld dens=%ld newton=%ld press=%ld deriv=%ld debye=%ld\n", tag, R,
                c.fit_evals, c.evolve_calls, c.evolve_ok, c.rejected, c.fixed_ok, c.fixed_calls, c.phase_switch, c.rhs, c.density_calls,
                c.newton_iter, c.press, c.deriv_central, c.debye);
}
bool same_steps(const GoldenCounts& a, const GoldenCounts& b) {
    return a.evolve_calls == b.evolve_calls && a.evolve_ok == b.evolve_ok && a.rejected == b.rejected && a.fixed_calls == b.fixed_calls
        && a.fixed_ok == b.fixed_ok && a.phase_switch == b.phase_switch && a.rhs == b.rhs;
}

int counts() {
    tight();
    for (Theta t : {Theta{1.0, 0.325}, Theta{1.039, 0.30}}) {
        std::printf("# point M=%g fc=%g\n", t.M, t.fc);
        GoldenCounts c0 = gcount;
        const Solve s = solve_magrathea(t);
        GoldenCounts full = diff(gcount, c0);
        print_counts("full solve", full, s.R);
        double F[3];
        c0 = gcount;
        F_magrathea(t, s.x, ode_eps_rel1, F);
        const GoldenCounts shot = diff(gcount, c0);
        print_counts("final shot F(x*)", shot, s.R);
        const char* pname[2] = {"M", "fc"};
        for (int j = 0; j < 2; j++)
            for (double hr : {1e-4, 1e-6}) {
                double Rpm[2];
                GoldenCounts shots[2];
                for (int sg = 0; sg < 2; sg++) {
                    Theta tt = t;
                    const double h = (sg == 0 ? 1 : -1) * hr * (j == 0 ? t.M : t.fc);
                    if (j == 0) tt.M += h; else tt.fc += h;
                    char tag[64];
                    std::snprintf(tag, sizeof tag, "full solve %s%+.0e", pname[j], (sg == 0 ? 1 : -1) * hr);
                    c0 = gcount;
                    const Solve sp = solve_magrathea(tt);
                    print_counts(tag, diff(gcount, c0), sp.R);
                    Rpm[sg] = sp.R;
                    std::snprintf(tag, sizeof tag, "shot at x*, %s%+.0e", pname[j], (sg == 0 ? 1 : -1) * hr);
                    c0 = gcount;
                    F_magrathea(tt, s.x, ode_eps_rel1, F);
                    shots[sg] = diff(gcount, c0);
                    print_counts(tag, shots[sg], sp.R);
                }
                const double dth = 2 * hr * (j == 0 ? t.M : t.fc);
                std::printf("    dR/d%s central (h=%.0e) = %.12f; step counts of the shot at x* %s inside the stencil\n", pname[j], hr,
                            (Rpm[0] - Rpm[1]) / dth, (same_steps(shots[0], shot) && same_steps(shots[1], shot)) ? "unchanged" : "CHANGE");
            }
    }
    return 0;
}
#endif

}  // namespace

int main(int argc, char** argv) {
    gsl_set_error_handler_off();
    const std::string mode = argc > 1 ? argv[1] : "equiv";
    if (mode == "equiv") return equiv();
    if (mode == "q6") return q6();
#ifdef TIERC_COUNTS
    if (mode == "counts") return counts();
#endif
    std::fprintf(stderr, "usage: %s equiv|q6|counts\n", argv[0]);
    return 2;
}
