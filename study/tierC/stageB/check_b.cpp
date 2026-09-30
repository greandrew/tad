// check_b — Stage B whole-model checks on the extracted MAGRATHEA functions (experimenter code, study/tierC/stageB;
// links the unmodified clone's objects and GSL; never part of a snapshot).
//
//   check_b equiv [loose|tight]   (a) MAGRATHEA's fitting_method and (b) MAGRATHEA's Rloop (round 1) followed by a copy
//                                 of fitting_method's round 2 (GSL hybrids, same control flow) on the extracted
//                                 three-layer shot_residual<double>, at the Stage B points (B1-B3, their 7-point
//                                 stars, near-face points, f_water = 0); compares R, Pc, Tc and F at MAGRATHEA's
//                                 last trial point.
//   check_b solve <set> M fc fm  the extracted solve at theta, prints x*
//   check_b q6 [loose|tight] [B1|B2|B3|all]
//                                 dual<double> through shot_residual at x*: J = dF/dx and dF/dtheta from 6 tangents,
//                                 dR/dtheta by the implicit-function rule, against central differences of the full
//                                 extracted solve at h = 1e-2 ... 1e-8 (relative in M, absolute in fc, fm).
// Configuration (study/tierC_stageB_plan.md §1): core Fe_default, mantle Si_default, hydrosphere water_legacy,
// no atmosphere, 218 K, no temperature jumps, adiabatic, P_surface 1e5 microbar. theta = (M, fc, fm).
// Run from the MAGRATHEA root (it opens ./tabulated/ at static initialisation).
#include "define.h"
#include "EOS.h"
#include "EOSlist.h"
#include "phase.h"
#include "hydro.h"

#include <aad/aad.hpp>
#include "src/forward/tierC/shot_residual.hpp"

#include <chrono>
#include <cstdlib>
#include <cstdio>
#include <cstring>
#include <numeric>
#include <string>
#include <vector>

extern double P_surface;
extern vector<double> ave_rho;

namespace stageb {

constexpr double Tsurf = 218.0;

struct Theta {
    double M, fc, fm;
    const char* tag;
};

vector<double> masses(const Theta& t) { return {t.fc * t.M, t.fm * t.M, (1.0 - t.fc - t.fm) * t.M, 0}; }
vector<double> tgap() { return {0, 0, 0, Tsurf}; }
vector<PhaseDgm> comp() { return {core, mant, water2, atm}; }

struct Solve {
    bool ok = false;
    double R = 0, x[3] = {0, 0, 0};
    int hybrid_iter = 0, fevals = 0, rounds = 0, status = -1;
    double wall = 0;
};

Solve solve_magrathea(const Theta& t) {
    Solve s;
    vector<PhaseDgm> C = comp();
    const auto t0 = std::chrono::steady_clock::now();
    hydro* h = fitting_method(C, masses(t), tgap(), ave_rho, P_surface, false);
    s.wall = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    if (!h) return s;
    s.ok = true;
    s.R = h->getRs().back();
    s.x[0] = h->totalR();
    s.x[1] = h->getP(0);
    s.x[2] = h->getT(0);
    s.status = h->getstatus();
    delete h;
    return s;
}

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

// Rloop + fitting_method's round 2 (control flow copied from fitting_method) on the extracted residual
Solve solve_extracted(const Theta& t) {
    Solve s;
    vector<PhaseDgm> C = comp();
    double Rp, Pc, Tc;
    const auto t0 = std::chrono::steady_clock::now();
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
            s.wall = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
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

// MAGRATHEA's fitting mass (fitting_method, int accumulator included)
double mfit_magrathea(const vector<double>& Mc) {
    const int n = int(Mc.size());
    const double Mtot = std::accumulate(Mc.begin(), Mc.end(), 0.0) * ME;
    double Mfit = 0.2 * Mtot;
    for (int i = 0; i < n; i++) {
        const double Mtemp = std::accumulate(Mc.begin(), Mc.begin() + i + 1, 0.0) * ME;
        if (std::fabs(Mtemp - Mfit) / Mtot < 1E-4) {
            for (int j = i + 1; j < n; j++)
                if (Mc[j] * ME > 5E-4 * Mtot) {
                    Mfit += std::accumulate(Mc.begin() + i + 1, Mc.begin() + j, 0) * ME + 2E-4 * Mtot;
                    break;
                }
            break;
        } else if (Mtemp > Mfit)
            break;
    }
    return Mfit;
}

// MAGRATHEA's F at x (fitting_error on the unmodified code)
bool F_magrathea(const Theta& t, const double* xv, double tol, double* F) {
    vector<double> Mc = masses(t);
    struct loop_params par = {{mfit_magrathea(Mc), tol, P_surface}, comp(), Mc, tgap(), false, NULL};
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
    const Theta nom[3] = {{1.039, 0.307, 0.624, "B1"}, {1.039, 0.47, 0.368, "B2"}, {1.039, 0.10, 0.45, "B3"}};
    for (const Theta& c : nom) {
        p.push_back(c);
        p.push_back({c.M * 1.05, c.fc, c.fm, "M+5%"});
        p.push_back({c.M * 0.95, c.fc, c.fm, "M-5%"});
        p.push_back({c.M, c.fc + 0.03, c.fm, "fc+.03"});
        p.push_back({c.M, c.fc - 0.03, c.fm, "fc-.03"});
        p.push_back({c.M, c.fc, c.fm + 0.03, "fm+.03"});
        p.push_back({c.M, c.fc, c.fm - 0.03, "fm-.03"});
    }
    const double r = 0.307 / (0.307 + 0.624);
    p.push_back({1.039, r * (1 - 1e-3), (1 - r) * (1 - 1e-3), "fw=1e-3"});
    p.push_back({1.039, 1e-3, 1 - 0.069 - 1e-3, "fc=1e-3"});
    p.push_back({1.039, 1 - 0.069 - 1e-3, 1e-3, "fm=1e-3"});
    p.push_back({1.039, 0.30, 1.0 - 0.30, "fw=0"});
    return p;
}

void equiv() {
    std::printf("# (a) MAGRATHEA fitting_method vs (b) Rloop + hybrids on shot_residual<double>; fit_eps_rel %g, ode_eps_rel1 %g, "
                "ode_eps_rel0 %g, R_eps_rel %g; Tsurf %g K, water_legacy\n",
                fit_eps_rel, ode_eps_rel1, ode_eps_rel0, R_eps_rel, Tsurf);
    std::printf("# tag M fc fm | R_a R_b relR relPc relTc | status_a | rounds_b hybr_b fevals_b | maxrel F at x_a | wall_a wall_b\n");
    double mR = 0, mP = 0, mT = 0, mF = 0;
    int bad = 0;
    for (const Theta& t : points()) {
        Solve a = solve_magrathea(t), b = solve_extracted(t);
        double Fa[3] = {NAN, NAN, NAN}, Fb[3] = {NAN, NAN, NAN}, dF = NAN;
        if (a.ok) {
            F_magrathea(t, a.x, ode_eps_rel1, Fa);
            shot_residual<double>(a.x[0], a.x[1], a.x[2], t.M, t.fc, t.fm, Tsurf, P_surface, ode_eps_rel1, Fb);
            dF = 0;
            for (int i = 0; i < 3; i++) dF = std::max(dF, std::fabs(Fa[i] - Fb[i]));
        }
        if (!a.ok || !b.ok) bad++;
        const double rR = rel(b.R, a.R), rP = rel(b.x[1], a.x[1]), rT = rel(b.x[2], a.x[2]);
        if (a.ok && b.ok) {
            mR = std::max(mR, rR);
            mP = std::max(mP, rP);
            mT = std::max(mT, rT);
            mF = std::max(mF, dF);
        }
        std::printf("%-7s %.6g %.6g %.6g | %.15f %.15f %.1e %.1e %.1e | %d | %d %d %d | %.1e | %.2f %.2f\n", t.tag, t.M, t.fc,
                    t.fm, a.R, b.R, rR, rP, rT, a.status, b.rounds, b.hybrid_iter, b.fevals, dF, a.wall, b.wall);
    }
    std::printf("# max relative difference: R %.1e, Pc %.1e, Tc %.1e; max |dF| at MAGRATHEA's x %.1e; failed %d\n", mR, mP, mT,
                mF, bad);
}


// ---- q6: implicit dR/dtheta from dual tangents of shot_residual vs central differences of the full solve ----
void implicit_grad(const Theta& t, const double* x, double ode_tol, double* g) {
    using D = aad::dual<double>;
    double J[3][3], Ft[3][3];
    for (int k = 0; k < 6; k++) {
        D xs[3] = {D(x[0]), D(x[1]), D(x[2])}, th[3] = {D(t.M), D(t.fc), D(t.fm)};
        if (k < 3) xs[k].d = 1.0;
        else th[k - 3].d = 1.0;
        D F[3];
        shot_residual<D>(xs[0], xs[1], xs[2], th[0], th[1], th[2], D(Tsurf), D(P_surface), D(ode_tol), F);
        for (int i = 0; i < 3; i++) (k < 3 ? J[i][k] : Ft[i][k - 3]) = F[i].d;
    }
    // dx/dtheta = -J^{-1} dF/dtheta (Cramer), dR/dtheta = dx0/dtheta / RE
    const double det = J[0][0] * (J[1][1] * J[2][2] - J[1][2] * J[2][1]) - J[0][1] * (J[1][0] * J[2][2] - J[1][2] * J[2][0])
                     + J[0][2] * (J[1][0] * J[2][1] - J[1][1] * J[2][0]);
    for (int k = 0; k < 3; k++) {
        const double b0 = -Ft[0][k], b1 = -Ft[1][k], b2 = -Ft[2][k];
        const double d0 = b0 * (J[1][1] * J[2][2] - J[1][2] * J[2][1]) - J[0][1] * (b1 * J[2][2] - J[1][2] * b2)
                        + J[0][2] * (b1 * J[2][1] - J[1][1] * b2);
        g[k] = d0 / det / RE;
    }
}

void q6(const std::string& which) {
    std::printf("# q6: implicit dR/dtheta (dual through shot_residual at x*) vs central differences of the full extracted solve; "
                "fit %g, ode %g\n", fit_eps_rel, ode_eps_rel1);
    const double hs[7] = {1e-2, 1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8};
    const char* names[3] = {"M", "fc", "fm"};
    for (const Theta& c : points()) {
        const std::string tag = c.tag;
        if (!(tag == "B1" || tag == "B2" || tag == "B3" || tag == "fw=0")) continue;
        if (which != "all" && which != tag) continue;
        Solve s = solve_extracted(c);
        if (!s.ok) {
            std::printf("%s: solve failed\n", c.tag);
            continue;
        }
        double g[3];
        implicit_grad(c, s.x, ode_eps_rel1, g);
        std::printf("%s (%.6g, %.6g, %.6g) R = %.15f  dR/dtheta = %.10f %.10f %.10f\n", c.tag, c.M, c.fc, c.fm, s.R, g[0], g[1], g[2]);
        for (int k = 0; k < 3; k++) {
            std::printf("   %-2s", names[k]);
            for (double h : hs) {
                Theta p = c, m = c;
                double step = h;
                if (k == 0) {
                    step = h * c.M;
                    p.M += step;
                    m.M -= step;
                } else if (k == 1) {
                    p.fc += h;
                    m.fc -= h;
                } else {
                    p.fm += h;
                    m.fm -= h;
                }
                Solve sp = solve_extracted(p), sm = solve_extracted(m);
                const double fd = (sp.R - sm.R) / (2 * step);
                std::printf("  h=%.0e %.1e", h, std::fabs(fd - g[k]) / std::fabs(g[k]));
            }
            std::printf("\n");
        }
        std::fflush(stdout);
    }
}

}  // namespace stageb

int main(int argc, char** argv) {
    gsl_set_error_handler_off();
    if (argc < 2) {
        std::fprintf(stderr, "usage: check_b equiv|q6 [loose|tight] [B1|B2|B3|all]\n");
        return 2;
    }
    const std::string set = argc > 2 ? argv[2] : "loose";   // loose, tight, or fit:ode (e.g. 1e-12:1e-13)
    fit_eps_rel = set == "tight" ? 1e-12 : 1e-9;
    ode_eps_rel1 = set == "tight" ? 1e-14 : 1e-12;
    if (set == "tight") {
        ode_eps_rel0 = 1e-9;
        R_eps_rel = 1e-7;
    } else if (set.find(':') != std::string::npos) {
        fit_eps_rel = std::stod(set.substr(0, set.find(':')));
        ode_eps_rel1 = std::stod(set.substr(set.find(':') + 1));
    }
    if (std::strcmp(argv[1], "equiv") == 0) stageb::equiv();
    if (std::strcmp(argv[1], "q6") == 0) stageb::q6(argc > 3 ? argv[3] : "all");
    if (std::strcmp(argv[1], "solve") == 0 && argc > 5) {   // check_b solve <set> M fc fm: the extracted solve's x*
        const stageb::Theta t{std::atof(argv[3]), std::atof(argv[4]), std::atof(argv[5]), "solve"};
        const stageb::Solve s = stageb::solve_extracted(t);
        std::printf("ok %d R %.17g x* %.17g %.17g %.17g rounds %d hybrids %d\n", s.ok, s.R, s.x[0], s.x[1], s.x[2], s.rounds, s.hybrid_iter);
    }
    return 0;
}
