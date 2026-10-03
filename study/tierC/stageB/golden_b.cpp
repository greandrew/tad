// golden_b — golden values of UNMODIFIED MAGRATHEA for the Stage B primal regression tests (experimenter code,
// study/tierC/stageB; links the pinned clone's objects, never part of a snapshot). Run from the MAGRATHEA root:
//   golden_b <outdir>
// Solves the Stage B models (study/tierC_stageB_plan.md: B1-B3 and neighbours, 218 K, water_legacy) at the loose
// tolerances and writes, for the ice phases (ids 7-11 of magrathea_find_phase):
//   press.txt    id rho T P                              EOS::Press
//   dP.txt       id rho T wrt v                          EOS::pPprho_T / pPpT_rho (MAGRATHEA's central differences)
//   density.txt  id P T guess rho                        EOS::density(P, T, guess)
//   dTdm.txt     id m r rho P T v                        EOS::dTdm (thermal-expansion phases only)
//   rhs.txt      dir id x r P T Mtot guess dydx[3] rho   derivs_m3 (dir +1) / derivs_m2 (dir -1)
//   layer.txt    dir layer ph0 m0 r0 P0 T0 h0 rho0 m_end Mtot P_stop tol | m r P T   a layer of the converged model
//   shot.txt     Rp Pc Tc M fc fm Tsurf P0 tol | F0 F1 F2                    fitting_error at trial points
// States come from the converged models' grids (every hydrosphere grid point, subsampled) and synthetic grids.
#include "define.h"
#include "EOS.h"
#include "EOSlist.h"
#include "phase.h"
#include "hydro.h"

#include <cmath>
#include <cstdio>
#include <numeric>
#include <string>
#include <vector>

extern double P_surface;
extern vector<double> ave_rho;
int derivs_m2(double x, const double y[], double dydx[], void* params);
int derivs_m3(double x, const double y[], double dydx[], void* params);

namespace {

constexpr double Tsurf = 218.0;
std::string outdir;
FILE* openw(const char* n) { return std::fopen((outdir + "/" + n).c_str(), "w"); }

int ice_id(EOS* e) {
    if (e == IceIh) return 7;
    if (e == Ice_Dummy) return 8;
    if (e == IceVI_Bezacier) return 9;
    if (e == IceVII_Bezacier) return 10;
    if (e == IceX) return 11;
    return -1;
}
EOS* ice_ptr(int id) {
    EOS* p[5] = {IceIh, Ice_Dummy, IceVI_Bezacier, IceVII_Bezacier, IceX};
    return (id >= 7 && id <= 11) ? p[id - 7] : nullptr;
}
int thermal_of(int id) { return (id == 9 || id == 10) ? 9 : 0; }

struct Theta {
    double M, fc, fm;
};
vector<double> masses(const Theta& t) { return {t.fc * t.M, t.fm * t.M, (1.0 - t.fc - t.fm) * t.M, 0}; }
vector<double> tgap() { return {0, 0, 0, Tsurf}; }
vector<PhaseDgm> comp() { return {core, mant, water2, atm}; }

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

FILE *fp, *fd, *fn, *ft, *fr, *fl, *fs;

void eos_rows(int id, double P, double T, double rho, double guess) {
    EOS* e = ice_ptr(id);
    std::fprintf(fp, "%d %.17g %.17g %.17g\n", id, rho, T, e->Press(rho, T));
    std::fprintf(fd, "%d %.17g %.17g 0 %.17g\n", id, rho, T, e->pPprho_T(rho, T));
    std::fprintf(fd, "%d %.17g %.17g 1 %.17g\n", id, rho, T, e->pPpT_rho(rho, T));
    std::fprintf(fn, "%d %.17g %.17g %.17g %.17g\n", id, P, T, guess, e->density(P, T, guess));
    std::fprintf(fn, "%d %.17g %.17g %.17g %.17g\n", id, P, T, -1.0, e->density(P, T, -1.0));
}

void rhs_row(int dir, int id, double x, double r, double P, double T, double Mtot, double guess, const vector<double>& Mc) {
    struct mass_params p = {{guess, double(thermal_of(id))}, Mc, ice_ptr(id)};
    const double y[3] = {r, P, T};
    double dydx[3];
    const int st = dir > 0 ? derivs_m3(x, y, dydx, &p) : derivs_m2(x, y, dydx, &p);
    if (st != GSL_SUCCESS) return;
    std::fprintf(fr, "%d %d %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g\n", dir, id, x, r, P, T, Mtot, guess, dydx[0],
                 dydx[1], dydx[2], p.x[0]);
}

// grid point of the converged model with enclosed mass closest to Menc (relative distance returned)
int grid_at(hydro* h, double Menc, double& d) {
    int best = -1;
    d = 1e300;
    for (int j = 0; j < h->getsize(); j++) {
        const double dd = std::fabs(h->getM(j) - Menc) / Menc;
        if (dd < d) {
            d = dd;
            best = j;
        }
    }
    return best;
}

void model(const Theta& t, int sample) {
    vector<double> Mc = masses(t);
    vector<PhaseDgm> C = comp();
    hydro* h = fitting_method(C, Mc, tgap(), ave_rho, P_surface, false);
    if (!h) {
        std::printf("model %g %g %g failed\n", t.M, t.fc, t.fm);
        return;
    }
    const double Mtot = std::accumulate(Mc.begin(), Mc.end(), 0.0) * ME;
    const double Mrock = (Mc[0] + Mc[1]) * ME, Mw = Mc[2] * ME;
    const double Mfit = mfit_magrathea(Mc);
    std::printf("model M=%.6g fc=%.6g fm=%.6g R=%.17g Rs=%.12g,%.12g size=%d\n", t.M, t.fc, t.fm, h->getRs().back(), h->getRs()[0],
                h->getRs()[1], h->getsize());
    // EOS and right-hand-side rows at hydrosphere grid points (outer branch: enclosed mass above the rock)
    int k = 0;
    for (int j = h->getsize() - 1; j >= 0; j--) {
        if (h->getM(j) < Mrock * (1 + 1e-12)) break;
        if (k++ % sample) continue;
        const double P = h->getP(j), T = h->getT(j), rho = h->getrho(j), r = h->getR(j), m = h->getM(j);
        EOS* e = water2.find_phase(P, T);
        const int id = ice_id(e);
        if (id < 0) continue;
        eos_rows(id, P, T, rho, rho * 1.003);
        if (thermal_of(id) == 9) std::fprintf(ft, "%d %.17g %.17g %.17g %.17g %.17g %.17g\n", id, m, r, rho, P, T, e->dTdm(m, r, rho, P, T));
        rhs_row(-1, id, Mtot - m, r, P, T, Mtot, rho * 0.999, Mc);
        rhs_row(1, id, m, r, P, T, Mtot, rho * 0.999, Mc);
    }
    // layers of the converged model: water outside-in from the surface to the water/mantle boundary, then
    // the mantle to the core-mantle boundary (when the fitting mass lies in the core)
    const double tol = ode_eps_rel1;
    {
        const double Rp = h->totalR();
        const double h0 = P_surface * std::pow(Rp, 4.0) / (1000 * G * Mtot);
        EOS* e0 = water2.find_phase(P_surface, Tsurf);
        const double rho0 = e0->density(P_surface, Tsurf, -1);
        double d;
        const int j = grid_at(h, Mtot - Mw, d);
        if (Mtot - Mw > Mfit && d < 1e-15)
            std::fprintf(fl, "-1 2 %d %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g | %.17g %.17g %.17g %.17g\n", ice_id(e0),
                         Mtot - Mtot, Rp, P_surface, Tsurf, h0, rho0, std::min(Mtot - Mfit, Mw), Mtot, 1E15, tol, Mtot - h->getM(j),
                         h->getR(j), h->getP(j), h->getT(j));
        const double Mcore = Mc[0] * ME;
        double d2;
        const int j2 = grid_at(h, Mcore, d2);
        if (d < 1e-15 && Mcore > Mfit && d2 < 1e-15) {
            const double R1 = h->getR(j), P1 = h->getP(j), T1 = h->getT(j), m1 = Mtot - h->getM(j);
            EOS* e1 = mant.find_phase(P1, T1);
            const double h1 = std::pow(R1, 4.0) * P1 / (1000 * G * h->getM(j));
            std::fprintf(fl, "-1 1 -1 %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g | %.17g %.17g %.17g %.17g\n", m1, R1, P1, T1,
                         h1, e1->density(P1, T1, -1), std::min(Mtot - Mfit, (Mc[1] + Mc[2] + Mc[3]) * ME), Mtot, 1E15, tol,
                         Mtot - h->getM(j2), h->getR(j2), h->getP(j2), h->getT(j2));
        }
    }
    // fitting_error at the converged point and at trial points around it
    const double xs[3] = {h->totalR(), h->getP(0), h->getT(0)};
    for (int q = 0; q < 7; q++) {
        double x[3] = {xs[0], xs[1], xs[2]};
        if (q > 0) x[(q - 1) / 2] *= (q % 2) ? 1 + 1e-3 : 1 - 1e-3;
        double F[3];
        if (F_magrathea(t, x, tol, F))
            std::fprintf(fs, "%.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g | %.17g %.17g %.17g\n", x[0], x[1], x[2], t.M, t.fc, t.fm,
                         Tsurf, P_surface, tol, F[0], F[1], F[2]);
    }
    delete h;
}

}  // namespace

int main(int argc, char** argv) {
    gsl_set_error_handler_off();
    outdir = argc > 1 ? argv[1] : ".";
    fp = openw("press.txt");
    fd = openw("dP.txt");
    fn = openw("density.txt");
    ft = openw("dTdm.txt");
    fr = openw("rhs.txt");
    fl = openw("layer.txt");
    fs = openw("shot.txt");
    fit_eps_rel = 1e-9;
    ode_eps_rel1 = 1e-12;
    const Theta nom[3] = {{1.039, 0.307, 0.624}, {1.039, 0.47, 0.368}, {1.039, 0.10, 0.45}};
    for (const Theta& c : nom) {
        model(c, 7);
        model({c.M * 1.05, c.fc, c.fm}, 40);
        model({c.M, c.fc - 0.03, c.fm}, 40);
        model({c.M, c.fc, c.fm - 0.03}, 40);
    }
    model({1.039, 0.9, 0.05}, 20);   // iron-rich, thin mantle
    model({1.039, 0.5, 0.0}, 20);    // no mantle: water on the core (Ice X)
    // synthetic EOS points: every ice phase over its range, and Ice VI/VII across T0 = 300 K
    const double Pg[5][3] = {{1e-5, 0.1, 0.2}, {0.21, 0.4, 0.63}, {0.64, 1.2, 2.2}, {2.1, 10, 30}, {31, 60, 300}};
    const double Ts[6] = {150, 218, 299.9999, 300, 300.0001, 450};
    for (int id = 7; id <= 11; id++)
        for (double P : Pg[id - 7])
            for (double T : Ts) {
                EOS* e = ice_ptr(id);
                const double rho = e->density(P * 1e10, T, -1);
                eos_rows(id, P * 1e10, T, rho, rho * 0.97);
                if (thermal_of(id) == 9)
                    for (double r : {0.5, 1.0, 3e8})
                        std::fprintf(ft, "%d %.17g %.17g %.17g %.17g %.17g %.17g\n", id, 3e27, r, rho, P * 1e10, T,
                                     e->dTdm(3e27, r, rho, P * 1e10, T));
            }
    for (FILE* f : {fp, fd, fn, ft, fr, fl, fs}) std::fclose(f);
    return 0;
}
