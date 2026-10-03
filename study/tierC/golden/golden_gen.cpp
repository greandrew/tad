// Golden-value generator for the Tier C primal regression tests (experimenter code, study/tierC).
// Linked against the instrumented scratch copy of MAGRATHEA (golden/instrument.py). Run from the
// copy's root directory (MAGRATHEA opens ./tabulated/ at static initialisation):
//   cd ~/Downloads/magrathea_golden && GOLDEN_DIR=<out> GOLDEN_RATE_...=<n> <build>/golden_gen <out>
// Writes, besides the sampled dumps of the hooks, the replayed GSL steps (rkf45_step.txt,
// rkf45_hnew.txt), direct calls at synthetic points (*_syn.txt) and Mode 8 likelihoods (mode8.txt).
#include "define.h"
#include "EOS.h"
#include "EOSlist.h"
#include "phase.h"
#include "hydro.h"
#include "compfind.h"
#include "golden.h"

#include <cstdio>
#include <fstream>
#include <map>
#include <sstream>
#include <string>

extern double golden_theta[2];
extern double P_surface;
extern vector<double> ave_rho;
int derivs_m2(double x, const double y[], double dydx[], void* params);
int derivs_m3(double x, const double y[], double dydx[], void* params);
int fitting_error_g0(const gsl_vector* x, void* params, gsl_vector* f);

static EOS* phase_ptr(int id) {
  EOS* p[7] = {Fe_hcp, Fe_liquid, Fo, Wds, Rwd, Si_Pv, Si_PPv_Sakai};
  return (id >= 0 && id < 7) ? p[id] : nullptr;
}

static std::string outdir;
static FILE* openw(const char* name) { return std::fopen((outdir + "/" + name).c_str(), "w"); }

static hydro* solve(double M, double fc, double fit, double ode1) {
  fit_eps_rel = fit;
  ode_eps_rel1 = ode1;
  golden_theta[0] = M;
  golden_theta[1] = fc;
  vector<PhaseDgm> Comp = {core, mant, water, atm};
  vector<double> Mcomp = {fc * M, (1.0 - fc) * M, 0, 0};
  vector<double> Tgap = {0, 0, 0, 300};
  return fitting_method(Comp, Mcomp, Tgap, ave_rho, P_surface, false);
}

int main(int argc, char** argv) {
  gsl_set_error_handler_off();
  outdir = argc > 1 ? argv[1] : ".";
  // ---- 1. nominal points and their neighbourhoods at the tightened tolerances (hooks dump samples)
  struct Pt { double M, fc; };
  std::vector<Pt> pts;
  for (Pt c : {Pt{1.0, 0.325}, Pt{1.039, 0.30}})
    for (int a = -1; a <= 1; a++)
      for (int b = -1; b <= 1; b++) pts.push_back({c.M * (1 + 0.05 * a), c.fc + 0.03 * b});
  std::map<double, std::pair<double, double>> theta_of_Mtot;   // Mtot -> (M, fc), for the step replay
  double xstar[2][3] = {};                                        // converged (Rp, Pc, Tc) at the nominal points
  for (const Pt& p : pts) {
    hydro* h = solve(p.M, p.fc, 1e-9, 1e-12);
    const int nom = (&p == &pts[4]) ? 0 : (&p == &pts[13]) ? 1 : -1;
    if (h && nom >= 0) { xstar[nom][0] = h->totalR(); xstar[nom][1] = h->getP(0); xstar[nom][2] = h->getT(0); }
    theta_of_Mtot[(((0.0 + p.fc * p.M) + (1.0 - p.fc) * p.M) + 0.0 + 0.0) * ME] = {p.M, p.fc};
    std::printf("M=%.6g fc=%.6g R=%.17g\n", p.M, p.fc, h ? h->getRs().back() : -1.0);
    delete h;
  }
  // default tolerances at the two nominal points (other trial states for the shot residual)
  for (Pt c : {Pt{1.0, 0.325}, Pt{1.039, 0.30}}) {
    hydro* h = solve(c.M, c.fc, 1e-4, 1e-10);
    theta_of_Mtot[(((0.0 + c.fc * c.M) + (1.0 - c.fc) * c.M) + 0.0 + 0.0) * ME] = {c.M, c.fc};
    delete h;
  }
  for (int k = 0; k < 16; k++)
    if (gdump[k]) std::fflush(gdump[k]);

  // ---- 2. replay sampled evolve states through GSL's rkf45 step and standard control
  {
    std::ifstream in(outdir + "/evolve.txt");
    FILE* fs = openw("rkf45_step.txt");
    FILE* fh = openw("rkf45_hnew.txt");
    std::string line;
    gsl_odeiv2_step* s = gsl_odeiv2_step_alloc(gsl_odeiv2_step_rkf45, 3);
    while (std::getline(in, line)) {
      std::istringstream is(line);
      int dir, ph, count;
      double m, h, y[3], guess, mmax, Mtot, tol;
      is >> dir >> ph >> m >> h >> y[0] >> y[1] >> y[2] >> guess >> mmax >> Mtot >> tol >> count;
      if (!is || ph < 0 || !theta_of_Mtot.count(Mtot)) continue;
      auto th = theta_of_Mtot[Mtot];
      mass_params p = {{guess, 6.0}, {th.second * th.first, (1.0 - th.second) * th.first, 0, 0}, phase_ptr(ph)};
      gsl_odeiv2_system sys = {dir > 0 ? derivs_m3 : derivs_m2, NULL, 3, &p};
      double k1[3], yy[3] = {y[0], y[1], y[2]}, yerr[3], dout[3];
      if (sys.function(m, yy, k1, &p) != GSL_SUCCESS) continue;
      const double g1 = p.x[0];
      const double dt = mmax - m;
      const double hs = (dt >= 0.0 && h > dt) ? dt : h;   // evolve_apply's final-step clipping
      gsl_odeiv2_step_reset(s);
      const int st = gsl_odeiv2_step_apply(s, m, hs, yy, yerr, k1, dout, &sys);
      std::fprintf(fs, "%d %d %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %d\n",
                   dir, ph, m, hs, y[0], y[1], y[2], k1[0], k1[1], k1[2], Mtot, g1, yy[0], yy[1], yy[2], yerr[0], yerr[1], yerr[2],
                   dout[0], dout[1], dout[2], p.x[0], st);
      if (st != GSL_SUCCESS) continue;
      gsl_odeiv2_control* c = gsl_odeiv2_control_y_new(1e-15, tol);
      double hn = hs;
      const int hst = gsl_odeiv2_control_hadjust(c, s, yy, yerr, dout, &hn);
      std::fprintf(fh, "%.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %d\n", hs, yy[0], yy[1], yy[2], yerr[0], yerr[1], yerr[2], tol, hn, hst);
      gsl_odeiv2_control_free(c);
    }
    // synthetic control inputs around the thresholds and the limits
    const double yv[3] = {6.1e8, 1.3e12, 1650.0};
    const double tol = 1e-12;
    const double fac[] = {1e-30, 1e-12, 1e-6, 0.01, 0.1, 0.3, 0.49999999, 0.5, 0.50000001, 0.7, 1.0, 1.09999999, 1.1,
                          1.10000001, 1.5, 3.0, 100.0, 1e4, 1e8};
    gsl_odeiv2_control* c = gsl_odeiv2_control_y_new(1e-15, tol);
    for (double f : fac)
      for (int k = 0; k < 3; k++) {
        double e[3] = {0.1 * f * (tol * yv[0] + 1e-15), 0.2 * f * (tol * yv[1] + 1e-15), -0.3 * f * (tol * yv[2] + 1e-15)};
        e[k] = (k == 2 ? -1.0 : 1.0) * f * (tol * std::fabs(yv[k]) + 1e-15);
        double dout[3] = {0, 0, 0};
        double hn = 2.5e21;
        const int hst = gsl_odeiv2_control_hadjust(c, s, yv, e, dout, &hn);
        std::fprintf(fh, "%.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %d\n", 2.5e21, yv[0], yv[1], yv[2], e[0], e[1], e[2], tol, hn, hst);
      }
    gsl_odeiv2_control_free(c);
    gsl_odeiv2_step_free(s);
    std::fclose(fs);
    std::fclose(fh);
  }

  // ---- 2b. replay sampled evolve states through GSL's evolve_apply (fresh evolve, and with a reused
  //          start derivative: e->count = 1, e->dydt_out = f(t0, y0)); the hooks are silent here, so the
  //          sampled files are those of the other sections
  {
    FILE* saved[16];
    for (int i = 0; i < 16; i++) { saved[i] = gdump[i]; gdump[i] = nullptr; }
    std::ifstream in(outdir + "/evolve.txt");
    FILE* fe = openw("evolve_step.txt");
    std::string line;
    gsl_odeiv2_step* s = gsl_odeiv2_step_alloc(gsl_odeiv2_step_rkf45, 3);
    gsl_odeiv2_evolve* e = gsl_odeiv2_evolve_alloc(3);
    int k = 0;
    while (std::getline(in, line)) {
      std::istringstream is(line);
      int dir, ph, count;
      double m, h, y[3], guess, mmax, Mtot, tol;
      is >> dir >> ph >> m >> h >> y[0] >> y[1] >> y[2] >> guess >> mmax >> Mtot >> tol >> count;
      if (!is || ph < 0 || !theta_of_Mtot.count(Mtot)) continue;
      auto th = theta_of_Mtot[Mtot];
      const int reuse = k % 2;
      // variants: every 10th state also with its interval ending inside the step (final-step clip), every
      // 10th (offset 5) with an 8x step (rejections and retries)
      const int variant = (k % 10 == 0) ? 1 : (k % 10 == 5) ? 2 : 0;
      k++;
      if (variant == 1) mmax = m + 0.6 * h;
      if (variant == 2) h = 8 * h;
      mass_params p = {{guess, 6.0}, {th.second * th.first, (1.0 - th.second) * th.first, 0, 0}, phase_ptr(ph)};
      gsl_odeiv2_system sys = {dir > 0 ? derivs_m3 : derivs_m2, NULL, 3, &p};
      gsl_odeiv2_control* c = gsl_odeiv2_control_y_new(1e-15, tol);
      gsl_odeiv2_step_reset(s);
      gsl_odeiv2_evolve_reset(e);
      double din[3] = {0, 0, 0};
      if (reuse) {
        if (sys.function(m, y, din, &p) != GSL_SUCCESS) { gsl_odeiv2_control_free(c); continue; }
        e->count = 1;
        for (int i = 0; i < 3; i++) e->dydt_out[i] = din[i];
      }
      const double g_in = p.x[0];
      double t = m, hh = h, yy[3] = {y[0], y[1], y[2]};
      const int st = gsl_odeiv2_evolve_apply(e, c, s, &sys, &t, mmax, &hh, yy);
      std::fprintf(fe, "%d %d %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %d %.17g %.17g %.17g | %d %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g\n",
                   dir, ph, m, h, y[0], y[1], y[2], mmax, din[0], din[1], din[2], reuse, g_in, Mtot, tol,
                   st, t, hh, yy[0], yy[1], yy[2], e->dydt_out[0], e->dydt_out[1], e->dydt_out[2], p.x[0]);
      gsl_odeiv2_control_free(c);
    }
    gsl_odeiv2_evolve_free(e);
    gsl_odeiv2_step_free(s);
    std::fclose(fe);
    for (int i = 0; i < 16; i++) gdump[i] = saved[i];
  }

  // ---- 3. direct calls of the originals at synthetic points (all phases, all debye3 regions)
  {
    FILE* f = openw("debye3_syn.txt");
    const double xs[] = {0.0, 1e-12, 1e-9, 4.2e-8, 4.3e-8, 1e-6, 1e-3, 0.1, 0.5, 1.0, 1.7, 2.0, 2.5, 3.3, 3.999999, 4.0,
                         4.000001, 4.2, 5.0, 6.5, 8.0, 11.0, 17.0, 23.0, 30.0, 35.35, 35.36, 40.0, 60.0, 100.0, 300.0,
                         708.0, 708.3964185, 708.4, 750.0, 1e4};
    for (double x : xs) std::fprintf(f, "%.17g %.17g\n", x, gsl_sf_debye_3(x));
    std::fclose(f);
  }
  {
    FILE* fp = openw("press_syn.txt");
    FILE* fd = openw("dP_syn.txt");
    FILE* fn = openw("density_syn.txt");
    FILE* ft = openw("dTdm_syn.txt");
    for (int ph = 0; ph < 7; ph++) {
      EOS* e = phase_ptr(ph);
      const double rho0 = e->getmmol() / e->getV0();
      for (double sr : {1.0, 1.1, 1.35, 1.7, 2.1})
        for (double T : {300.0, 650.0, 1500.0, 3200.0}) {
          const double rho = rho0 * sr;
          const double P = e->Press(rho, T);
          std::fprintf(fp, "%d %.17g %.17g %.17g\n", ph, rho, T, P);
          std::fprintf(fd, "%d %.17g %.17g %.17g %d %.17g\n", ph, rho, T, 0.0, 0, e->pPprho_T(rho, T));
          std::fprintf(fd, "%d %.17g %.17g %.17g %d %.17g\n", ph, rho, T, 0.0, 1, e->pPpT_rho(rho, T));
          struct EOS_params par = {{0.93 * P, T}, e};
          std::fprintf(fd, "%d %.17g %.17g %.17g %d %.17g\n", ph, rho, T, 0.93 * P, 0, dP_EOS(rho, &par));
          for (double g : {-1.0, 0.97 * rho, rho}) {
            g_last_newton_iter = 0;
            const double r = e->density(P * 1e10, T, g);
            std::fprintf(fn, "%d %.17g %.17g %.17g %.17g %d\n", ph, P * 1e10, T, g, r, g_last_newton_iter);
          }
          for (double rr : {0.5, 3.1e7, 5.2e8})
            std::fprintf(ft, "%d %.17g %.17g %.17g %.17g %.17g %.17g\n", ph, 2.3e27, rr, rho, P * 1e10, T, e->dTdm(2.3e27, rr, rho, P * 1e10, T));
        }
      // outside the domain: negative and too-large pressure
      for (double P : {-1.0, 2e16}) std::fprintf(fn, "%d %.17g %.17g %.17g %.17g %d\n", ph, P, 500.0, -1.0, e->density(P, 500.0, -1), 0);
    }
    std::fclose(fp);
    std::fclose(fd);
    std::fclose(fn);
    std::fclose(ft);
  }

  // ---- 4. shot residual at trial points away from the root (the extrapolation branches)
  {
    FILE* f = openw("fitting_error_syn.txt");
    for (int nom = 0; nom < 2; nom++) {
      const Pt c = nom == 0 ? Pt{1.0, 0.325} : Pt{1.039, 0.30};
      const double tol = 1e-10;
      vector<PhaseDgm> Comp = {core, mant, water, atm};
      vector<double> Mcomp = {c.fc * c.M, (1.0 - c.fc) * c.M, 0, 0};
      vector<double> Tgap = {0, 0, 0, 300};
      const double Mtot = accumulate(Mcomp.begin(), Mcomp.end(), 0.0) * ME;
      const double Mfit = 0.2 * Mtot;
      struct loop_params par = {{Mfit, tol, P_surface}, Comp, Mcomp, Tgap, false, NULL};
      const double* base = xstar[nom];
      const double sc[][3] = {{1, 1, 1}, {1, 0.2, 1}, {1, 0.05, 1}, {0.55, 1, 1}, {0.4, 1, 1}, {1.3, 1, 1}, {1, 1.5, 1.3}, {1.02, 0.97, 0.8}};
      for (auto& s3 : sc) {
        gsl_vector* x = gsl_vector_alloc(3);
        gsl_vector* F = gsl_vector_alloc(3);
        for (int i = 0; i < 3; i++) gsl_vector_set(x, i, base[i] * s3[i]);
        const int st = fitting_error_g0(x, &par, F);
        std::fprintf(f, "%.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %d\n", gsl_vector_get(x, 0), gsl_vector_get(x, 1),
                     gsl_vector_get(x, 2), c.M, c.fc, 300.0, P_surface, tol, Mfit, st == GSL_SUCCESS ? gsl_vector_get(F, 0) : 0.0,
                     st == GSL_SUCCESS ? gsl_vector_get(F, 1) : 0.0, st == GSL_SUCCESS ? gsl_vector_get(F, 2) : 0.0, st);
        gsl_vector_free(x);
        gsl_vector_free(F);
      }
      delete par.model;
    }
    std::fclose(f);
  }

  // ---- 5. Mode 8 likelihood (default tolerances, TRAPPIST-1 f priors of run/mode8.cfg)
  {
    fit_eps_rel = 1e-4;
    ode_eps_rel1 = 1e-10;
    FILE* f = openw("mode8.txt");
    vector<PhaseDgm> Comp = {core, mant, water, atm};
    vector<double> Tgap = {0, 0, 0, 300};
    for (int k = 0; k < 52; k++) {
      const double M = 0.94 + 0.2 * ((k * 37) % 52) / 51.0;
      const double fc = 0.2 + 0.2 * ((k * 11) % 52) / 51.0;
      golden_theta[0] = M;
      golden_theta[1] = fc;
      LikelihoodResult lr = log_likelihood(Comp, 1.039, 0.031, 1.045, 0.013, Tgap, ave_rho, P_surface, false, M, fc, 1.0 - fc, 0.0);
      std::fprintf(f, "%.17g %.17g %.17g %.17g\n", M, fc, lr.RPlanet, lr.log_likelihood);
    }
    std::fclose(f);
  }
  return 0;
}
