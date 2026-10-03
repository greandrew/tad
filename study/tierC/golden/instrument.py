#!/usr/bin/env python3
"""Make the instrumented scratch copy of MAGRATHEA used for Tier C golden values and counts.

  instrument.py [SRC] [DST]     default SRC=~/Downloads/Magrathea, DST=~/Downloads/magrathea_golden

Copies SRC (pinned commit 4c560f36, never modified) to DST, converts CRLF to LF, and inserts
passive hooks: counters (struct GoldenCounts gcount) and sampled dumps of inputs/outputs of the
original functions (enabled only when the environment variable GOLDEN_DIR is set). The hooks read
values only; every numerical statement of MAGRATHEA is unchanged (checked by tierC_check: the
instrumented and the unmodified builds give bitwise-identical radii).
"""
import os, re, shutil, sys
from pathlib import Path

SRC = Path(sys.argv[1] if len(sys.argv) > 1 else os.path.expanduser("~/Downloads/Magrathea"))
DST = Path(sys.argv[2] if len(sys.argv) > 2 else os.path.expanduser("~/Downloads/magrathea_golden"))

if DST.exists():
    shutil.rmtree(DST)
shutil.copytree(SRC, DST, ignore=shutil.ignore_patterns(".git", "*.o", "planet"))
src = DST / "src"
for p in src.iterdir():
    if p.suffix in (".cpp", ".h"):
        p.write_text(p.read_text().replace("\r\n", "\n"))


def sub1(text, old, new, count=1, occurrence=None):
    n = text.count(old)
    if occurrence is None:
        assert n == count, f"anchor found {n}x (expected {count}): {old[:70]!r}"
        return text.replace(old, new)
    assert n >= occurrence, f"anchor found {n}x (< {occurrence}): {old[:70]!r}"
    i = -1
    for _ in range(occurrence):
        i = text.index(old, i + 1)
    return text[:i] + new + text[i + len(old):]


# ---------------------------------------------------------------- golden.h / golden.cpp
(src / "golden.h").write_text(r'''#ifndef GOLDEN_H_
#define GOLDEN_H_
#include <cstdio>
struct GoldenCounts {
  long density_calls, newton_iter, press, deriv_central, debye, rhs, dTdm;
  long evolve_calls, evolve_ok, rejected, fixed_calls, fixed_ok, phase_switch, fit_evals;
};
extern GoldenCounts gcount;
extern int g_last_newton_iter;
extern FILE* gdump[16];
bool golden_take(int k);        // true when channel k is enabled and this call is sampled
int golden_phase_id(const void* eos);
double golden_debye3(double x);
#endif
''')
(src / "golden.cpp").write_text(r'''#include "golden.h"
#include "EOSlist.h"
#include <gsl/gsl_sf_debye.h>
#include <cstdlib>
#include <string>
GoldenCounts gcount = {};
int g_last_newton_iter = 0;
FILE* gdump[16] = {};
static long gcalls[16] = {};
static long grate[16] = {};
static bool gopen = false;
static const char* gname[16] = {"debye3", "press", "dP_EOS", "pPprho_T", "pPpT_rho", "density", "dTdm", "rhs",
                                "evolve", "layer", "fitting_error", "", "", "", "", ""};
static void golden_open() {
  gopen = true;
  const char* dir = std::getenv("GOLDEN_DIR");
  if (!dir) return;
  for (int k = 0; k < 11; k++) {
    std::string env = std::string("GOLDEN_RATE_") + gname[k];
    const char* r = std::getenv(env.c_str());
    grate[k] = r ? std::atol(r) : 1;
    if (grate[k] <= 0) continue;
    gdump[k] = std::fopen((std::string(dir) + "/" + gname[k] + ".txt").c_str(), "a");
  }
}
bool golden_take(int k) {
  if (!gopen) golden_open();
  if (!gdump[k]) return false;
  return (gcalls[k]++ % grate[k]) == 0;
}
int golden_phase_id(const void* e) {
  if (e == Fe_hcp) return 0;
  if (e == Fe_liquid) return 1;
  if (e == Fo) return 2;
  if (e == Wds) return 3;
  if (e == Rwd) return 4;
  if (e == Si_Pv) return 5;
  if (e == Si_PPv_Sakai) return 6;
  return -1;
}
double golden_debye3(double x) {
  double v = gsl_sf_debye_3(x);
  gcount.debye++;
  if (golden_take(0)) std::fprintf(gdump[0], "%.17g %.17g\n", x, v);
  return v;
}
''')

# ---------------------------------------------------------------- EOS.h: declarations of renamed originals
t = (src / "EOS.h").read_text()
t = sub1(t, "  double density(double P, double T, double rho_guess);",
         "  double density_g0(double P, double T, double rho_guess);\n  double density(double P, double T, double rho_guess);")
t = sub1(t, "  double pPprho_T(double rho, double T);", "  double pPprho_T_g0(double rho, double T);\n  double pPprho_T(double rho, double T);")
t = sub1(t, "  double pPpT_rho(double rho, double T);", "  double pPpT_rho_g0(double rho, double T);\n  double pPpT_rho(double rho, double T);")
t = sub1(t, "  double dTdm(double m, double r, double rho, double P, double T);",
         "  double dTdm_g0(double m, double r, double rho, double P, double T);\n  double dTdm(double m, double r, double rho, double P, double T);")
t = sub1(t, "  double Press (double rho, double T);", "  double Press_g0 (double rho, double T);\n  double Press (double rho, double T);")
(src / "EOS.h").write_text(t)

# ---------------------------------------------------------------- EOS.cpp
t = (src / "EOS.cpp").read_text()
t = sub1(t, '#include "EOS.h"\n', '#include "EOS.h"\n#include "golden.h"\n')
t = sub1(t, "double EOS::density(double P, double T, double rho_guess)\n", "double EOS::density_g0(double P, double T, double rho_guess)\n")
t = sub1(t, "double EOS::dTdm(double m, double r, double rho, double P, double T)\n", "double EOS::dTdm_g0(double m, double r, double rho, double P, double T)\n")
t = sub1(t, "double EOS::pPprho_T(double rho, double T)\n", "double EOS::pPprho_T_g0(double rho, double T)\n")
t = sub1(t, "double EOS::pPpT_rho(double rho, double T)\n", "double EOS::pPpT_rho_g0(double rho, double T)\n")
t = sub1(t, "double EOS::Press(double rho, double T)\n", "double EOS::Press_g0(double rho, double T)\n")
t = sub1(t, "double dP_EOS(double rho, void *params)\n", "double dP_EOS_g0(double rho, void *params)\n")
t = sub1(t, "  double Eth = 3*n*R*T*gsl_sf_debye_3(Theta/T);\n  double Eth0 = 3*n*R*T0*gsl_sf_debye_3(Theta/T0);",
         "  double Eth = 3*n*R*T*golden_debye3(Theta/T);\n  double Eth0 = 3*n*R*T0*golden_debye3(Theta/T0);")
# Newton iteration count of the main density branch (the loop after the default-guess reset)
anchor = "      rho_guess = density(V0) + P/1E3;"
i = t.index(anchor)
loop = "    while (status == GSL_CONTINUE && gsl_finite(rho) && iter < max_iter);\n"
j = t.index(loop, i)
t = t[:j + len(loop)] + "    g_last_newton_iter = iter; gcount.newton_iter += iter;\n" + t[j + len(loop):]
t += r'''

// ---------------- golden wrappers (instrumentation) ----------------
double EOS::density(double P, double T, double rho_guess)
{
  g_last_newton_iter = 0;
  double r = density_g0(P, T, rho_guess);
  gcount.density_calls++;
  if (golden_take(5)) fprintf(gdump[5], "%d %.17g %.17g %.17g %.17g %d\n", golden_phase_id(this), P, T, rho_guess, r, g_last_newton_iter);
  return r;
}
double EOS::Press(double rho, double T)
{
  double P = Press_g0(rho, T);
  gcount.press++;
  if (golden_take(1)) fprintf(gdump[1], "%d %.17g %.17g %.17g\n", golden_phase_id(this), rho, T, P);
  return P;
}
double EOS::dTdm(double m, double r, double rho, double P, double T)
{
  double v = dTdm_g0(m, r, rho, P, T);
  gcount.dTdm++;
  if (golden_take(6)) fprintf(gdump[6], "%d %.17g %.17g %.17g %.17g %.17g %.17g\n", golden_phase_id(this), m, r, rho, P, T, v);
  return v;
}
double EOS::pPprho_T(double rho, double T)
{
  double v = pPprho_T_g0(rho, T);
  gcount.deriv_central++;
  if (golden_take(3)) fprintf(gdump[3], "%d %.17g %.17g %.17g %d %.17g\n", golden_phase_id(this), rho, T, 0.0, 0, v);
  return v;
}
double EOS::pPpT_rho(double rho, double T)
{
  double v = pPpT_rho_g0(rho, T);
  gcount.deriv_central++;
  if (golden_take(4)) fprintf(gdump[4], "%d %.17g %.17g %.17g %d %.17g\n", golden_phase_id(this), rho, T, 0.0, 1, v);
  return v;
}
double dP_EOS(double rho, void *params)
{
  double v = dP_EOS_g0(rho, params);
  struct EOS_params *p = (struct EOS_params *) params;
  gcount.deriv_central++;
  if (golden_take(2)) fprintf(gdump[2], "%d %.17g %.17g %.17g %d %.17g %d\n", golden_phase_id(p->Phase), rho, p->x[1], p->x[0], 0, v,
                              p->x[0] < p->Phase->getP0() ? 1 : 0);
  return v;
}
'''
(src / "EOS.cpp").write_text(t)

# ---------------------------------------------------------------- hydro.cpp
t = (src / "hydro.cpp").read_text()
t = sub1(t, '#include "hydro.h"\n', '#include "hydro.h"\n#include "golden.h"\n')
t = sub1(t, "int derivs_m2(double x, const double y[], double dydx[], void * params)\n",
         "int derivs_m2_g0(double x, const double y[], double dydx[], void * params)\n")
t = sub1(t, "int derivs_m3(double x, const double y[], double dydx[], void * params)\n",
         "int derivs_m3_g0(double x, const double y[], double dydx[], void * params)\n")
wrap_rhs = r'''
// ---------------- golden wrappers (instrumentation) ----------------
static int golden_rhs(int dir, int (*f)(double, const double[], double[], void*), double x, const double y[], double dydx[], void *params)
{
  struct mass_params *p = (struct mass_params *) params;
  double g_in = p->x[0];
  int st = f(x, y, dydx, params);
  gcount.rhs++;
  if (golden_take(7))
    fprintf(gdump[7], "%d %d %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %d\n", dir, golden_phase_id(p->Phase), x, y[0], y[1], y[2],
            accumulate(p->M.begin(), p->M.end(), 0.0) * ME, g_in, dydx[0], dydx[1], dydx[2], p->x[0], st);
  return st;
}
int derivs_m2(double x, const double y[], double dydx[], void * params) { return golden_rhs(-1, derivs_m2_g0, x, y, dydx, params); }
int derivs_m3(double x, const double y[], double dydx[], void * params) { return golden_rhs(1, derivs_m3_g0, x, y, dydx, params); }

'''
t = sub1(t, "hydro::hydro(double Rp, vector<PhaseDgm> &Comp_in", wrap_rhs + "hydro::hydro(double Rp, vector<PhaseDgm> &Comp_in")
# counters on every evolve / fixed step / phase switch (round 1 and round 2)
ev = "      status = gsl_odeiv2_evolve_apply (e, c, s, &sys, &m, mmax, &h, y);\n"
assert t.count(ev) == 3
parts = t.split(ev)
dumps = ["",
         '      if (golden_take(8)) fprintf(gdump[8], "1 %d %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %d\\n", golden_phase_id(params.Phase), m, h, y[0], y[1], y[2], params.x[0], mmax, Mtot, ode_tol, (int)e->count);\n',
         '      if (golden_take(8)) fprintf(gdump[8], "-1 %d %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %d\\n", golden_phase_id(params.Phase), m, h, y[0], y[1], y[2], params.x[0], mmax, Mtot, ode_tol, (int)e->count);\n']
new = parts[0]
for k in range(3):
    new += (dumps[k] + "      { size_t gf0 = e->failed_steps;\n" + ev +
            "      gcount.evolve_calls++; gcount.rejected += (long)(e->failed_steps - gf0); if (status == GSL_SUCCESS) gcount.evolve_ok++; }\n"
            + parts[k + 1])
t = new
fx = "            status = gsl_odeiv2_evolve_apply_fixed_step (e, c, s, &sys, &m, h, y);\n"
assert t.count(fx) == 3
t = t.replace(fx, fx + "            gcount.fixed_calls++; if (status == GSL_SUCCESS) gcount.fixed_ok++;\n")
for ps in ["      if (new_Phase != Phase)\n", "      if (new_Phase != Phase) \t// cross phase boundary", "      if (new_Phase != Phase) // cross phase boundary"]:
    t = sub1(t, ps, "      if (new_Phase != Phase) gcount.phase_switch++;\n" + ps)
# layer start / end records of the two-sided shot
t = sub1(t, "    while (m < mmax  && y[1]>P0)\t\t// integrate from center to Mfit\n",
         '    if (golden_take(9)) fprintf(gdump[9], "S 1 %d %d %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g\\n", i, golden_phase_id(Phase), m, y[0], y[1], y[2], h, params.x[0], mmax, Mtot, P0, ode_tol);\n'
         "    while (m < mmax  && y[1]>P0)\t\t// integrate from center to Mfit\n")
t = sub1(t, "    if (m > (1-1E-15) * Mfit || y[1] <= P0)\t// reaches the fitting point",
         '    if (gdump[9]) fprintf(gdump[9], "E %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g\\n", m, y[0], y[1], y[2], h, M[M.size()-2], P[P.size()-2], T[T.size()-2]);\n'
         "    if (m > (1-1E-15) * Mfit || y[1] <= P0)\t// reaches the fitting point")
t = sub1(t, "    while (m < mmax && y[1] < 1E15)\t\t// integrate from surface to Mfit\n",
         '    if (golden_take(9)) fprintf(gdump[9], "S -1 %d %d %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g\\n", i, golden_phase_id(Phase), m, y[0], y[1], y[2], h, params.x[0], mmax, Mtot, 1E15, ode_tol);\n'
         "    while (m < mmax && y[1] < 1E15)\t\t// integrate from surface to Mfit\n")
t = sub1(t, "    if (m > (1-1E-15) * (Mtot - Mfit) || y[1] >= 1E15)\t// reaches the fit point",
         '    if (gdump[9]) fprintf(gdump[9], "E %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g\\n", m, y[0], y[1], y[2], h, M[ninner+1], P[ninner+1], T[ninner+1]);\n'
         "    if (m > (1-1E-15) * (Mtot - Mfit) || y[1] >= 1E15)\t// reaches the fit point")
# fitting_error
t = sub1(t, "int fitting_error(const gsl_vector *x, void *params, gsl_vector *f)\n",
         "int fitting_error_g0(const gsl_vector *x, void *params, gsl_vector *f)\n")
t = sub1(t, "hydro* fitting_method(vector<PhaseDgm> &Comp,", r'''double golden_theta[2] = {0, 0};   // (M, fc) of the current run, set by the golden generator
int fitting_error(const gsl_vector *x, void *params, gsl_vector *f)
{
  struct loop_params *p = (struct loop_params *) params;
  int st = fitting_error_g0(x, params, f);
  gcount.fit_evals++;
  if (golden_take(10))
    fprintf(gdump[10], "%.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %d\n", gsl_vector_get(x, 0), gsl_vector_get(x, 1), gsl_vector_get(x, 2),
            golden_theta[0], golden_theta[1], p->Tgap.back(), p->x[2], p->x[1], p->x[0],
            st == GSL_SUCCESS ? gsl_vector_get(f, 0) : 0.0, st == GSL_SUCCESS ? gsl_vector_get(f, 1) : 0.0, st == GSL_SUCCESS ? gsl_vector_get(f, 2) : 0.0,
            (st == GSL_SUCCESS && p->model) ? p->model->getRs()[0] : 0.0, st);
  return st;
}

hydro* fitting_method(vector<PhaseDgm> &Comp,''')
(src / "hydro.cpp").write_text(t)
print("instrumented copy written to", DST)
