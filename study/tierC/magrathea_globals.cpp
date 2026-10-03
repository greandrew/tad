// Globals that MAGRATHEA's main.cpp defines (same defaults), for drivers that link MAGRATHEA's
// src/*.cpp without its main.cpp. Experimenter code (study/tierC), not part of any snapshot.
#include "define.h"
#include "EOS.h"
#include "hydro.h"

double rho_eps_rel = 1E-11;
double T_eps_rel = 1E-11;
double ode_eps_rel0 = 1E-7;
double ode_eps_rel1 = 1E-10;
int fit_iter;
double R_eps_rel = 2E-5;
double ode_eps_rel2 = 1E-10;
double P_eps_rel = 1E-10;
double fit_eps_rel = 1E-4;
vector<double> ave_rho = {15, 5, 2, 1E-3};
bool verbose = false;
double P_surface = 1E5;
int count_shoot = 0;
int count_step = 0;
