// probe_b — Stage B (three layers, TRAPPIST-1 f after Rice et al. 2025) probes on UNMODIFIED MAGRATHEA
// (experimenter code, study/tierC/stageB; links the pinned clone's objects, never part of a snapshot).
//
//   probe_b model M fc fm [fit ode1 ode0 Reps]
//       MAGRATHEA's fitting_method with core Fe_default, mantle Si_default, hydrosphere water_legacy
//       (PhaseDgm water2), no atmosphere, 218 K surface, no temperature jumps, adiabatic, P_surface 1e5 µbar.
//       f_water = 1 - fc - fm. Tolerances default to MAGRATHEA's (fit 1e-4, ode1 1e-10, ode0 1e-7,
//       R_eps 2e-5). Prints one key=value line: R, status (0 ok, 1 dummy EOS, 2 not converged), the dummy
//       EOS name, Pc, Tc, the layer radii, wall time, shots and steps, and the hydrosphere's phase sequence
//       (recomputed with find_phase_water_legacy at each grid point, outermost first) with the (P GPa, T K)
//       where each phase is entered, the water-base P and T, max T in the hydrosphere, and whether an ice
//       VI/VII grid point lies above T0 = 300 K (the Bezacier thermal-expansion branch).
// Run from the MAGRATHEA root (it opens ./tabulated/ at static initialisation).
#include "define.h"
#include "EOS.h"
#include "EOSlist.h"
#include "phase.h"
#include "hydro.h"

#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

extern double P_surface;
extern vector<double> ave_rho;

int main(int argc, char** argv) {
    if (argc < 5 || std::strcmp(argv[1], "model") != 0) {
        std::fprintf(stderr, "usage: probe_b model M fc fm [fit ode1 ode0 Reps]\n");
        return 2;
    }
    const double M = std::atof(argv[2]), fc = std::atof(argv[3]), fm = std::atof(argv[4]);
    const double fw = 1.0 - fc - fm;
    if (argc > 5) fit_eps_rel = std::atof(argv[5]);
    if (argc > 6) ode_eps_rel1 = std::atof(argv[6]);
    if (argc > 7) ode_eps_rel0 = std::atof(argv[7]);
    if (argc > 8) R_eps_rel = std::atof(argv[8]);
    const double Tsurf = 218.0;
    vector<PhaseDgm> C = {core, mant, water2, atm};
    vector<double> Mc = {fc * M, fm * M, fw * M, 0};
    vector<double> Tg = {0, 0, 0, Tsurf};
    count_shoot = 0;
    count_step = 0;
    const auto t0 = std::chrono::steady_clock::now();
    hydro* h = fitting_method(C, Mc, Tg, ave_rho, P_surface, false);
    const double wall = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::printf("M=%.17g fc=%.17g fm=%.17g fw=%.17g fit=%g ode1=%g ode0=%g Reps=%g", M, fc, fm, fw, fit_eps_rel,
                ode_eps_rel1, ode_eps_rel0, R_eps_rel);
    if (!h) {
        std::printf(" ok=0 wall=%.3f shots=%d steps=%d\n", wall, count_shoot, count_step);
        return 0;
    }
    vector<double> Rs = h->getRs();
    std::printf(" ok=1 R=%.17g status=%d dummy='%s' Pc_GPa=%.12g Tc=%.12g", Rs.back(), h->getstatus(),
                h->checkdummy().c_str(), h->getP(0) / 1e10, h->getT(0));
    std::printf(" Rs=");
    for (size_t i = 0; i < Rs.size(); i++) std::printf("%s%.12g", i ? "," : "", Rs[i]);
    std::printf(" wall=%.3f shots=%d steps=%d npts=%d", wall, count_shoot, count_step, h->getsize());
    // hydrosphere: grid points with enclosed mass above the core + mantle mass, outermost first
    const double Mrock = (fc + fm) * M * ME;
    std::string seq, last;
    double Pbase = 0, Tbase = 0, Tmax = 0;
    bool hot_ice = false;
    for (int i = h->getsize() - 1; i >= 0; i--) {
        if (h->getM(i) < Mrock * (1 - 1e-12)) break;
        const double P = h->getP(i), T = h->getT(i);
        EOS* ph = find_phase_water_legacy(P, T);
        const std::string name = ph ? ph->getEOS() : std::string("NULL");
        if (name != last) {
            char buf[160];
            std::snprintf(buf, sizeof buf, "%s%s@(%.4g,%.4g)", seq.empty() ? "" : ">", name.c_str(), P / 1e10, T);
            seq += buf;
            last = name;
        }
        if ((name.find("Bezacier") != std::string::npos) && T > 300) hot_ice = true;
        if (T > Tmax) Tmax = T;
        Pbase = P / 1e10;
        Tbase = T;
    }
    for (char& c : seq)
        if (c == ' ') c = '_';
    std::printf(" water_base_P_GPa=%.6g water_base_T=%.6g water_Tmax=%.6g ice_above_T0=%d water_seq=%s\n", Pbase, Tbase,
                Tmax, hot_ice ? 1 : 0, seq.c_str());
    delete h;
    return 0;
}
