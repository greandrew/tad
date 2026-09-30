// states_b — states for the Stage B hidden-test specs (experimenter code, study/tierC/stageB): the start
// derivative k1 = f(t0, y0) and the step the control suggests at ice states of Rice's median planet.
#include <aad/aad.hpp>
#include "src/forward/tierC/evolve_step.hpp"
#include <cstdio>
#include <initializer_list>
int main() {
    const double Mtot = 6.2051158e27;
    struct St { const char* name; int dir, ph; double x, r, P, T, rho; };
    // from golden_b's rhs rows (x in the direction's mass coordinate)
    const St sts[] = {
        {"out/VII cold", -1, 10, 6.2051158e27 - 5.9781241000091534e27, 635199528.60619032, 41391960505.754204, 246.42811694264458, 1.678521030960207},
        {"out/Ih", -1, 7, 6.2051158e27 - 6.201322752325966e27, 664180182.9308877, 640810435.52756405, 218, 0.92715135454688136},
        {"in/VII cold", 1, 10, 5.9781241000091534e27, 635199528.60619032, 41391960505.754204, 246.42811694264458, 1.678521030960207},
    };
    for (const St& s : sts) {
        const double y0[3] = {s.r, s.P, s.T};
        double k1[3];
        const double rho = hydro_rhs(s.x, y0, Mtot, s.rho, s.dir, s.ph, k1);
        for (double eps : {1e-12, 1e-8}) {
            double y[3], d[3], t, hn = 0;
            int st = -1;
            double h = 1e26;
            // follow the suggested step until an attempt is accepted without a retry at this h
            for (int k = 0; k < 40; k++) {
                evolve_step(s.x, y0, h, s.x + 1e28 * s.dir, k1, 1, rho, Mtot, eps, s.dir, s.ph, y, d, t, hn, st);
                if (st == 0 && std::fabs(t - s.x - h) <= 1e-9 * h) break;
                h = std::fabs(t - s.x);
            }
            std::printf("%-12s eps %.0e: t0 %.17g r %.17g P %.17g T %.17g | k1 %.17g %.17g %.17g | rho %.17g | accepted h %.6g (h_next %.6g) dy/y %.2e %.2e\n",
                        s.name, eps, s.x, s.r, s.P, s.T, k1[0], k1[1], k1[2], rho, h, hn, std::fabs(y[0] / s.r - 1), std::fabs(y[1] / s.P - 1));
        }
    }
}
