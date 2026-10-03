// shot_fd — dF/dtheta of one shot_residual at a fixed x: dual<double> vs central differences (experimenter code,
// study/tierC/stageB). shot_fd M fc fm Rp Pc Tc ode_tol Tsurf
#include <aad/aad.hpp>
#include "src/forward/tierC/shot_residual.hpp"
#include <cstdio>
#include <cstdlib>
#include <initializer_list>
int main(int argc, char** argv) {
    if (argc < 9) return 2;
    double th[3] = {std::atof(argv[1]), std::atof(argv[2]), std::atof(argv[3])};
    const double x[3] = {std::atof(argv[4]), std::atof(argv[5]), std::atof(argv[6])}, tol = std::atof(argv[7]), Ts = std::atof(argv[8]);
    using D = aad::dual<double>;
    const char* nm[3] = {"M", "fc", "fm"};
    for (int k = 0; k < 3; k++) {
        D t[3] = {D(th[0]), D(th[1]), D(th[2])};
        t[k].d = 1;
        if (th[2] + th[1] == 1.0 && k == 1) t[2].d = -1;   // the two-layer planet: fm = 1 - fc moves with fc
        if (th[2] + th[1] == 1.0 && k == 2) continue;
        D F[3];
        shot_residual<D>(D(x[0]), D(x[1]), D(x[2]), t[0], t[1], t[2], D(Ts), D(1e5), D(tol), F);
        std::printf("d/d%-2s dual %.10e %.10e %.10e\n", nm[k], F[0].d, F[1].d, F[2].d);
        for (double h : {1e-4, 1e-5, 1e-6}) {
            double p[3] = {th[0], th[1], th[2]}, m[3] = {th[0], th[1], th[2]};
            const double st = (k == 0 ? h * th[0] : h);
            p[k] += st;
            m[k] -= st;
            if (th[2] + th[1] == 1.0 && k == 1) { p[2] = 1.0 - p[1]; m[2] = 1.0 - m[1]; }
            double Fp[3], Fm[3];
            shot_residual<double>(x[0], x[1], x[2], p[0], p[1], p[2], Ts, 1e5, tol, Fp);
            shot_residual<double>(x[0], x[1], x[2], m[0], m[1], m[2], Ts, 1e5, tol, Fm);
            std::printf("   h %.0e rel err", h);
            for (int i = 0; i < 3; i++) {
                const double fd = (Fp[i] - Fm[i]) / (2 * st);
                std::printf(" %.2e", std::fabs(fd - F[i].d) / std::fabs(F[i].d));
            }
            std::printf("\n");
        }
    }
    const char* xn[3] = {"Rp", "Pc", "Tc"};
    for (int k = 0; k < 3; k++) {
        D xs[3] = {D(x[0]), D(x[1]), D(x[2])};
        xs[k].d = 1;
        D F[3];
        shot_residual<D>(xs[0], xs[1], xs[2], D(th[0]), D(th[1]), D(th[2]), D(Ts), D(1e5), D(tol), F);
        std::printf("d/d%-2s dual %.10e %.10e %.10e\n", xn[k], F[0].d, F[1].d, F[2].d);
        for (double h : {1e-4, 1e-5, 1e-6}) {
            double p[3] = {x[0], x[1], x[2]}, m[3] = {x[0], x[1], x[2]};
            p[k] += h * x[k];
            m[k] -= h * x[k];
            double Fp[3], Fm[3];
            shot_residual<double>(p[0], p[1], p[2], th[0], th[1], th[2], Ts, 1e5, tol, Fp);
            shot_residual<double>(m[0], m[1], m[2], th[0], th[1], th[2], Ts, 1e5, tol, Fm);
            std::printf("   h %.0e rel err", h);
            for (int i = 0; i < 3; i++) {
                const double fd = (Fp[i] - Fm[i]) / (2 * h * x[k]);
                std::printf(" %.2e", std::fabs(fd - F[i].d) / std::fabs(F[i].d));
            }
            std::printf("\n");
        }
    }
}
