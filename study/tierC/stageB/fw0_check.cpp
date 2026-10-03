// fw0_check — Stage B's shot_residual at f_water = 0 (f_m = 1 - f_c) against Stage A's, bitwise (experimenter
// code, study/tierC/stageB). Built twice: -DSTAGEA with -I stageA (the Stage A headers, 9 arguments) and without
// (the repository's Stage B headers, 10 arguments). Reads rows "Rp Pc Tc M fc Tsurf P0 ode_tol" on stdin, prints
// F and the dual tangents along each of (Rp, Pc, Tc, M, fc) in hexfloat; the two outputs must be identical.
#include <aad/aad.hpp>
#include "src/forward/tierC/shot_residual.hpp"
#include <cstdio>

template <class S>
void call(S Rp, S Pc, S Tc, S M, S fc, S Ts, S P0, S tol, S (&F)[3]) {
#ifdef STAGEA
    shot_residual(Rp, Pc, Tc, M, fc, Ts, P0, tol, F);
#else
    shot_residual(Rp, Pc, Tc, M, fc, S(1) - fc, Ts, P0, tol, F);
#endif
}

int main() {
    using D = aad::dual<double>;
    double g[8];
    while (std::scanf("%lf %lf %lf %lf %lf %lf %lf %lf", g, g + 1, g + 2, g + 3, g + 4, g + 5, g + 6, g + 7) == 8) {
        double F[3];
        call(g[0], g[1], g[2], g[3], g[4], g[5], g[6], g[7], F);
        std::printf("%a %a %a", F[0], F[1], F[2]);
        for (int k = 0; k < 5; k++) {
            D x[5];
            for (int j = 0; j < 5; j++) x[j] = D(g[j], j == k ? 1.0 : 0.0);
            D Fd[3];
            call(x[0], x[1], x[2], x[3], x[4], D(g[5]), D(g[6]), D(g[7]), Fd);
            std::printf(" | %a %a %a", Fd[0].d, Fd[1].d, Fd[2].d);
        }
        std::printf("\n");
    }
}
