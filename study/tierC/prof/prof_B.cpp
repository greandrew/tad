// study/tierC/prof/prof_B.cpp — where the time of the Stage B shot_residual_adj goes (Session C4; a copy of the
// Stage A tool prof.cpp, which stays unchanged). Built against the profiling copy of the Stage B headers
// (instrument_prof.py on the repository, prof.hpp force-included): one primal three-layer shot and one
// shot_residual_adj at Rice's median root B1 (218 K, legacy hydrosphere, ODE tolerance 1e-12), then per Tier C
// function and path (primal on double, primal on dual, adjoint): calls and exclusive time. The profiling
// scopes cost ~20 ns each, so the times are the instrumented program's; the counts are exact. Prints JSON.
#include <aad/aad.hpp>
#include "src/forward/tierC/shot_residual.hpp"
#include "src/adjoint/shot_residual_adj.hpp"

#include <chrono>
#include <cstdio>
#include <fstream>
#include <string>
#include <vector>

namespace {
const char* names[12] = {"debye3", "rkf45_hnew", "mode8_loglik", "eos_press", "eos_dP", "eos_density", "eos_dTdm", "hydro_rhs",
                         "rkf45_step", "evolve_step", "integrate_layer", "shot_residual"};
const double x_b1[6] = {664919796.34522021, 4393545561936.3188, 533.05205975497233, 1.039, 0.307, 0.624};

double ticks_per_s() {
    const auto c0 = std::chrono::steady_clock::now();
    const unsigned long long t0 = __rdtsc();
    while (std::chrono::steady_clock::now() - c0 < std::chrono::milliseconds(200)) {}
    const unsigned long long t1 = __rdtsc();
    return double(t1 - t0) / std::chrono::duration<double>(std::chrono::steady_clock::now() - c0).count();
}

void dump(const char* label, double tps, double wall) {
    std::printf("  \"%s\": {\"wall_s\": %.6f, \"functions\": {", label, wall);
    for (int i = 0; i < 12; i++) {
        std::printf("%s\"%s\": {\"primal_calls\": %ld, \"dual_calls\": %ld, \"adjoint_calls\": %ld, \"primal_excl_s\": %.6f, \"adjoint_excl_s\": %.6f}",
                    i ? ", " : "", names[i], tierc_prof::calls[i][0], tierc_prof::calls[i][2], tierc_prof::calls[i][1],
                    tierc_prof::excl[i][0] / tps, tierc_prof::excl[i][1] / tps);
    }
    std::printf("}}");
}
}  // namespace

int main() {
    const double tps = ticks_per_s();
    std::printf("{\"point\": \"B1 root (M 1.039, fc 0.307, fm 0.624, 218 K)\", \"ode_tol\": 1e-12, \"ticks_per_s\": %.6g,\n", tps);
    double F[3];
    shot_residual<double>(x_b1[0], x_b1[1], x_b1[2], x_b1[3], x_b1[4], x_b1[5], 218.0, 1e5, 1e-12, F);   // warm-up
    tierc_prof::reset();
    auto t0 = std::chrono::steady_clock::now();
    shot_residual<double>(x_b1[0], x_b1[1], x_b1[2], x_b1[3], x_b1[4], x_b1[5], 218.0, 1e5, 1e-12, F);
    double w = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    dump("primal_shot", tps, w);
    std::printf(",\n");
    aad::ad<double> a[6] = {aad::ad<double>(x_b1[0]), aad::ad<double>(x_b1[1]), aad::ad<double>(x_b1[2]), aad::ad<double>(x_b1[3]),
                            aad::ad<double>(x_b1[4]), aad::ad<double>(x_b1[5])},
                    Fa[3];
    for (auto& f : Fa) f.a = 1.0;
    tierc_prof::reset();
    t0 = std::chrono::steady_clock::now();
    shot_residual_adj<double>(a[0], a[1], a[2], a[3], a[4], a[5], 218.0, 1e5, 1e-12, Fa);
    w = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    dump("shot_residual_adj", tps, w);
    std::printf("\n}\n");
    return 0;
}
