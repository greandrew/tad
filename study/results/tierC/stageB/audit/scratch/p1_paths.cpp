#include "common.hpp"
int main() {
  int k = 0;
  for (const auto& r : kRoots) {
    g_il = IlTrace{}; g_il.on = 1;
    std::printf("== root %d M=%.5f fc=%.3f fm=%.3f\n", k, r.M, r.fc, r.fm);
    double t0 = now();
    auto F = shot<double>(r.Rp, r.Pc, r.Tc, r.M, r.fc, r.fm);
    double t1 = now();
    std::printf(" F = %.3e %.3e %.3e  t=%.3fs steps=%d switches=%d refine=%d nobracket=%d newton_cap=%d(worst %.2e) clamped=%d dunaeva=%d badfunc_halve=%d\n",
      F[0], F[1], F[2], t1 - t0, g_il.steps, g_il.switches, g_il.refine, g_il.nobracket, g_il.newton_cap, g_il.worst_g, g_il.clamped, g_il.dunaeva, g_il.badfunc_halve);
    if (k == 0) {
      g_il.on = 0;
      double a = now(); auto Fd = shot<dual<double>>(dual<double>(r.Rp, 0), dual<double>(r.Pc,0), dual<double>(r.Tc,0), dual<double>(r.M,0), dual<double>(r.fc,1), dual<double>(r.fm,0));
      double b = now(); auto Fl = shot<long double>(r.Rp, r.Pc, r.Tc, r.M, r.fc, r.fm);
      double c = now();
      std::printf(" dual t=%.3fs (dF/dfc = %.6e %.6e %.6e), long double t=%.3fs F=%.3Le %.3Le %.3Le\n", b - a, Fd[0].d, Fd[1].d, Fd[2].d, c - b, Fl[0], Fl[1], Fl[2]);
    }
    ++k;
  }
}
