#include "common.hpp"
#include <cstdlib>
// dual vs central FD (double) h-sweep at converged roots, all six differentiated inputs.
int main(int argc, char** argv) {
  int k = std::atoi(argv[1]);
  const Root& r = kRoots[k];
  double x[6] = {r.Rp, r.Pc, r.Tc, r.M, r.fc, r.fm};
  const char* nm[6] = {"Rp", "Pc", "Tc", "M", "fc", "fm"};
  double scale[6] = {r.Rp, r.Pc, r.Tc, r.M, 1.0, 1.0};
  auto f = [&](const double* z) { return shot<double>(z[0], z[1], z[2], z[3], z[4], z[5]); };
  std::printf("== root %d fc=%.3f fm=%.3f\n", k, r.fc, r.fm);
  for (int i = 0; i < 6; i++) {
    dual<double> z[6];
    for (int j = 0; j < 6; j++) z[j] = dual<double>(x[j], i == j ? 1.0 : 0.0);
    auto Fd = shot<dual<double>>(z[0], z[1], z[2], z[3], z[4], z[5]);
    double J[3] = {Fd[0].d * scale[i], Fd[1].d * scale[i], Fd[2].d * scale[i]};   // per unit relative (or absolute fraction)
    double nJ = std::max({std::fabs(J[0]), std::fabs(J[1]), std::fabs(J[2])});
    std::printf(" %s: dual*scale = % .8e % .8e % .8e\n", nm[i], J[0], J[1], J[2]);
    bool onesided = (i == 5 && x[5] == 0.0);
    for (double rel : {1e-2, 1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8}) {
      double h = rel * scale[i];
      double xp[6], xm[6];
      for (int j = 0; j < 6; j++) { xp[j] = x[j]; xm[j] = x[j]; }
      xp[i] += h; if (!onesided) xm[i] -= h;
      auto Fp = f(xp), Fm = f(xm);
      double hh = xp[i] - xm[i];
      double e = 0, fd[3];
      for (int o = 0; o < 3; o++) { fd[o] = (Fp[o] - Fm[o]) / hh * scale[i]; e = std::max(e, std::fabs(fd[o] - J[o])); }
      std::printf("   h=%.0e%s fd = % .8e % .8e % .8e  max|fd-dual|/max|dual| = %.2e\n", rel, onesided ? "(1-sided)" : "", fd[0], fd[1], fd[2], e / nJ);
    }
  }
}
