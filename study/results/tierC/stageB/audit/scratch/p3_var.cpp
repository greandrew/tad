#include "common.hpp"
#include <cstdlib>
int main(int argc, char** argv) {
  int k = std::atoi(argv[1]); double tol = std::atof(argv[2]);
  const Root& r = kRoots[k];
  double x[6] = {r.Rp, r.Pc, r.Tc, r.M, r.fc, r.fm};
  const char* nm[6] = {"Rp", "Pc", "Tc", "M", "fc", "fm"};
  double scale[6] = {r.Rp, r.Pc, r.Tc, r.M, 1.0, 1.0};
  auto F0 = shot<double>(x[0], x[1], x[2], x[3], x[4], x[5], tol);
  std::printf("root %d tol %.0e F=%.2e %.2e %.2e\n", k, tol, F0[0], F0[1], F0[2]);
  for (int i : {0, 3, 4, 5}) {
    dual<double> z[6];
    for (int j = 0; j < 6; j++) z[j] = dual<double>(x[j], i == j ? 1.0 : 0.0);
    auto Fd = shot<dual<double>>(z[0], z[1], z[2], z[3], z[4], z[5], tol);
    double J[3] = {Fd[0].d * scale[i], Fd[1].d * scale[i], Fd[2].d * scale[i]};
    double nJ = std::max({std::fabs(J[0]), std::fabs(J[1]), std::fabs(J[2])});
    std::printf("  %s:", nm[i]);
    for (double rel : {1e-4, 1e-5, 1e-6}) {
      double h = rel * scale[i]; double xp[6], xm[6];
      for (int j = 0; j < 6; j++) { xp[j] = x[j]; xm[j] = x[j]; }
      xp[i] += h; xm[i] -= h; if (i == 5 && x[5] == 0) xm[i] = 0;
      auto Fp = shot<double>(xp[0], xp[1], xp[2], xp[3], xp[4], xp[5], tol), Fm = shot<double>(xm[0], xm[1], xm[2], xm[3], xm[4], xm[5], tol);
      double e = 0; for (int o = 0; o < 3; o++) e = std::max(e, std::fabs((Fp[o] - Fm[o]) / (xp[i] - xm[i]) * scale[i] - J[o]));
      std::printf("  h%.0e %.2e", rel, e / nJ);
    }
    std::printf("\n");
  }
}
