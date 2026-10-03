#include "common.hpp"
#include <cstdlib>
int main(int argc, char** argv) {
  int k = std::atoi(argv[1]); g_probe_q = std::atoi(argv[2]); g_probe_layer = std::atoi(argv[3]); int i = std::atoi(argv[4]);
  const Root& r = kRoots[k];
  double x[6] = {r.Rp, r.Pc, r.Tc, r.M, r.fc, r.fm};
  double scale[6] = {r.Rp, r.Pc, r.Tc, r.M, 1.0, 1.0};
  dual<double> z[6];
  for (int j = 0; j < 6; j++) z[j] = dual<double>(x[j], i == j ? 1.0 : 0.0);
  auto Fd = shot<dual<double>>(z[0], z[1], z[2], z[3], z[4], z[5]);
  double J[3] = {Fd[0].d * scale[i], Fd[1].d * scale[i], Fd[2].d * scale[i]};
  double nJ = std::max({std::fabs(J[0]), std::fabs(J[1]), std::fabs(J[2])});
  double h = 1e-5 * scale[i]; double xp[6], xm[6];
  for (int j = 0; j < 6; j++) { xp[j] = x[j]; xm[j] = x[j]; }
  xp[i] += h; xm[i] -= h;
  auto Fp = shot<double>(xp[0], xp[1], xp[2], xp[3], xp[4], xp[5]), Fm = shot<double>(xm[0], xm[1], xm[2], xm[3], xm[4], xm[5]);
  double e = 0; for (int o = 0; o < 3; o++) e = std::max(e, std::fabs((Fp[o] - Fm[o]) / (xp[i] - xm[i]) * scale[i] - J[o]));
  std::printf("root %d q=%d layer=%d input %d: gap %.2e\n", k, g_probe_q, g_probe_layer, i, e / nJ);
}
