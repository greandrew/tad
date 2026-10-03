#include "common.hpp"
#include <cstdlib>
#include <random>
// Native-units V1 (DESIGN §9 criterion) at one root with a forward-mode reference adjoint (xbar_i = sum_o ybar_o dF_o/dx_i
// from f<dual>), per output o (ybar = e_o). FD on f<long double>, h_i = eps^(1/3) max(|x_i|, D_i); r_i from one split.
int main(int argc, char** argv) {
  int k = std::atoi(argv[1]);
  const Root& r = kRoots[k];
  double x[6] = {r.Rp, r.Pc, r.Tc, r.M, r.fc, r.fm};
  const char* nm[6] = {"Rp", "Pc", "Tc", "M", "fc", "fm"};
  double D[6] = {8.5e8, 6e12, 1000, 1.2, 0.5, 0.65};   // max(|lo|,|hi|) of a plausible domain
  std::mt19937_64 g(7);
  auto Fx = shot<double>(x[0], x[1], x[2], x[3], x[4], x[5]);
  for (int i = 0; i < 6; i++) {
    dual<double> z[6], a[6], b[6];
    double u[6]; for (int j = 0; j < 6; j++) u[j] = std::uniform_real_distribution<double>(-1, 1)(g);
    for (int j = 0; j < 6; j++) { z[j] = dual<double>(x[j], i == j); a[j] = dual<double>(x[j], u[j]); b[j] = dual<double>(x[j], (i == j) - u[j]); }
    auto Fd = shot<dual<double>>(z[0], z[1], z[2], z[3], z[4], z[5]);
    auto Fa = shot<dual<double>>(a[0], a[1], a[2], a[3], a[4], a[5]);
    auto Fb = shot<dual<double>>(b[0], b[1], b[2], b[3], b[4], b[5]);
    long double h = std::cbrt(2.220446049250313e-16) * std::max(std::fabs(x[i]), D[i]);
    long double xp[6], xm[6]; for (int j = 0; j < 6; j++) { xp[j] = x[j]; xm[j] = x[j]; }
    xp[i] += h; xm[i] -= h;
    auto Fp = shot<long double>(xp[0], xp[1], xp[2], xp[3], xp[4], xp[5]);
    auto Fm = shot<long double>(xm[0], xm[1], xm[2], xm[3], xm[4], xm[5]);
    for (int o = 0; o < 3; o++) {
      double fd = double((Fp[o] - Fm[o]) / (xp[i] - xm[i]));
      double ad = Fd[o].d, rr = std::fabs(ad - (Fa[o].d + Fb[o].d));
      double ref = std::max({1.0, std::fabs(fd), std::fabs(Fx[o]) / D[i]});
      double bound = std::max(1e-6 * ref, 10 * rr);
      std::printf("  F%d/%-2s ad=% .6e fd=% .6e |err|=%.1e bound=%.1e %s  (err relative to |ad| %.1e; err*D_i %.1e)\n", o, nm[i], ad, fd,
        std::fabs(fd - ad), bound, std::fabs(fd - ad) <= bound ? "pass" : "FAIL", std::fabs(fd - ad) / std::fabs(ad), std::fabs(fd - ad) * D[i]);
    }
  }
}
