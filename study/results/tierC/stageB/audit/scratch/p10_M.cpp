#include "common.hpp"
#include <cstdlib>
int main(int argc, char** argv) {
  int k = std::atoi(argv[1]);
  const Root& r = kRoots[k];
  auto Fd = shot<dual<double>>(dual<double>(r.Rp), dual<double>(r.Pc), dual<double>(r.Tc), dual<double>(r.M, 1.0), dual<double>(r.fc), dual<double>(r.fm));
  for (double hr : {7.3e-6 / 1.2, 3e-5, 1e-4}) {
    long double h = hr * 1.2;
    auto Fp = shot<long double>(r.Rp, r.Pc, r.Tc, (long double)r.M + h, r.fc, r.fm);
    auto Fm = shot<long double>(r.Rp, r.Pc, r.Tc, (long double)r.M - h, r.fc, r.fm);
    auto Gp = shot<double>(r.Rp, r.Pc, r.Tc, r.M + double(h), r.fc, r.fm);
    auto Gm = shot<double>(r.Rp, r.Pc, r.Tc, r.M - double(h), r.fc, r.fm);
    std::printf("root %d h=%.1Le:", k, h);
    for (int o = 0; o < 3; o++) {
      double fdl = double((Fp[o] - Fm[o]) / (2 * h)), fdd = (Gp[o] - Gm[o]) / (2 * double(h));
      std::printf("  F%d ad-fdLD %.1e ad-fdD %.1e", o, std::fabs(Fd[o].d - fdl) / std::fabs(Fd[o].d), std::fabs(Fd[o].d - fdd) / std::fabs(Fd[o].d));
    }
    std::printf("\n");
  }
}
