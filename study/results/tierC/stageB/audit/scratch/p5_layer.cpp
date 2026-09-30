#include "common.hpp"
#include <cstdlib>
// Outside-in water layer of shot_residual at a root, as a function of Rp alone: dual vs FD of (m, r, P, T) at the end.
template <class S> std::array<S,4> water(S Rp, const Root& r, double tol) {
  constexpr double G = 6.67384E-8, ME = 5.9722E27;
  S M = S(r.M), fc = S(r.fc), fm = S(r.fm);
  S Mc = fc * M, Mm = fm * M, Mw = (S(1) - fc - fm) * M; S Mtot = (Mc + Mm + Mw) * S(ME);
  S Mfit = S(0.2) * Mtot;
  S P0 = S(P0S), Ts = S(TS);
  S rs = eos_density(P0, Ts, S(-1), 7);
  S ho = P0 * aad::pow(Rp, S(4)) / (S(1000 * G) * Mtot);
  S y[3] = {Rp, P0, Ts}; S out[4]; aad::scalar_t<S> ctl[4];
  integrate_layer(Mtot - Mtot, y, ho, rs, aad::min(Mtot - Mfit, Mw * S(ME)), Mtot, S(1e15), S(tol), -1, 2, 7, out, ctl);
  return {out[0], out[1], out[2], out[3]};
}
int main(int argc, char** argv) {
  int k = std::atoi(argv[1]); double tol = std::atof(argv[2]);
  const Root& r = kRoots[k];
  auto Wd = water<dual<double>>(dual<double>(r.Rp, r.Rp), r, tol);
  auto W0 = water<double>(r.Rp, r, tol);
  std::printf("root %d tol %.0e water end m=%.6e r=%.6e P=%.6e T=%.6f\n", k, tol, W0[0], W0[1], W0[2], W0[3]);
  std::printf("  dual d/dlnRp: r %.10e P %.10e T %.10e\n", Wd[1].d, Wd[2].d, Wd[3].d);
  for (double rel : {1e-4, 1e-5, 1e-6}) {
    auto Wp = water<double>(r.Rp * (1 + rel), r, tol), Wm = water<double>(r.Rp * (1 - rel), r, tol);
    double fd[3]; for (int o = 1; o < 4; o++) fd[o-1] = (Wp[o] - Wm[o]) / (2 * rel);
    std::printf("  fd h=%.0e    r %.10e P %.10e T %.10e | rel gaps %.1e %.1e %.1e\n", rel, fd[0], fd[1], fd[2],
      std::fabs(fd[0]/Wd[1].d-1), std::fabs(fd[1]/Wd[2].d-1), std::fabs(fd[2]/Wd[3].d-1));
  }
}
