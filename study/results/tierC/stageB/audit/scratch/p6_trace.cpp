#include "common.hpp"
#include <cstdlib>
template <class S> std::array<S,4> water(S Rp, const Root& r, double tol) {
  constexpr double G = 6.67384E-8, ME = 5.9722E27;
  S M = S(r.M), fc = S(r.fc), fm = S(r.fm);
  S Mc = fc * M, Mm = fm * M, Mw = (S(1) - fc - fm) * M; S Mtot = (Mc + Mm + Mw) * S(ME);
  S Mfit = S(0.2) * Mtot; S P0 = S(P0S), Ts = S(TS);
  S rs = eos_density(P0, Ts, S(-1), 7);
  S ho = P0 * aad::pow(Rp, S(4)) / (S(1000 * G) * Mtot);
  S y[3] = {Rp, P0, Ts}; S out[4]; aad::scalar_t<S> ctl[4];
  integrate_layer(Mtot - Mtot, y, ho, rs, aad::min(Mtot - Mfit, Mw * S(ME)), Mtot, S(1e15), S(tol), -1, 2, 7, out, ctl);
  return {out[0], out[1], out[2], out[3]};
}
int main(int argc, char** argv) {
  int k = std::atoi(argv[1]); g_il.every = std::atoi(argv[2]);
  const Root& r = kRoots[k];
  g_il.on = 1;
  auto Wd = water<dual<double>>(dual<double>(r.Rp, r.Rp), r, 1e-12);
  std::printf("end T=%.6f dT=%.6e\n", Wd[3].v, Wd[3].d);
}
