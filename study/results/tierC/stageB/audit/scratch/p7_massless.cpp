#include "common.hpp"
int main() {
  constexpr double ME = 5.9722E27;
  std::printf("water mass (g) of 1 - fc - fm at fm = 1 - fc (M = 1.039):\n");
  for (double fc : {0.1, 0.2, 0.25, 0.3, 0.307, 0.33, 0.35, 0.4, 0.47, 0.5, 0.6, 0.7, 0.9}) {
    double fm = 1.0 - fc;   // the user's "fm = 1 - fc" computed in double
    double fmlit = 0; // decimal literal of 1-fc
    char buf[64]; std::snprintf(buf, sizeof buf, "%.10g", 1.0 - fc); fmlit = std::atof(buf);
    double M = 1.039;
    std::printf("  fc=%.3f: (1-fc)-(1-fc) -> Mw*ME = %.3e g ; literal fm=%s -> Mw*ME = %.3e g%s\n", fc, (1.0 - fc - fm) * M * ME, buf,
      (1.0 - fc - fmlit) * M * ME, ((1.0 - fc - fmlit) * M * ME >= 1) ? "  <-- water layer NOT skipped" : "");
  }
  // effect on F and dF/dfm at a two-layer (core+mantle) trial point
  double Rp = 6.2e8, Pc = 3.5e12, Tc = 1200, M = 1.039;
  for (auto [fc, fm] : std::vector<std::pair<double,double>>{{0.3, 0.7}, {0.3, std::nextafter(0.7, 0.0)}, {0.3, 0.7 - 1e-9}}) {
    auto F = shot<double>(Rp, Pc, Tc, M, fc, fm);
    auto Fd = shot<dual<double>>(dual<double>(Rp), dual<double>(Pc), dual<double>(Tc), dual<double>(M), dual<double>(fc), dual<double>(fm, 1.0));
    auto Fc = shot<dual<double>>(dual<double>(Rp), dual<double>(Pc), dual<double>(Tc), dual<double>(M), dual<double>(fc, 1.0), dual<double>(fm));
    std::printf(" fc=%.17g fm=%.17g Mw*ME=%.3e: F=% .10e % .10e % .10e\n    dF/dfm = % .6e % .6e % .6e\n    dF/dfc = % .6e % .6e % .6e\n", fc, fm, (1 - fc - fm) * M * ME,
      F[0], F[1], F[2], Fd[0].d, Fd[1].d, Fd[2].d, Fc[0].d, Fc[1].d, Fc[2].d);
  }
  // mantle skip at fm = 0 vs a tiny mantle
  const Root& r = kRoots[11];
  for (double fm : {0.0, 1e-300, 1e-12, 1e-9, 1e-6}) {
    auto Fd = shot<dual<double>>(dual<double>(r.Rp), dual<double>(r.Pc), dual<double>(r.Tc), dual<double>(r.M), dual<double>(r.fc), dual<double>(fm, 1.0));
    std::printf(" root11 fm=%.0e: F=% .6e % .6e % .6e  dF/dfm = % .6e % .6e % .6e\n", fm, Fd[0].v, Fd[1].v, Fd[2].v, Fd[0].d, Fd[1].d, Fd[2].d);
  }
}
