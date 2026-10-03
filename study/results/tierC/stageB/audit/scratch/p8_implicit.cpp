#include "common.hpp"
#include <cstdlib>
// Implicit-function gradient of the root (Rp, Pc, Tc) w.r.t. (M, fc, fm) from dual Jacobians, vs FD of re-solved roots.
using V3 = std::array<double,3>;
static void jac(const double* x, const double* th, double J[3][6], V3& F) {
  for (int i = 0; i < 6; i++) {
    dual<double> z[6];
    for (int j = 0; j < 3; j++) z[j] = dual<double>(x[j], i == j ? 1.0 : 0.0);
    for (int j = 0; j < 3; j++) z[3 + j] = dual<double>(th[j], i == 3 + j ? 1.0 : 0.0);
    auto Fd = shot<dual<double>>(z[0], z[1], z[2], z[3], z[4], z[5]);
    for (int o = 0; o < 3; o++) { J[o][i] = Fd[o].d; F[o] = Fd[o].v; }
  }
}
static V3 solve3(double A[3][3], V3 b) {
  double M[3][4]; for (int i = 0; i < 3; i++) { for (int j = 0; j < 3; j++) M[i][j] = A[i][j]; M[i][3] = b[i]; }
  for (int c = 0; c < 3; c++) { int p = c; for (int r = c + 1; r < 3; r++) if (std::fabs(M[r][c]) > std::fabs(M[p][c])) p = r;
    for (int j = 0; j < 4; j++) std::swap(M[c][j], M[p][j]);
    for (int r = 0; r < 3; r++) if (r != c) { double f = M[r][c] / M[c][c]; for (int j = 0; j < 4; j++) M[r][j] -= f * M[c][j]; } }
  return {M[0][3] / M[0][0], M[1][3] / M[1][1], M[2][3] / M[2][2]};
}
static int g_evals = 0;
static V3 root(V3 x, const double* th) {
  for (int it = 0; it < 8; it++) {
    double J[3][6]; V3 F; jac(x.data(), th, J, F); g_evals += 3;
    double A[3][3]; for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) A[i][j] = J[i][j];
    V3 dx = solve3(A, F);
    double m = 0; for (int j = 0; j < 3; j++) { x[j] -= dx[j]; m = std::max(m, std::fabs(dx[j] / x[j])); }
    if (m < 1e-12) break;
  }
  return x;
}
int main(int argc, char** argv) {
  int k = std::atoi(argv[1]); double rel = std::atof(argv[2]);
  const Root& r = kRoots[k];
  V3 x = {r.Rp, r.Pc, r.Tc}; double th[3] = {r.M, r.fc, r.fm};
  x = root(x, th);
  double J[3][6]; V3 F; jac(x.data(), th, J, F);
  double A[3][3]; for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) A[i][j] = J[i][j];
  const char* nm[3] = {"M", "fc", "fm"};
  std::printf("root %d: Rp=%.10e Pc=%.10e Tc=%.8f |F|=%.1e\n", k, x[0], x[1], x[2], std::max({std::fabs(F[0]), std::fabs(F[1]), std::fabs(F[2])}));
  for (int t = 0; t < 3; t++) {
    V3 b = {J[0][3 + t], J[1][3 + t], J[2][3 + t]};
    V3 g = solve3(A, b); for (auto& v : g) v = -v;   // dx/dtheta
    double h = rel * (t == 0 ? th[0] : 1.0);
    double tp[3] = {th[0], th[1], th[2]}, tm[3] = {th[0], th[1], th[2]};
    tp[t] += h; tm[t] -= h; bool one = (t == 2 && th[2] == 0.0); if (one) tm[t] = th[t];
    V3 xp = root(x, tp), xm = root(x, tm);
    double hh = tp[t] - tm[t];
    std::printf("  d/d%-2s implicit: dlnRp % .10e dlnPc % .10e dTc % .10e\n", nm[t], g[0] / x[0], g[1] / x[1], g[2]);
    std::printf("        FD root%s: dlnRp % .10e dlnPc % .10e dTc % .10e  rel gap Rp %.1e Pc %.1e Tc %.1e\n", one ? "(1-sided)" : "",
      (xp[0] - xm[0]) / hh / x[0], (xp[1] - xm[1]) / hh / x[1], (xp[2] - xm[2]) / hh,
      std::fabs((xp[0] - xm[0]) / hh / g[0] - 1), std::fabs((xp[1] - xm[1]) / hh / g[1] - 1), std::fabs((xp[2] - xm[2]) / hh / g[2] - 1));
  }
  std::printf("  shots used ~%d\n", g_evals + 6);
}
