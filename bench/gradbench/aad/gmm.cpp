// GradBench `gmm` eval for the aad tool. objective = sum_i gmm_loglik(x_i) + sum_k gmm_log_wishart(k)
// - K log Gamma_D(n/2): the per-point and per-component forward functions live in
// src/forward/gradbench/ and are generic in the scalar type; this driver only owns the data, the two
// sums and the constant log-gamma normaliser (which needs lgamma, absent from aad's math library).
// aad v0.x needs compile-time trip counts (DESIGN.md R5), so D and K are template parameters and the
// driver dispatches the runtime (d, k) onto GradBench's default grid d in {2,10,20,32,64},
// k in {5,10,25,50,100}; any other pair is reported as unsupported. The jacobian is wired in Session A3.
#include "gradbench/main.hpp"
#include "json.hpp"
#include <aad/aad.hpp>
#include "src/forward/gradbench/gmm_loglik.hpp"
#include "src/forward/gradbench/gmm_log_wishart.hpp"

#include <cmath>
#include <functional>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace gmm_aad {

struct Input {
  int d, k, n, m;
  double gamma;
  std::vector<std::vector<double>> x, mu, q, l;
  std::vector<double> alpha;
};

void from_json(const nlohmann::json& j, Input& p) {
  j.at("d").get_to(p.d);
  j.at("k").get_to(p.k);
  j.at("n").get_to(p.n);
  j.at("m").get_to(p.m);
  j.at("gamma").get_to(p.gamma);
  j.at("x").get_to(p.x);
  j.at("alpha").get_to(p.alpha);
  j.at("mu").get_to(p.mu);
  j.at("q").get_to(p.q);
  j.at("l").get_to(p.l);
}

// log of the multivariate gamma function Gamma_D(a) = pi^(D(D-1)/4) prod_{j=1..D} Gamma(a + (1-j)/2).
inline double log_mvgamma(int D, double a) {
  double r = 0.25 * D * (D - 1) * std::log(M_PI);
  for (int j = 1; j <= D; ++j) r += std::lgamma(a + 0.5 * (1 - j));
  return r;
}

template <int D, int K>
struct Data {
  static constexpr int L = D * (D - 1) / 2;
  struct Point { double v[D]; };
  double alpha[K], mu[K * D], q[K * D], l[K * L];
  std::vector<Point> x;
  double gamma;
  int    m;
};

template <int D, int K>
std::function<double()> make_objective(const Input& in) {
  auto p = std::make_shared<Data<D, K>>();
  constexpr int L = Data<D, K>::L;
  for (int k = 0; k < K; ++k) {
    p->alpha[k] = in.alpha[k];
    for (int j = 0; j < D; ++j) { p->mu[k * D + j] = in.mu[k][j]; p->q[k * D + j] = in.q[k][j]; }
    for (int t = 0; t < L; ++t) p->l[k * L + t] = in.l[k][t];
  }
  p->x.resize(in.n);
  for (int i = 0; i < in.n; ++i)
    for (int j = 0; j < D; ++j) p->x[i].v[j] = in.x[i][j];
  p->gamma = in.gamma;
  p->m     = in.m;
  const double log_norm = -K * log_mvgamma(D, 0.5 * (D + in.m + 1));
  return [p, log_norm]() {
    double s = 0;
    for (const auto& xi : p->x) s += gmm_loglik<D, K>(p->alpha, p->mu, p->q, p->l, xi.v);
    for (int k = 0; k < K; ++k) s += gmm_log_wishart<D, K>(k, p->q, p->l, p->gamma, p->m);
    return s + log_norm;
  };
}

template <int D, int... Ks>
std::function<double()> dispatch_k(const Input& in) {
  std::function<double()> f;
  ((in.k == Ks ? (void)(f = make_objective<D, Ks>(in)) : (void)0), ...);
  return f;
}

inline std::function<double()> dispatch(const Input& in) {
  std::function<double()> f;
#define AAD_GMM_D(DD) if (in.d == DD) f = dispatch_k<DD, 5, 10, 25, 50, 100>(in);
  AAD_GMM_D(2) AAD_GMM_D(10) AAD_GMM_D(20) AAD_GMM_D(32) AAD_GMM_D(64)
#undef AAD_GMM_D
  if (!f)
    throw std::runtime_error("aad gmm: (d, k) = (" + std::to_string(in.d) + ", " + std::to_string(in.k) +
                             ") is outside the compiled grid d in {2,10,20,32,64}, k in {5,10,25,50,100}");
  return f;
}

class Objective : public Function<Input, double> {
  std::function<double()> _f;
public:
  Objective(Input& input) : Function(input), _f(dispatch(input)) {}
  void compute(double& output) { output = _f(); }
};

}  // namespace gmm_aad

int main(int argc, char* argv[]) {
  return generic_main(argc, argv, {{"objective", function_main<gmm_aad::Objective>}});
}
