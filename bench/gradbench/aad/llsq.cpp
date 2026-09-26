// GradBench `llsq` eval for the aad tool: y(x) = sum_i llsq_term(x, t_i), t_i = -1 + i*2/(n-1)
// (cmpad llsq_obj), one registered forward function llsq_term per sample. aad v0.x needs
// compile-time trip counts (DESIGN.md R5), so the coefficient count M is a template parameter; the
// tool is compiled for GradBench's default m = 128. The sample count n is a runtime loop in the
// driver.
// gradient: one llsq_term_adj call per sample, each seeded with 1, accumulating into x.a.
#include "gradbench/main.hpp"
#include "json.hpp"
#include <aad/aad.hpp>
#include "src/forward/gradbench/llsq_term.hpp"
#include "src/adjoint/llsq_term_adj.hpp"
#include "aad_tool.hpp"

#include <functional>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace llsq_aad {

struct Input {
  std::vector<double> x;
  int n;
};

void from_json(const nlohmann::json& j, Input& in) {
  j.at("x").get_to(in.x);
  j.at("n").get_to(in.n);
}

template <int M>
struct Data {
  double x[M];
  std::vector<double> t;
  aad::ad<double> ax[M];
};

template <int M>
std::function<double()> make_primal(const Input& in) {
  auto p = std::make_shared<Data<M>>();
  for (int j = 0; j < M; ++j) p->x[j] = in.x[j];
  p->t.resize(in.n);
  for (int i = 0; i < in.n; ++i) p->t[i] = -1.0 + i * 2.0 / (in.n - 1);
  return [p]() {
    double s = 0;
    for (double t : p->t) s += llsq_term(p->x, t);
    return s;
  };
}

template <int M>
std::function<void(std::vector<double>&)> make_gradient(const Input& in) {
  auto p = std::make_shared<Data<M>>();
  for (int j = 0; j < M; ++j) p->x[j] = in.x[j];
  p->t.resize(in.n);
  for (int i = 0; i < in.n; ++i) p->t[i] = -1.0 + i * 2.0 / (in.n - 1);
  return [p](std::vector<double>& out) {
    for (int j = 0; j < M; ++j) { p->ax[j].v = p->x[j]; p->ax[j].a = 0.0; }
    for (double t : p->t) {
      aad::ad<double> y;
      y.a = 1.0;
      llsq_term_adj(p->ax, t, y);
    }
    out.resize(M);
    for (int j = 0; j < M; ++j) out[j] = p->ax[j].a;
  };
}

inline std::function<double()> dispatch(const Input& in) {
  const int m = int(in.x.size());
  if (m == 128) return make_primal<128>(in);
  throw std::runtime_error("aad llsq: m = " + std::to_string(m) + " is outside the compiled size {128}");
}

class Primal : public Function<Input, double> {
  std::function<double()> _f;
public:
  Primal(Input& input) : Function(input), _f(dispatch(input)) {}
  void compute(double& out) { out = _f(); }
};

class Gradient : public Function<Input, std::vector<double>> {
  std::function<void(std::vector<double>&)> _f;
public:
  Gradient(Input& input) : Function(input) {
    if (int(input.x.size()) != 128)
      throw std::runtime_error("aad llsq: m = " + std::to_string(input.x.size()) + " is outside the compiled size {128}");
    _f = make_gradient<128>(input);
  }
  void compute(std::vector<double>& out) { _f(out); }
};

}  // namespace llsq_aad

int main(int argc, char* argv[]) {
  int rc = 1;
  run_with_stack(aad_tool_stack, [&] {
    rc = generic_main(argc, argv, {{"primal", function_main<llsq_aad::Primal>},
                                   {"gradient", function_main<llsq_aad::Gradient>}});
  });
  return rc;
}
