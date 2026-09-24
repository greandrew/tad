// GradBench `llsq` eval for the aad tool: y(x) = sum_i llsq_term(x, t_i), t_i = -1 + i*2/(n-1)
// (cmpad llsq_obj), one registered forward function llsq_term per sample. aad v0.x needs
// compile-time trip counts (DESIGN.md R5), so the coefficient count M is a template parameter; the
// tool is compiled for GradBench's default m = 128. The sample count n is a runtime loop in the
// driver. The gradient is wired in Session A3.
#include "gradbench/main.hpp"
#include "json.hpp"
#include <aad/aad.hpp>
#include "src/forward/gradbench/llsq_term.hpp"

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

}  // namespace llsq_aad

int main(int argc, char* argv[]) {
  return generic_main(argc, argv, {{"primal", function_main<llsq_aad::Primal>}});
}
