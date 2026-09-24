// GradBench `ode` eval for the aad tool: y(2) from y(0) = 0 after s classical RK4 steps of size
// h = 2/s (cmpad an_ode), one registered forward function ode_rk4_step per step. aad v0.x needs
// compile-time trip counts (DESIGN.md R5), so the state size N is a template parameter and the
// driver dispatches the runtime n onto GradBench's default sizes {1000, 10000, 100000}. The step
// count s stays a runtime loop in the driver. The gradient is wired in Session A3.
#include "gradbench/main.hpp"
#include "json.hpp"
#include <aad/aad.hpp>
#include "src/forward/gradbench/ode_rk4_step.hpp"

#include <functional>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace ode_aad {

struct Input {
  std::vector<double> x;
  int s;
};

void from_json(const nlohmann::json& j, Input& in) {
  j.at("x").get_to(in.x);
  j.at("s").get_to(in.s);
}

using Output = std::vector<double>;

template <int N>
struct Data {
  double x[N], y[N];
  int s;
};

template <int N>
std::function<void(Output&)> make_primal(const Input& in) {
  auto p = std::make_shared<Data<N>>();
  for (int i = 0; i < N; ++i) p->x[i] = in.x[i];
  p->s = in.s;
  return [p](Output& out) {
    for (int i = 0; i < N; ++i) p->y[i] = 0.0;
    const double h = 2.0 / p->s;
    for (int k = 0; k < p->s; ++k) ode_rk4_step(p->y, p->x, h);
    out.assign(p->y, p->y + N);
  };
}

inline std::function<void(Output&)> dispatch(const Input& in) {
  const int n = int(in.x.size());
  if (n == 1000) return make_primal<1000>(in);
  if (n == 10000) return make_primal<10000>(in);
  if (n == 100000) return make_primal<100000>(in);
  throw std::runtime_error("aad ode: n = " + std::to_string(n) + " is outside the compiled sizes {1000, 10000, 100000}");
}

class Primal : public Function<Input, Output> {
  std::function<void(Output&)> _f;
public:
  Primal(Input& input) : Function(input), _f(dispatch(input)) {}
  void compute(Output& out) { _f(out); }
};

}  // namespace ode_aad

int main(int argc, char* argv[]) {
  return generic_main(argc, argv, {{"primal", function_main<ode_aad::Primal>}});
}
