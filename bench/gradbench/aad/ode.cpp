// GradBench `ode` eval for the aad tool: y(2) from y(0) = 0 after s classical RK4 steps of size
// h = 2/s (cmpad an_ode), one registered forward function ode_rk4_step per step. aad v0.x needs
// compile-time trip counts (DESIGN.md R5), so the state size N is a template parameter and the
// driver dispatches the runtime n onto GradBench's default sizes {1000, 10000, 100000}. The step
// count s stays a runtime loop in the driver.
// gradient of y_{n-1}(2) with respect to x: the forward pass keeps the s pre-step states (values only);
// the reverse pass calls ode_rk4_step_adj for step s-1 .. 0 with the slots' .v restored to that
// step's pre-state and their .a holding the adjoint of its post-state. The in-out contract (DESIGN.md
// §4) leaves the pre-state adjoint in .a for the previous step, and x.a accumulates over the steps.
#include "gradbench/main.hpp"
#include "json.hpp"
#include <aad/aad.hpp>
#include "src/forward/gradbench/ode_rk4_step.hpp"
#include "src/adjoint/ode_rk4_step_adj.hpp"
#include "aad_tool.hpp"

#include <algorithm>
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
  std::vector<double> states;   // s pre-step states (gradient)
  aad::ad<double> ay[N], ax[N];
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

template <int N>
std::function<void(Output&)> make_gradient(const Input& in) {
  auto p = std::make_shared<Data<N>>();
  for (int i = 0; i < N; ++i) p->x[i] = in.x[i];
  p->s = in.s;
  p->states.resize(std::size_t(in.s) * N);
  return [p](Output& out) {
    const double h = 2.0 / p->s;
    for (int i = 0; i < N; ++i) p->y[i] = 0.0;
    for (int k = 0; k < p->s; ++k) {
      std::copy(p->y, p->y + N, p->states.begin() + std::size_t(k) * N);
      ode_rk4_step(p->y, p->x, h);
    }
    for (int i = 0; i < N; ++i) { p->ax[i].v = p->x[i]; p->ax[i].a = 0.0; p->ay[i].a = 0.0; }
    p->ay[N - 1].a = 1.0;   // seed: d y_{n-1}(2)
    for (int k = p->s - 1; k >= 0; --k) {
      const double* pre = p->states.data() + std::size_t(k) * N;
      for (int i = 0; i < N; ++i) p->ay[i].v = pre[i];
      ode_rk4_step_adj(p->ay, p->ax, h);
    }
    out.resize(N);
    for (int i = 0; i < N; ++i) out[i] = p->ax[i].a;
  };
}

template <template <int> class Make>
std::function<void(Output&)> dispatch_as(const Input& in) {
  const int n = int(in.x.size());
  if (n == 1000) return Make<1000>::make(in);
  if (n == 10000) return Make<10000>::make(in);
  if (n == 100000) return Make<100000>::make(in);
  throw std::runtime_error("aad ode: n = " + std::to_string(n) + " is outside the compiled sizes {1000, 10000, 100000}");
}
template <int N> struct MakeGradient { static std::function<void(Output&)> make(const Input& in) { return make_gradient<N>(in); } };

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

class Gradient : public Function<Input, Output> {
  std::function<void(Output&)> _f;
public:
  Gradient(Input& input) : Function(input), _f(dispatch_as<MakeGradient>(input)) {}
  void compute(Output& out) { _f(out); }
};

}  // namespace ode_aad

int main(int argc, char* argv[]) {
  int rc = 1;
  run_with_stack(aad_tool_stack, [&] {
    rc = generic_main(argc, argv, {{"primal", function_main<ode_aad::Primal>},
                                   {"gradient", function_main<ode_aad::Gradient>}});
  });
  return rc;
}
