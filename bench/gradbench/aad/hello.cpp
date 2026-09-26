// GradBench `hello` eval for the aad tool (Session A1): square(x) = x*x and double(x) = d square/dx,
// computed with the aad library. hello is a protocol smoke test, not a study target: the adjoint is
// the single reverse statement written inline (DESIGN.md §3), no registered forward function.
#include "gradbench/evals/hello.hpp"
#include "gradbench/main.hpp"
#include <aad/aad.hpp>

class Square : public Function<hello::Input, hello::SquareOutput> {
public:
  Square(hello::Input& input) : Function(input) {}
  void compute(hello::SquareOutput& output) {
    aad::ad<double> x = _input;
    aad::ad<double> y = x * x;   // forward assignment: y.v = x.v * x.v
    output = y.v;
  }
};

class Double : public Function<hello::Input, hello::DoubleOutput> {
public:
  Double(hello::Input& input) : Function(input) {}
  void compute(hello::DoubleOutput& output) {
    aad::ad<double> x = _input;
    aad::ad<double> y = x * x;   // forward sweep
    y.a = 1.0;                   // seed ybar
    adj(y) = x * x;              // reverse sweep: x.a += 2 x ybar
    output = x.a;
  }
};

int main(int argc, char* argv[]) {
  return generic_main(argc, argv, {{"square", function_main<Square>}, {"double", function_main<Double>}});
}
