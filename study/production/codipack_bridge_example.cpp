// Sketch: an aad adjoint as a CoDiPack external function (checked against CoDiPack 3.1.2).
#include <codi.hpp>
#include <aad/aad.hpp>
#include "src/forward/f_example.hpp"
#include "src/adjoint/f_example_adj.hpp"
#include <cstdio>
#include <cmath>

using Real = codi::RealReverse;

namespace {
void f_example_primal(const double* x, size_t, double* y, size_t, codi::ExternalFunctionUserData*) {
    y[0] = f_example<double>(x[0], x[1]);
}
void f_example_reverse(const double* x, double* x_b, size_t, const double*, const double* y_b, size_t,
                       codi::ExternalFunctionUserData*) {
    aad::ad<double> x1(x[0]), x2(x[1]), y;   // .a = 0 on construction
    y.a = y_b[0];                             // seed the output (DESIGN §4)
    f_example_adj(x1, x2, y);                 // tapeless forward + reverse sweep
    x_b[0] = x1.a;                            // CoDiPack expects x_b to be set, not accumulated
    x_b[1] = x2.a;
}
}  // namespace

Real f_example_codi(const Real& x1, const Real& x2) {
    codi::ExternalFunctionHelper<Real> eh;
    eh.addInput(x1);
    eh.addInput(x2);
    Real y;
    eh.addOutput(y);
    eh.disableOutputPrimalStore();            // the aad adjoint recomputes its forward sweep
    eh.callPrimalFunc(f_example_primal);
    eh.addToTape(f_example_reverse);
    return y;
}

int main() {
    auto& tape = Real::getTape();
    Real a = 0.7, b = -1.3;
    tape.setActive();
    tape.registerInput(a); tape.registerInput(b);
    Real z = 2.0 * f_example_codi(a * a, b) + a;   // the external function inside a taped expression
    tape.registerOutput(z);
    tape.setPassive();
    z.setGradient(1.0);
    tape.evaluate();
    // reference: d/da [2 f(a^2, b) + a], f = sin(x1 x2) + x1
    double u = 0.7 * 0.7, v = -1.3, c = std::cos(u * v);
    double ga = 2 * (c * v + 1) * 2 * 0.7 + 1, gb = 2 * c * u;
    std::printf("value %.15g\nga %.15g ref %.15g\ngb %.15g ref %.15g\n", z.getValue(), a.getGradient(), ga, b.getGradient(), gb);
    return std::fabs(a.getGradient() - ga) < 1e-13 && std::fabs(b.getGradient() - gb) < 1e-13 ? 0 : 1;
}
