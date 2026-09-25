// tests/primal/test_lorenz_rk4.cpp — lorenz_rk4 against an independent RK4 with a variable step.
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "primal_common.hpp"
#include "src/forward/tierB/lorenz_rk4.hpp"

#include <algorithm>
#include <array>
#include <vector>

namespace {
constexpr double dt = 0.025;   // lorenz_rk4's step (spec: study/tierB_spec.md)
using V = std::array<double, 3>;
V rhs(const V& s, double sg, double rh, double bt) { return {sg * (s[1] - s[0]), s[0] * (rh - s[2]) - s[1], s[0] * s[1] - bt * s[2]}; }
V axpy(const V& s, double a, const V& k) { return {s[0] + a * k[0], s[1] + a * k[1], s[2] + a * k[2]}; }
double reference_z(V s, double sg, double rh, double bt, double T, int steps) {
    const double h = T / steps;
    for (int n = 0; n < steps; ++n) {
        const V k1 = rhs(s, sg, rh, bt), k2 = rhs(axpy(s, h / 2, k1), sg, rh, bt);
        const V k3 = rhs(axpy(s, h / 2, k2), sg, rh, bt), k4 = rhs(axpy(s, h, k3), sg, rh, bt);
        for (int m = 0; m < 3; ++m) s[m] += h / 6 * (k1[m] + 2 * k2[m] + 2 * k3[m] + k4[m]);
    }
    return s[2];
}
}  // namespace

TEST_CASE("lorenz_rk4: matches the reference and converges at fourth order") {
    std::mt19937_64 gen(11);
    std::vector<double> ratios;
    for (int t = 0; t < 200; ++t) {
        const double x = primal::uniform(gen, -15, 15), y = primal::uniform(gen, -15, 15), z = primal::uniform(gen, 5, 40);
        const double sg = primal::uniform(gen, 8, 12), rh = primal::uniform(gen, 20, 35), bt = primal::uniform(gen, 2, 3.5);
        const double T = 32 * dt;
        CHECK(primal::close(lorenz_rk4<32>(x, y, z, sg, rh, bt), reference_z({x, y, z}, sg, rh, bt, T, 32), 1e-12));
        CHECK(primal::close(lorenz_rk4<1>(x, y, z, sg, rh, bt), reference_z({x, y, z}, sg, rh, bt, dt, 1), 1e-13));
        // error ratio between h and h/2 against a fine solution: about 16 for a fourth-order method
        const double fine = reference_z({x, y, z}, sg, rh, bt, T, 32 * 256);
        const double e1 = std::fabs(reference_z({x, y, z}, sg, rh, bt, T, 64) - fine);
        const double e2 = std::fabs(reference_z({x, y, z}, sg, rh, bt, T, 128) - fine);
        ratios.push_back(e1 / e2);
    }
    // per point the leading error term can be accidentally small at one resolution; the median is not
    std::sort(ratios.begin(), ratios.end());
    CHECK(ratios[ratios.size() / 2] > 12.0);
}

TEST_CASE("lorenz_rk4: symmetry and the fixed point at the origin") {
    CHECK(lorenz_rk4<32>(0.0, 0.0, 0.0, 10.0, 28.0, 8.0 / 3) == 0.0);
    CHECK(lorenz_rk4<32>(5.0, -3.0, 20.0, 10.0, 28.0, 8.0 / 3) == lorenz_rk4<32>(-5.0, 3.0, 20.0, 10.0, 28.0, 8.0 / 3));
}

TEST_CASE("lorenz_rk4: dual and float instantiations") {
    using D = aad::dual<double>;
    CHECK(lorenz_rk4<32>(D(1), D(1), D(1), D(10), D(28), D(8.0 / 3)).v == lorenz_rk4<32>(1.0, 1.0, 1.0, 10.0, 28.0, 8.0 / 3));
    CHECK(primal::close(lorenz_rk4<32>(1.f, 1.f, 1.f, 10.f, 28.f, 8.f / 3), lorenz_rk4<32>(1.0, 1.0, 1.0, 10.0, 28.0, 8.0 / 3), 1e-4));
}
