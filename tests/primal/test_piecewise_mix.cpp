// tests/primal/test_piecewise_mix.cpp — piecewise_mix against std:: math, including the ties.
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "primal_common.hpp"
#include "src/forward/tierB/piecewise_mix.hpp"

namespace {
double reference(double x, double y, double z) {
    const double r = std::hypot(x, y), th = std::atan2(y, x);
    const double lo = std::fmin(x, y), hi = std::fmax(y, z), d = std::fabs(z - x);
    return r * lo + th * hi + d * lo + hi * std::fmax(d - r, 0.0);
}
}  // namespace

TEST_CASE("piecewise_mix: matches std:: math at random points and on every tie") {
    std::mt19937_64 g(5);
    for (int t = 0; t < 2000; ++t) {
        const double x = primal::uniform(g, -2, 2), y = primal::uniform(g, -2, 2), z = primal::uniform(g, -2, 2);
        CHECK(primal::close(piecewise_mix(x, y, z), reference(x, y, z), 1e-14));
    }
    const double ties[][3] = {{0.3, 0.3, -1}, {1, -0.5, -0.5}, {0.7, -1, 0.7}, {0, 0.5, -0.5},
                              {-1, 0, 0.3}, {1, 1, 1}, {0.7, 0, 1.2}};
    for (const auto& p : ties) CHECK(primal::close(piecewise_mix(p[0], p[1], p[2]), reference(p[0], p[1], p[2]), 1e-14));
}

TEST_CASE("piecewise_mix: dual and float instantiations") {
    using D = aad::dual<double>;
    CHECK(piecewise_mix(D(0.5), D(1.2), D(-0.7)).v == piecewise_mix(0.5, 1.2, -0.7));
    CHECK(primal::close(piecewise_mix(0.5f, 1.2f, -0.7f), piecewise_mix(0.5, 1.2, -0.7), 1e-5));
}
