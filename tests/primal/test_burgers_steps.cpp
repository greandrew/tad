// tests/primal/test_burgers_steps.cpp — burgers_steps against an independent plain-double loop.
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "primal_common.hpp"
#include "src/forward/tierB/burgers_steps.hpp"

#include <algorithm>
#include <array>

namespace {
// Reference: the same Murman-Roe scheme written over std::array with the flux as a function,
// returning the final state so the invariants can be checked.
template <int M>
std::array<double, M> reference_state(std::array<double, M> u, int N) {
    auto flux = [](double a, double b) { return (0.5 * (a + b) >= 0 ? 0.5 * a * a : 0.5 * b * b); };
    for (int n = 0; n < N; ++n) {
        std::array<double, M> next{};
        for (int i = 0; i < M; ++i) {
            const double Fr = flux(u[i], u[(i + 1) % M]);
            const double Fl = flux(u[(i + M - 1) % M], u[i]);
            next[i] = u[i] - 0.5 * (Fr - Fl);
        }
        u = next;
    }
    return u;
}
template <int M>
double sumsq(const std::array<double, M>& u) { double s = 0; for (double x : u) s += x * x; return s; }

template <int N, int M>
void check_random(std::uint64_t seed) {
    std::mt19937_64 gen(seed);
    for (int t = 0; t < 200; ++t) {
        double u0[M];
        std::array<double, M> v{};
        for (int i = 0; i < M; ++i) v[i] = u0[i] = primal::uniform(gen, -1, 1);
        const std::array<double, M> uN = reference_state<M>(v, N);
        CHECK(primal::close(burgers_steps<N, M>(u0), sumsq<M>(uN), 1e-12));
        double s0 = 0, sN = 0;
        for (int i = 0; i < M; ++i) { s0 += v[i]; sN += uN[i]; }
        CHECK(std::fabs(s0 - sN) <= 1e-13 * M);                       // conservation
        CHECK(*std::min_element(uN.begin(), uN.end()) >= *std::min_element(v.begin(), v.end()) - 1e-14);
        CHECK(*std::max_element(uN.begin(), uN.end()) <= *std::max_element(v.begin(), v.end()) + 1e-14);
    }
}
}  // namespace

TEST_CASE("burgers_steps: matches the reference, conserves, stays bounded") {
    check_random<16, 16>(1);
    check_random<1, 3>(2);
    check_random<40, 8>(3);
}

TEST_CASE("burgers_steps: constant states are fixed points") {
    double c[16];
    for (double v : {-0.7, 0.0, 0.4}) {
        std::fill(c, c + 16, v);
        CHECK(burgers_steps<16, 16>(c) == doctest::Approx(16 * v * v).epsilon(1e-15));
    }
}

TEST_CASE("burgers_steps: dual and float instantiations") {
    double u[16];
    aad::dual<double> ud[16];
    float uf[16];
    for (int i = 0; i < 16; ++i) { u[i] = std::sin(0.7 * i); ud[i] = u[i]; uf[i] = float(u[i]); }
    CHECK(burgers_steps<16, 16>(ud).v == burgers_steps<16, 16>(u));
    CHECK(primal::close(burgers_steps<16, 16>(uf), burgers_steps<16, 16>(u), 1e-5));
}
