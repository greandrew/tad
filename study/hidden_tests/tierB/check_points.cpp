// study/hidden_tests/tierB/check_points.cpp — Session B1 check of the hidden tests before any adjoint
// exists: every V1 point (the drivers' 8 random points plus the hand points) must pass V1 with the
// dual<double> derivative standing in for the adjoint, so a hidden test cannot fail by construction;
// every V2/V3 point must evaluate to finite values and tangents. Prints the worst V1 error per spec
// as a fraction of the DESIGN §9 tolerance (margin < 1 passes).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "roe_flux_points.hpp"
#include "burgers_steps_points.hpp"
#include "lorenz_rk4_points.hpp"
#include "stencil_inplace_points.hpp"
#include "libor_pathwise_points.hpp"
#include "piecewise_mix_points.hpp"

#include <cstdio>

namespace {
using aad::dual;
namespace V = aad::verify;

template <std::size_t N, class F>
void check_scalar(const V::spec<N>& s, F f) {
    double worst = 0;
    for (const auto& x : V::points(s, s.v1_points)) {
        for (std::size_t i = 0; i < N; ++i) {
            std::array<dual<double>, N> xd{};
            for (std::size_t j = 0; j < N; ++j) xd[j] = dual<double>(x[j], j == i ? 1.0 : 0.0);
            const double g = V::eval(f, xd).d;
            const double h = V::fd_step(x[i], s.domain[i]);
            auto xp = x, xm = x;
            xp[i] += h;
            xm[i] -= h;
            const double fd = (V::eval(f, xp) - V::eval(f, xm)) / (xp[i] - xm[i]);
            const double m = std::fabs(fd - g) / (V::tol::v1_rel * std::max(1.0, std::fabs(fd)));
            worst = std::max(worst, m);
            CHECK_MESSAGE(m < 1.0, s.name << " V1 arg " << i << " fd=" << fd << " dual=" << g);
        }
    }
    for (const auto& x : V::points(s, s.v23_points)) {
        std::array<dual<double>, N> xd{};
        for (std::size_t j = 0; j < N; ++j) xd[j] = dual<double>(x[j], 0.5 + 0.1 * double(j % 7));
        const auto y = V::eval(f, xd);
        CHECK_MESSAGE((std::isfinite(y.v) && std::isfinite(y.d) && V::eval(f, x) == y.v), s.name << " V2/V3 point not finite");
    }
    std::printf("%-32s V1 worst margin %.3g (%zu args)\n", s.name, worst, N);
}

template <std::size_t N, class F>
void check_io(const V::io_spec<N>& s, F f) {
    double worst = 0;
    auto post = [&](auto x) { std::apply([&](auto&... v) { f(v...); }, x); return x; };
    for (const auto& x : V::points(s, s.v1_points)) {
        for (std::size_t i = 0; i < N; ++i) {
            std::array<dual<double>, N> xd{};
            for (std::size_t j = 0; j < N; ++j) xd[j] = dual<double>(x[j], j == i ? 1.0 : 0.0);
            const auto yd = post(xd);
            const double h = V::fd_step(x[i], s.domain[i]);
            auto xp = x, xm = x;
            xp[i] += h;
            xm[i] -= h;
            const auto yp = post(xp), ym = post(xm);
            for (std::size_t m = 0; m < N; ++m) {
                if (!s.io[m]) continue;
                const double fd = (yp[m] - ym[m]) / (xp[i] - xm[i]);
                const double r = std::fabs(fd - yd[m].d) / (V::tol::v1_rel * std::max(1.0, std::fabs(fd)));
                worst = std::max(worst, r);
                CHECK_MESSAGE(r < 1.0, s.name << " V1 slot " << m << " arg " << i << " fd=" << fd << " dual=" << yd[m].d);
            }
        }
    }
    for (const auto& x : V::points(s, s.v23_points)) {
        std::array<dual<double>, N> xd{};
        for (std::size_t j = 0; j < N; ++j) xd[j] = dual<double>(x[j], 0.5 + 0.1 * double(j % 7));
        const auto yd = post(xd);
        for (std::size_t m = 0; m < N; ++m)
            CHECK_MESSAGE((std::isfinite(yd[m].v) && std::isfinite(yd[m].d)), s.name << " V2/V3 slot " << m << " not finite");
    }
    std::printf("%-32s V1 worst margin %.3g (%zu slots)\n", s.name, worst, N);
}

// Documentation of the roe points: which waves use the Harten branch.
void roe_branches() {
    for (const auto& x : V::points(hidden::roe_flux_spec, hidden::roe_flux_spec.v1_points)) {
        const double wl = std::sqrt(x[0]), wr = std::sqrt(x[3]);
        const double EL = x[2] / 0.4 + 0.5 * x[0] * x[1] * x[1], ER = x[5] / 0.4 + 0.5 * x[3] * x[4] * x[4];
        const double u = (wl * x[1] + wr * x[4]) / (wl + wr);
        const double H = (wl * (EL + x[2]) / x[0] + wr * (ER + x[5]) / x[3]) / (wl + wr);
        const double c = std::sqrt(0.4 * (H - 0.5 * u * u)), d = 0.2 * c;
        std::printf("  roe V1 point: |l1|/delta %.3f  |l3|/delta %.3f  u~ %.3f\n", std::fabs(u - c) / d, std::fabs(u + c) / d, u);
    }
}
}  // namespace

TEST_CASE("hidden points: V1 feasible, V2/V3 finite") {
    check_io(hidden::roe_flux_spec, hidden::roe_flux_f);
    roe_branches();
    check_scalar(hidden::burgers_16_16, [](auto... x) { return hidden::burgers_pack<16, 16>::f(x...); });
    check_scalar(hidden::burgers_1_3, [](auto... x) { return hidden::burgers_pack<1, 3>::f(x...); });
    check_scalar(hidden::lorenz_32, [](auto... x) { return hidden::lorenz_pack<32>::f(x...); });
    check_scalar(hidden::lorenz_1, [](auto... x) { return hidden::lorenz_pack<1>::f(x...); });
    check_io(hidden::stencil_4_4, [](auto&... a) { hidden::stencil_pack<4, 4>::run(a...); });
    check_io(hidden::stencil_1_1, [](auto&... a) { hidden::stencil_pack<1, 1>::run(a...); });
    check_io(hidden::stencil_2_3, [](auto&... a) { hidden::stencil_pack<2, 3>::run(a...); });
    check_scalar(hidden::libor_4, [](auto... x) { return hidden::libor_pack<4>::f(x...); });
    check_scalar(hidden::libor_1, [](auto... x) { return hidden::libor_pack<1>::f(x...); });
    check_scalar(hidden::libor_40, [](auto... x) { return hidden::libor_pack<40>::f(x...); });
    check_scalar(hidden::piecewise_mix_spec, [](auto... x) { return hidden::piecewise_mix_pack::f(x...); });
}
