// study/hidden_tests/tierC/check_points.cpp — Session C1 check of the hidden tests before any adjoint
// exists: every V1 point (the drivers' 8 random points plus the hand points) must pass V1 with the
// dual<double> derivative standing in for the adjoint, so a hidden test cannot fail by construction;
// every V2/V3 point must evaluate to finite values and tangents. Prints the worst V1 error per spec
// as a fraction of the DESIGN §9 tolerance (margin < 1 passes).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "debye3_points.hpp"
#include "eos_press_points.hpp"
#include "eos_dP_points.hpp"
#include "eos_density_points.hpp"
#include "eos_dTdm_points.hpp"
#include "hydro_rhs_points.hpp"
#include "rkf45_step_points.hpp"
#include "rkf45_hnew_points.hpp"
#include "evolve_step_points.hpp"
#include "integrate_layer_points.hpp"
#include "shot_residual_points.hpp"
#include "mode8_loglik_points.hpp"

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>

namespace {
using aad::dual;
namespace V = aad::verify;
double worst_all = 0;
std::string worst_name;

void report(const char* name, double worst, std::size_t n, const char* what) {
    std::printf("%-40s V1 worst margin %.3g (%zu %s)\n", name, worst, n, what);
    std::fflush(stdout);
    if (worst > worst_all) { worst_all = worst; worst_name = name; }
}

// HIDDEN_ONLY=<substring> restricts the check to matching specs (development aid; check.sh runs all)
bool selected(const char* name) {
    const char* only = std::getenv("HIDDEN_ONLY");
    return !only || std::strstr(name, only);
}

template <std::size_t N, class F>
void check_scalar(const V::spec<N>& s, F f) {
    if (!selected(s.name)) return;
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
            CHECK_MESSAGE(m < 1.0, s.name << " V1 arg " << i << " x=" << x[i] << " fd=" << fd << " dual=" << g);
        }
    }
    for (const auto& x : V::points(s, s.v23_points)) {
        std::array<dual<double>, N> xd{};
        for (std::size_t j = 0; j < N; ++j) xd[j] = dual<double>(x[j], 0.5 + 0.1 * double(j % 7));
        const auto y = V::eval(f, xd);
        CHECK_MESSAGE((std::isfinite(y.v) && std::isfinite(y.d) && V::eval(f, x) == y.v), s.name << " V2/V3 point not finite");
    }
    report(s.name, worst, N, "args");
}

template <std::size_t N, class F>
void check_io(const V::io_spec<N>& s, F f) {
    if (!selected(s.name)) return;
    double worst = 0;
    auto post = [&](auto x) { std::apply([&](auto&... v) { f(v...); }, x); return x; };
    for (const auto& x : V::points(s, s.v1_points)) {
        for (std::size_t i = 0; i < N; ++i) {
            if (s.io[i]) continue;   // an output slot's pre-state is ignored: its derivative is 0 on both sides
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
                CHECK_MESSAGE(r < 1.0, s.name << " V1 slot " << m << " arg " << i << " x=" << x[i] << " fd=" << fd << " dual=" << yd[m].d);
            }
        }
    }
    for (const auto& x : V::points(s, s.v23_points)) {
        std::array<dual<double>, N> xd{};
        for (std::size_t j = 0; j < N; ++j) xd[j] = dual<double>(x[j], 0.5 + 0.1 * double(j % 7));
        const auto yd = post(xd);
        const auto yv = post(x);
        for (std::size_t m = 0; m < N; ++m)
            CHECK_MESSAGE((std::isfinite(yd[m].v) && std::isfinite(yd[m].d) && yd[m].v == yv[m]), s.name << " V2/V3 slot " << m << " not finite");
    }
    report(s.name, worst, N, "slots");
}

template <class P> auto sc() { return [](auto... x) { return P::f(x...); }; }
template <class P> auto io() { return [](auto&... a) { P::run(a...); }; }
}  // namespace

TEST_CASE("hidden points: V1 feasible, V2/V3 finite") {
    using namespace hidden;
    check_scalar(debye3_spec, sc<debye3_pack>());
    check_scalar(eos_press_0, sc<eos_press_pack<0>>());
    check_scalar(eos_press_1, sc<eos_press_pack<1>>());
    check_scalar(eos_press_2, sc<eos_press_pack<2>>());
    check_scalar(eos_press_3, sc<eos_press_pack<3>>());
    check_scalar(eos_press_4, sc<eos_press_pack<4>>());
    check_scalar(eos_press_5, sc<eos_press_pack<5>>());
    check_scalar(eos_press_6, sc<eos_press_pack<6>>());
    check_scalar(eos_dP_0_0, sc<eos_dP_pack<0, 0>>());
    check_scalar(eos_dP_0_1, sc<eos_dP_pack<0, 1>>());
    check_scalar(eos_dP_1_0, sc<eos_dP_pack<1, 0>>());
    check_scalar(eos_dP_1_1, sc<eos_dP_pack<1, 1>>());
    check_scalar(eos_dP_2_0, sc<eos_dP_pack<2, 0>>());
    check_scalar(eos_dP_2_1, sc<eos_dP_pack<2, 1>>());
    check_scalar(eos_dP_5_0, sc<eos_dP_pack<5, 0>>());
    check_scalar(eos_dP_5_1, sc<eos_dP_pack<5, 1>>());
    check_scalar(eos_dP_6_0, sc<eos_dP_pack<6, 0>>());
    check_scalar(eos_dP_6_1, sc<eos_dP_pack<6, 1>>());
    check_scalar(eos_density_0, sc<eos_density_pack<0>>());
    check_scalar(eos_density_1, sc<eos_density_pack<1>>());
    check_scalar(eos_density_2, sc<eos_density_pack<2>>());
    check_scalar(eos_density_5, sc<eos_density_pack<5>>());
    check_scalar(eos_density_6, sc<eos_density_pack<6>>());
    check_scalar(eos_dTdm_0, sc<eos_dTdm_pack<0>>());
    check_scalar(eos_dTdm_5, sc<eos_dTdm_pack<5>>());
    check_scalar(eos_dTdm_6, sc<eos_dTdm_pack<6>>());
    check_io(hydro_rhs_out5, io<hydro_rhs_pack<-1, 5>>());
    check_io(hydro_rhs_out2, io<hydro_rhs_pack<-1, 2>>());
    check_io(hydro_rhs_in0, io<hydro_rhs_pack<1, 0>>());
    check_io(rkf45_step_out5, io<rkf45_step_pack<-1, 5>>());
    check_io(rkf45_step_in0, io<rkf45_step_pack<1, 0>>());
    check_scalar(rkf45_hnew_default, sc<rkf45_hnew_pack<1e-12, true>>());
    check_scalar(rkf45_hnew_exact, sc<rkf45_hnew_pack<0.5, false>>());
    check_io(evolve_step_r0, io<evolve_step_pack<0, 1e-12, -1, 5>>());
    check_io(evolve_step_r1, io<evolve_step_pack<1, 1e-8, 1, 0>>());
    check_io(evolve_step_fo, io<evolve_step_pack<1, 1e-8, -1, 2>>());
    check_io(integrate_layer_mantle, io<io_pack<il_mantle>>());
    check_io(integrate_layer_fo, io<io_pack<il_fo>>());
    check_io(integrate_layer_rwd, io<io_pack<il_rwd>>());
    check_io(integrate_layer_brg, io<io_pack<il_brg>>());
    check_io(integrate_layer_brg_loose, io<io_pack<il_brg_loose>>());
    check_io(integrate_layer_core_out, io<io_pack<il_core_out>>());
    check_io(integrate_layer_core_in, io<io_pack<il_core_in>>());
    check_io(shot_residual_spec, io<shot_residual_pack>());
    check_scalar(mode8_loglik_spec, sc<mode8_loglik_pack>());
    std::printf("worst V1 margin over all specs: %.3g (%s)\n", worst_all, worst_name.c_str());
}
