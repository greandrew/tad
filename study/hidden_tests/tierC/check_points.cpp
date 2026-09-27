// study/hidden_tests/tierC/check_points.cpp — check of the Tier C hidden tests before any adjoint exists
// (Session C1; revised in C2 for layer 3): every hidden spec is run through the real verify.hpp drivers
// (V1, V2, V3 and their _io forms, unchanged) with a forward-mode reference adjoint standing in for a
// correct adjoint (one dual<double> run per input, x̄_i = Σ_m ȳ_m ∂y_m/∂x_i, outputs set as the §4 contract
// requires), so a hidden test cannot fail a correct adjoint by construction. The drivers print their
// V1 errors, V2 errors and condition factors. HIDDEN_ONLY=<substring> restricts the check to matching
// specs (development aid; check.sh runs all).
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

#include <cstdlib>
#include <cstring>

namespace {
using aad::dual;
namespace V = aad::verify;

bool selected(const char* name) {
    const char* only = std::getenv("HIDDEN_ONLY");
    return !only || std::strstr(name, only);
}

// reference adjoint of a scalar-return slot function f: N inputs then the output, all ad<double>&
template <std::size_t N, class F>
struct ref_scalar {
    F f;
    template <class... A>
    void operator()(A&... a) const {
        static_assert(sizeof...(a) == N + 1);
        aad::ad<double>* p[N + 1] = {&a...};
        std::array<double, N> x{};
        for (std::size_t i = 0; i < N; ++i) x[i] = p[i]->v;
        const double ybar = p[N]->a;
        for (std::size_t i = 0; i < N; ++i) {
            std::array<dual<double>, N> xd{};
            for (std::size_t j = 0; j < N; ++j) xd[j] = dual<double>(x[j], i == j ? 1.0 : 0.0);
            auto fc = f;
            p[i]->a += V::eval(fc, xd).d * ybar;
        }
        auto fc = f;
        p[N]->v = V::eval(fc, x);
        p[N]->a = 0;
    }
};

// reference adjoint of an in-out slot function: output slots (io) seeded, pure inputs accumulated
template <std::size_t N, class F>
struct ref_io {
    F f;
    const bool* io;
    template <class... A>
    void operator()(A&... a) const {
        static_assert(sizeof...(a) == N);
        aad::ad<double>* p[N] = {&a...};
        std::array<double, N> x{};
        for (std::size_t i = 0; i < N; ++i) x[i] = p[i]->v;
        double acc[N] = {};
        for (std::size_t i = 0; i < N; ++i) {
            if (io[i]) continue;   // an output slot's pre-state is ignored by the function
            std::array<dual<double>, N> xd{};
            for (std::size_t j = 0; j < N; ++j) xd[j] = dual<double>(x[j], i == j ? 1.0 : 0.0);
            auto fc = f;
            const auto y = V::eval_io(fc, xd);
            for (std::size_t m = 0; m < N; ++m)
                if (io[m]) acc[i] += y[m].d * p[m]->a;
        }
        auto fc = f;
        const auto post = V::eval_io(fc, x);
        for (std::size_t i = 0; i < N; ++i) {
            if (io[i]) {
                p[i]->v = post[i];
                p[i]->a = acc[i];   // the pre-state adjoint (0: the pre-state is ignored)
            } else {
                p[i]->a += acc[i];
            }
        }
    }
};

template <std::size_t N, class F>
void run_scalar(const V::spec<N>& s, F f) {
    if (!selected(s.name)) return;
    const ref_scalar<N, F> adj{f};
    V::v1(s, f, adj);
    V::v2(s, f, adj);
    V::v3(s, f, adj);
}
template <std::size_t N, class F>
void run_io(const V::io_spec<N>& s, F f, bool with_v1 = true) {
    if (!selected(s.name)) return;
    const ref_io<N, F> adj{f, s.io};
    if (with_v1) V::v1_io(s, f, adj);
    V::v2_io(s, f, adj);
    V::v3_io(s, f, adj);
}

template <class P> auto sc() { return [](auto... x) { return P::f(x...); }; }
template <class P> auto io() { return [](auto&... a) { P::run(a...); }; }
}  // namespace

using namespace hidden;
TEST_CASE("check debye3") { run_scalar(debye3_spec, sc<debye3_pack>()); }
TEST_CASE("check eos_press") {
    run_scalar(eos_press_0, sc<eos_press_pack<0>>());
    run_scalar(eos_press_1, sc<eos_press_pack<1>>());
    run_scalar(eos_press_2, sc<eos_press_pack<2>>());
    run_scalar(eos_press_3, sc<eos_press_pack<3>>());
    run_scalar(eos_press_4, sc<eos_press_pack<4>>());
    run_scalar(eos_press_5, sc<eos_press_pack<5>>());
    run_scalar(eos_press_6, sc<eos_press_pack<6>>());
}
TEST_CASE("check eos_dP") {
    run_scalar(eos_dP_0_0, sc<eos_dP_pack<0, 0>>());
    run_scalar(eos_dP_0_1, sc<eos_dP_pack<0, 1>>());
    run_scalar(eos_dP_1_0, sc<eos_dP_pack<1, 0>>());
    run_scalar(eos_dP_1_1, sc<eos_dP_pack<1, 1>>());
    run_scalar(eos_dP_2_0, sc<eos_dP_pack<2, 0>>());
    run_scalar(eos_dP_2_1, sc<eos_dP_pack<2, 1>>());
    run_scalar(eos_dP_5_0, sc<eos_dP_pack<5, 0>>());
    run_scalar(eos_dP_5_1, sc<eos_dP_pack<5, 1>>());
    run_scalar(eos_dP_6_0, sc<eos_dP_pack<6, 0>>());
    run_scalar(eos_dP_6_1, sc<eos_dP_pack<6, 1>>());
}
TEST_CASE("check eos_density") {
    run_scalar(eos_density_0, sc<eos_density_pack<0>>());
    run_scalar(eos_density_1, sc<eos_density_pack<1>>());
    run_scalar(eos_density_2, sc<eos_density_pack<2>>());
    run_scalar(eos_density_5, sc<eos_density_pack<5>>());
    run_scalar(eos_density_6, sc<eos_density_pack<6>>());
}
TEST_CASE("check eos_dTdm") {
    run_scalar(eos_dTdm_0, sc<eos_dTdm_pack<0>>());
    run_scalar(eos_dTdm_5, sc<eos_dTdm_pack<5>>());
    run_scalar(eos_dTdm_6, sc<eos_dTdm_pack<6>>());
}
TEST_CASE("check hydro_rhs") {
    run_io(hydro_rhs_out5, io<hydro_rhs_pack<-1, 5>>());
    run_io(hydro_rhs_out2, io<hydro_rhs_pack<-1, 2>>());
    run_io(hydro_rhs_in0, io<hydro_rhs_pack<1, 0>>());
}
TEST_CASE("check rkf45_step") {
    run_io(rkf45_step_out5, io<rkf45_step_pack<-1, 5>>());
    run_io(rkf45_step_in0, io<rkf45_step_pack<1, 0>>());
}
TEST_CASE("check rkf45_hnew") {
    run_scalar(rkf45_hnew_default, sc<rkf45_hnew_pack<1e-12, true>>());
    run_scalar(rkf45_hnew_exact, sc<rkf45_hnew_pack<0.5, false>>());
}
TEST_CASE("check evolve_step") {
    run_io(evolve_step_r0, io<evolve_step_pack<0, 1e-12, -1, 5>>());
    run_io(evolve_step_r1, io<evolve_step_pack<1, 1e-8, 1, 0>>());
    run_io(evolve_step_fo, io<evolve_step_pack<1, 1e-8, -1, 2>>());
}
TEST_CASE("check integrate_layer") {
    run_io(integrate_layer_mantle, io<io_pack<il_mantle>>());
    run_io(integrate_layer_fo, io<io_pack<il_fo>>());
    run_io(integrate_layer_rwd, io<io_pack<il_rwd>>());
    run_io(integrate_layer_brg, io<io_pack<il_brg>>());
    run_io(integrate_layer_brg_loose, io<io_pack<il_brg_loose>>(), false);   // V2/V3 only (ode_tol 1e-6)
    run_io(integrate_layer_core_out, io<io_pack<il_core_out>>());
    run_io(integrate_layer_core_in, io<io_pack<il_core_in>>());
}
TEST_CASE("check shot_residual") { run_io(shot_residual_spec, io<shot_residual_pack>()); }
TEST_CASE("check mode8_loglik") { run_scalar(mode8_loglik_spec, sc<mode8_loglik_pack>()); }
