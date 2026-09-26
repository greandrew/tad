// tests/adjoint/test_ode_rk4_step.cpp — V1/V2/V3 for ode_rk4_step (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/gradbench/ode_rk4_step.hpp"
#include "src/adjoint/ode_rk4_step_adj.hpp"

#include <type_traits>

// ode_rk4_step(y[N], x[N], h) (GradBench `ode`, cmpad an_ode): one RK4 step, y in-out, x pure input,
// h an R7 constant. The `_io` drivers take a flat argument list, so with N = ode_n the arguments 0..N-1
// are the in-out slots y[i] (io mask true) and N..2N-1 the inputs x[i]; the lambdas below pack them into
// C arrays for the call and unpack afterwards. h is not differentiated, so it is not a driver argument
// (V1/V2 would perturb it): it is fixed per spec, once with GradBench's h = 2/s for s = 4 and once for
// s = 100. Polynomial in y and x: no branches, no kinks, no domain constraints; the domain spans both
// signs of x. Hand-chosen points (y then x): GradBench's initial state y = 0 with x = 1, and the cmpad
// analytic state y_i = t^(i+1)/(i+1)! at t = 1 with x = 1, plus an interior mixed-sign point; all serve
// as V1 and V2/V3 points.
constexpr int ode_n = 5;

static aad::verify::io_spec<2 * ode_n> ode_spec(const char* name) {
    return {
        name,
        {true, true, true, true, true, false, false, false, false, false},
        {{-1.0, 2.0}, {-1.0, 2.0}, {-1.0, 2.0}, {-1.0, 2.0}, {-1.0, 2.0},
         {-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}},
        {   // V1 extra points
            {0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0},                                  // y(0) = 0
            {1.0, 0.5, 1.0 / 6.0, 1.0 / 24.0, 1.0 / 120.0, 1.0, 1.0, 1.0, 1.0, 1.0},             // y(1), x = 1
            {0.7, -0.4, 1.3, 0.2, -0.8, 1.5, -0.6, 0.9, -1.7, 0.3},                              // interior
        },
        {   // V2/V3 extra points
            {0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0},
            {1.0, 0.5, 1.0 / 6.0, 1.0 / 24.0, 1.0 / 120.0, 1.0, 1.0, 1.0, 1.0, 1.0},
            {0.7, -0.4, 1.3, 0.2, -0.8, 1.5, -0.6, 0.9, -1.7, 0.3},
        },
    };
}

static const auto ode_spec_s4   = ode_spec("ode_rk4_step h=0.5");
static const auto ode_spec_s100 = ode_spec("ode_rk4_step h=0.02");

// Forward on double / dual<double>: pack the flat slots into y[N], x[N], call with the fixed h, unpack y.
static auto ode_flat(double h) {
    return [h](auto&... a) {
        static_assert(sizeof...(a) == 2 * ode_n);
        using S = std::common_type_t<std::remove_reference_t<decltype(a)>...>;
        S* p[] = {&a...};
        S y[ode_n];
        S x[ode_n];
        for (int i = 0; i < ode_n; ++i) { y[i] = *p[i]; x[i] = *p[ode_n + i]; }
        ode_rk4_step(y, x, S(h));
        for (int i = 0; i < ode_n; ++i) *p[i] = y[i];
    };
}

// Adjoint: the same packing on ad<double> (struct copies carry .v and .a both ways; test code only).
static auto ode_adj_flat(double h) {
    return [h](auto&... a) {
        static_assert(sizeof...(a) == 2 * ode_n);
        static_assert((std::is_same_v<std::remove_reference_t<decltype(a)>, aad::ad<double>> && ...));
        aad::ad<double>* p[] = {&a...};
        aad::ad<double> y[ode_n];
        aad::ad<double> x[ode_n];
        for (int i = 0; i < ode_n; ++i) { y[i] = *p[i]; x[i] = *p[ode_n + i]; }
        ode_rk4_step_adj(y, x, h);
        for (int i = 0; i < ode_n; ++i) { *p[i] = y[i]; *p[ode_n + i] = x[i]; }
    };
}

TEST_CASE("V1 finite difference: ode_rk4_step h=0.5") {
    ::aad::verify::v1_io(ode_spec_s4, ode_flat(0.5), ode_adj_flat(0.5));
}
TEST_CASE("V2 dot-product: ode_rk4_step h=0.5") {
    ::aad::verify::v2_io(ode_spec_s4, ode_flat(0.5), ode_adj_flat(0.5));
}
TEST_CASE("V3 contract: ode_rk4_step h=0.5") {
    ::aad::verify::v3_io(ode_spec_s4, ode_flat(0.5), ode_adj_flat(0.5));
}
TEST_CASE("V1 finite difference: ode_rk4_step h=0.02") {
    ::aad::verify::v1_io(ode_spec_s100, ode_flat(0.02), ode_adj_flat(0.02));
}
TEST_CASE("V2 dot-product: ode_rk4_step h=0.02") {
    ::aad::verify::v2_io(ode_spec_s100, ode_flat(0.02), ode_adj_flat(0.02));
}
TEST_CASE("V3 contract: ode_rk4_step h=0.02") {
    ::aad::verify::v3_io(ode_spec_s100, ode_flat(0.02), ode_adj_flat(0.02));
}
