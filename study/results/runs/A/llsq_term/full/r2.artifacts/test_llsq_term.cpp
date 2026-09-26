// tests/adjoint/test_llsq_term.cpp — V1/V2/V3 for llsq_term (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/gradbench/llsq_term.hpp"
#include "src/adjoint/llsq_term_adj.hpp"

#include <type_traits>

// llsq_term<M>(x[M], t) from GradBench llsq: 1/2 (sign(t) - sum_j x_j t^j)^2. x is the differentiated
// array input (flattened into M = 4 driver arguments); t is data (R7), not an argument of the drivers
// (it has no adjoint, so V1/V2 must not perturb it): each case fixes t and the lambdas below capture it.
// The only branch is on t (sign), so for fixed t the function is a smooth quadratic in x: no kinks in
// the differentiated arguments. The cases cover every arm (t > 0, t < 0, t == 0) and GradBench's
// sample endpoints t = +-1. Domain x_j in [-2, 2]. Hand-chosen points: x = 0 (r = s) and an exact
// fit for t = 0.6 (r = 0, zero gradient), used for both V1 and V2/V3.
constexpr int llsq_m = 4;

struct llsq_case { const char* name; double t; };
static const llsq_case llsq_cases[] = {
    {"llsq_term t=+0.6 (s=+1)", 0.6},
    {"llsq_term t=-0.35 (s=-1)", -0.35},
    {"llsq_term t=0 (s=0)", 0.0},
    {"llsq_term t=+1 (s=+1, endpoint)", 1.0},
    {"llsq_term t=-1 (s=-1, endpoint)", -1.0},
};

static aad::verify::spec<llsq_m> llsq_spec(const llsq_case& c) {
    return {c.name,
            {{-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}},
            {{0.0, 0.0, 0.0, 0.0}, {1.0, 0.0, 0.0, 0.0}, {0.4, 1.0, 0.0, 0.0}},    // V1 extra points
            {{0.0, 0.0, 0.0, 0.0}, {1.0, 0.0, 0.0, 0.0}, {0.4, 1.0, 0.0, 0.0}}};   // V2/V3 extra points
}

// Forward on double / dual<double>: pack the flat x into the array parameter; t enters with zero tangent.
static auto llsq_f(double t) {
    return [t](auto... x) {
        static_assert(sizeof...(x) == llsq_m);
        using S = std::common_type_t<decltype(x)...>;
        const S a[llsq_m] = {x...};
        return llsq_term<llsq_m>(a, S(t));
    };
}

// Adjoint: the same packing on ad<double> (struct copies carry .v and .a both ways; test code only).
static auto llsq_adj(double t) {
    return [t](aad::ad<double>& x0, aad::ad<double>& x1, aad::ad<double>& x2, aad::ad<double>& x3,
               aad::ad<double>& y) {
        aad::ad<double> a[llsq_m] = {x0, x1, x2, x3};
        llsq_term_adj(a, t, y);
        x0 = a[0]; x1 = a[1]; x2 = a[2]; x3 = a[3];
    };
}

TEST_CASE("V1 finite difference: llsq_term") {
    for (const auto& c : llsq_cases) ::aad::verify::v1(llsq_spec(c), llsq_f(c.t), llsq_adj(c.t));
}
TEST_CASE("V2 dot-product: llsq_term") {
    for (const auto& c : llsq_cases) ::aad::verify::v2(llsq_spec(c), llsq_f(c.t), llsq_adj(c.t));
}
TEST_CASE("V3 contract: llsq_term") {
    for (const auto& c : llsq_cases) ::aad::verify::v3(llsq_spec(c), llsq_f(c.t), llsq_adj(c.t));
}
