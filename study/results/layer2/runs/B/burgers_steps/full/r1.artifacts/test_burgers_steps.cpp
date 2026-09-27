// tests/adjoint/test_burgers_steps.cpp — V1/V2/V3 for burgers_steps (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierB/burgers_steps.hpp"
#include "src/adjoint/burgers_steps_adj.hpp"

#include <array>
#include <cstddef>
#include <tuple>
#include <utility>
#include <vector>

// burgers_steps<N, M>(u0[M]): N Murman-Roe upwind steps of inviscid Burgers on M periodic cells, returns sum u^2.
// Scalar-return function with a pure-input array: the test flattens u0 into M scalar arguments. N and M are template
// parameters, so the drivers are called directly with packing lambdas (as in test_lorenz_rk4.cpp / test_libor_pathwise.cpp).
// Kinks: the upwind predicate a = (u_i + u_{i+1})/2 >= 0 at every interface and step (flux continuous, derivative kinks).
// Random-point domains keep every predicate >= 0.2 from 0 (>> 10h ~ 6e-5): with lambda |u| <= 0.5 the scheme is monotone
// (du_i'/du_i = 1 - lambda |u_i| >= 0.5, the neighbour weight lambda |u_upwind| > 0), so a one-signed initial state in
// [0.2, 1] or [-1, -0.2] stays in its initial range at every step: all-if resp. all-else arms.
// Mixed-sign V1 points (both arms at every step) are in the N = 2 case, where the margins were computed by hand:
//   {0.8, 0.6, 0.4, -0.3, -0.5, -0.7}: min |a| = 0.05 (step 0), 0.031 (step 1)
//   {-0.6, -0.3, 0.2, 0.5, 0.7, 0.9}: min |a| = 0.05 (step 0), 0.044 (step 1)
// V2/V3 kink points: {0.5, -0.5, ...} has a == 0 exactly at every interface and every step (all fluxes equal, the state is
// stationary); {1, -1, 0.3, 0.7, -0.2, -0.4} has a == 0 at interface 0 of step 0; the zero state has a == 0 everywhere.
// Smallest instantiations: N = 1, M = 2 (periodic wrap on both sides) and N = 1, M = 1 (ip == im == i).

namespace {

template <int N, int M>
struct burgers_case {
    static constexpr std::size_t K = std::size_t(M);
    using pt = std::array<double, K>;

    // Forward on double / dual<double>: pack the flat arguments into u0[M], call.
    static constexpr auto f = [](auto... a) {
        static_assert(sizeof...(a) == K);
        using S = std::tuple_element_t<0, std::tuple<decltype(a)...>>;
        const S u0[M] = {a...};
        return burgers_steps<N, M>(u0);
    };

    // Adjoint: the same packing on ad<double> (struct copies carry .v and .a both ways; test code only).
    static constexpr auto adj = [](auto&... a) {
        static_assert(sizeof...(a) == K + 1);
        aad::ad<double>* p[] = {&a...};
        aad::ad<double> u0[M];
        for (int i = 0; i < M; ++i) u0[i] = *p[i];
        burgers_steps_adj<N, M>(u0, *p[K]);
        for (int i = 0; i < M; ++i) *p[i] = u0[i];
    };

    static aad::verify::spec<K> make_spec(const char* name, double lo, double hi, std::vector<pt> v1, std::vector<pt> v23) {
        aad::verify::spec<K> s{name, {}, {}, {}};
        for (std::size_t i = 0; i < K; ++i) s.domain[i] = {lo, hi};
        s.v1_points = std::move(v1);
        s.v23_points = std::move(v23);
        return s;
    }
};

using C86 = burgers_case<8, 6>;
using C26 = burgers_case<2, 6>;
using C12 = burgers_case<1, 2>;
using C11 = burgers_case<1, 1>;

const auto spec_86 = C86::make_spec(
    "burgers_steps N=8 M=6", 0.2, 1.0,
    {{-0.9, -0.7, -0.5, -0.3, -0.4, -0.6}},                // all-else arm (monotone, |a| >= 0.3)
    {{0.5, -0.5, 0.5, -0.5, 0.5, -0.5},                     // a == 0 everywhere, every step
     {1.0, -1.0, 0.3, 0.7, -0.2, -0.4},                     // a == 0 at interface 0, step 0
     {0.0, 0.0, 0.0, 0.0, 0.0, 0.0},                        // zero state
     {0.8, 0.6, 0.4, -0.3, -0.5, -0.7},                     // shock + transonic rarefaction, both arms
     {-0.6, -0.3, 0.2, 0.5, 0.7, 0.9},
     {-0.9, -0.7, -0.5, -0.3, -0.4, -0.6}});
const auto spec_86n = C86::make_spec("burgers_steps N=8 M=6 negative", -1.0, -0.2, {}, {});
const auto spec_26 = C26::make_spec(
    "burgers_steps N=2 M=6", 0.2, 1.0,
    {{0.8, 0.6, 0.4, -0.3, -0.5, -0.7},                     // both arms, min |a| = 0.031
     {-0.6, -0.3, 0.2, 0.5, 0.7, 0.9}},                     // both arms, min |a| = 0.044
    {{0.8, 0.6, 0.4, -0.3, -0.5, -0.7},
     {-0.6, -0.3, 0.2, 0.5, 0.7, 0.9},
     {1.0, -1.0, 0.3, 0.7, -0.2, -0.4},
     {0.5, -0.5, 0.5, -0.5, 0.5, -0.5}});
const auto spec_12 = C12::make_spec(
    "burgers_steps N=1 M=2", 0.2, 1.0,
    {{0.6, -0.8}, {-0.6, 0.8}},                             // a = -0.1 (else) / +0.1 (if) at both interfaces
    {{0.5, -0.5}, {0.6, -0.8}, {-0.6, 0.8}});               // a == 0 exactly
const auto spec_11 = C11::make_spec(
    "burgers_steps N=1 M=1", 0.2, 1.0,
    {{-0.5}},                                               // else arm
    {{0.0}, {-0.5}});                                       // a == 0 exactly

}  // namespace

TEST_CASE("V1 finite difference: burgers_steps") {
    ::aad::verify::v1(spec_86, C86::f, C86::adj);
    ::aad::verify::v1(spec_86n, C86::f, C86::adj);
    ::aad::verify::v1(spec_26, C26::f, C26::adj);
    ::aad::verify::v1(spec_12, C12::f, C12::adj);
    ::aad::verify::v1(spec_11, C11::f, C11::adj);
}
TEST_CASE("V2 dot-product: burgers_steps") {
    ::aad::verify::v2(spec_86, C86::f, C86::adj);
    ::aad::verify::v2(spec_86n, C86::f, C86::adj);
    ::aad::verify::v2(spec_26, C26::f, C26::adj);
    ::aad::verify::v2(spec_12, C12::f, C12::adj);
    ::aad::verify::v2(spec_11, C11::f, C11::adj);
}
TEST_CASE("V3 contract: burgers_steps") {
    ::aad::verify::v3(spec_86, C86::f, C86::adj);
    ::aad::verify::v3(spec_86n, C86::f, C86::adj);
    ::aad::verify::v3(spec_26, C26::f, C26::adj);
    ::aad::verify::v3(spec_12, C12::f, C12::adj);
    ::aad::verify::v3(spec_11, C11::f, C11::adj);
}
