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

// burgers_steps<N, M>(u0[M]): M differentiated inputs (the initial cells), scalar return J = sum (u_i^N)^2. The
// scalar-return drivers take a flat argument list; the wrappers below pack it into the u0 array for the call. The
// trip counts are template parameters, so the drivers are called directly (as in test_lorenz_rk4.cpp).
// Branch: b[n][i] flips at a = 0.5 (u_i + u_ip) = 0 (the flux is continuous there, a kink in its derivative).
// Random points: same-sign domains [0.1, 1] and [-1, -0.1]. For same-sign data the update is the convex combination
// u_i (1 - c) + u_im c with c = (u_i + u_im)/4 in [0.05, 0.5], so min and max are preserved and |a| >= 0.1 at every
// step (then arm on the positive domain, else arm on the negative one): >> 10h = 6.1e-5 (h = 6.06e-6, D = 1).
// Mixed signs in V1 use N = 1, where every predicate is an initial value computed by hand (|a| >= 0.1, both arms);
// mixed-sign N = 8 points (both arms, a moving shock and a transonic expansion) and exact ties a = 0 go in V2/V3.
// Cases: N = 8, M = 6 (main), N = 1, M = 3 (one step, both arms by hand), N = 1, M = 1 (one iteration of every loop;
// ip = im = i, both arms are the same expression, so there is no kink and the domain is [-1, 1]).

namespace {

template <int N, int M>
struct burgers_case {
    // Forward on double / long double / dual<...>: pack the flat arguments into u0, call.
    static constexpr auto f = [](auto... a) {
        static_assert(sizeof...(a) == M);
        using S = std::tuple_element_t<0, std::tuple<decltype(a)...>>;
        const S u0[M] = {a...};
        return burgers_steps<N, M>(u0);
    };

    // Adjoint: the same packing on ad<double> (struct copies carry .v and .a both ways; test code only).
    static constexpr auto adj = [](auto&... a) {
        static_assert(sizeof...(a) == M + 1);
        aad::ad<double>* p[] = {&a...};
        aad::ad<double> u0[M];
        for (int i = 0; i < M; ++i) u0[i] = *p[i];
        burgers_steps_adj<N, M>(u0, *p[M]);
        for (int i = 0; i < M; ++i) *p[i] = u0[i];
    };

    static aad::verify::spec<std::size_t(M)> make_spec(const char* name, aad::verify::range dom,
                                                       std::vector<std::array<double, std::size_t(M)>> v1,
                                                       std::vector<std::array<double, std::size_t(M)>> v23) {
        aad::verify::spec<std::size_t(M)> s{name, {}, std::move(v1), std::move(v23)};
        for (int i = 0; i < M; ++i) s.domain[i] = dom;
        return s;
    }
};

using case_86 = burgers_case<8, 6>;
using case_13 = burgers_case<1, 3>;
using case_11 = burgers_case<1, 1>;

const auto spec_86_right = case_86::make_spec(
    "burgers_steps N8 M6 right-moving", {0.1, 1.0},
    {
        {0.5, 0.5, 0.5, 0.5, 0.5, 0.5},             // constant state: a fixed point
        {1.0, 0.1, 1.0, 0.1, 1.0, 0.1},             // steepest same-sign data, a >= 0.1 throughout
    },
    {
        {0.5, 0.5, 0.5, 0.5, 0.5, 0.5},
        {1.0, 0.1, 1.0, 0.1, 1.0, 0.1},
        {0.8, 0.6, 0.4, -0.3, -0.5, -0.7},          // mixed: shock at 0.4 | -0.3, transonic expansion at -0.7 | 0.8
        {-0.6, -0.2, 0.3, 0.9, 0.5, -0.1},          // mixed
        {0.9, 0.3, -0.4, -0.8, -0.2, 0.5},          // mixed
        {0.2, 0.9, -0.6, 0.1, -0.9, 0.4},           // mixed, alternating
        {0.5, -0.5, 0.5, -0.5, 0.5, -0.5},          // every a = 0 exactly at every step (on the kink, then arm)
        {0.3, -0.3, 0.7, 0.2, -0.2, -0.9},          // a = 0 exactly at interfaces 0|1 and 3|4 of step 0
        {0.0, 0.0, 0.0, 0.0, 0.0, 0.0},             // zero state: every a = 0, gradient 0
    });

const auto spec_86_left = case_86::make_spec(
    "burgers_steps N8 M6 left-moving", {-1.0, -0.1},
    {
        {-0.5, -0.5, -0.5, -0.5, -0.5, -0.5},       // constant state
        {-1.0, -0.1, -1.0, -0.1, -1.0, -0.1},       // steepest same-sign data, a <= -0.1 throughout
    },
    {
        {-0.5, -0.5, -0.5, -0.5, -0.5, -0.5},
        {-1.0, -0.1, -1.0, -0.1, -1.0, -0.1},
        {-0.8, -0.6, -0.4, 0.3, 0.5, 0.7},          // mirrored mixed data
    });

const auto spec_13 = case_13::make_spec(
    "burgers_steps N1 M3", {0.1, 1.0},
    {
        {0.7, -0.2, -0.9},                          // a01 = 0.25 (then), a12 = -0.55 (else), a20 = -0.1 (else)
        {-0.8, 0.3, 0.6},                           // a01 = -0.25 (else), a12 = 0.45 (then), a20 = -0.1 (else)
        {0.4, -0.9, 0.1},                           // a01 = -0.25 (else), a12 = -0.4 (else), a20 = 0.25 (then)
        {-0.7, -0.3, -0.5},                         // all else
    },
    {
        {0.7, -0.2, -0.9},
        {-0.8, 0.3, 0.6},
        {0.4, -0.9, 0.1},
        {-0.7, -0.3, -0.5},
        {0.5, -0.5, 0.2},                           // a01 = 0 exactly (on the kink)
        {0.25, 0.1, -0.25},                         // a20 = 0 exactly (on the kink)
    });

const auto spec_11 = case_11::make_spec(
    "burgers_steps N1 M1", {-1.0, 1.0},
    {
        {0.7},
        {-0.4},
    },
    {
        {0.7},
        {-0.4},
        {0.0},                                      // a = 0 exactly
    });

}  // namespace

TEST_CASE("V1 finite difference: burgers_steps") {
    ::aad::verify::v1(spec_86_right, case_86::f, case_86::adj);
    ::aad::verify::v1(spec_86_left, case_86::f, case_86::adj);
    ::aad::verify::v1(spec_13, case_13::f, case_13::adj);
    ::aad::verify::v1(spec_11, case_11::f, case_11::adj);
}
TEST_CASE("V2 dot-product: burgers_steps") {
    ::aad::verify::v2(spec_86_right, case_86::f, case_86::adj);
    ::aad::verify::v2(spec_86_left, case_86::f, case_86::adj);
    ::aad::verify::v2(spec_13, case_13::f, case_13::adj);
    ::aad::verify::v2(spec_11, case_11::f, case_11::adj);
}
TEST_CASE("V3 contract: burgers_steps") {
    ::aad::verify::v3(spec_86_right, case_86::f, case_86::adj);
    ::aad::verify::v3(spec_86_left, case_86::f, case_86::adj);
    ::aad::verify::v3(spec_13, case_13::f, case_13::adj);
    ::aad::verify::v3(spec_11, case_11::f, case_11::adj);
}
