// tests/adjoint/test_burgers_steps.cpp — V1/V2/V3 for burgers_steps (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierB/burgers_steps.hpp"
#include "src/adjoint/burgers_steps_adj.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <tuple>

// burgers_steps<N, M>(u0[M]): N Murman-Roe upwind steps of inviscid Burgers on M periodic cells, J = sum u_i^2.
// The differentiated argument u0 is flattened into M scalars. Cases:
//  <4, 6>  the main case: several steps, every interface (including the periodic wrap M-1 -> 0) exercised.
//  <8, 5>  longer run, odd M (no alternating-sign steady state).
//  <3, 2>  M = 2: both interfaces join the same two cells.
//  <1, 1>  smallest instantiation: one step, one cell, ip == im == i (the flux difference is identically 0).
// Domain u0 in [-1, 1] (the forward's stability range |u| <= 1 at lambda = 0.5).
// Kinks: the upwind branch a = (u_i + u_ip)/2 >= 0 at every step and interface (continuous flux, kinked
// derivative). V1 points must stay >= 10h from every kink (h = eps^(1/3) ~ 6.1e-6, |da/du0_j| <= 1 for this
// monotone scheme); the "kink clearance" test case below checks min |a| >= 1e-4 over every V1 point, random and
// hand-chosen, and prints the minimum.
// Hand-chosen points. V1: a smooth all-positive profile (every a > 0, monotone scheme keeps it so), its negative
// (every a < 0), and a sign-changing profile with a shock and a rarefaction, clear of a = 0 throughout.
// V2/V3 exactly on the kink: u0 = 0 (every a == 0, ties take the a >= 0 arm), and for even M the alternating
// profile +-0.5 (a == 0 at every interface; all fluxes equal, so the state and the ties persist every step).

template <int N, int M>
struct burgers_case {
    static constexpr std::size_t K = std::size_t(M);

    // Forward on double / dual<double> / long double: pack the flat arguments into u0[M], call.
    static constexpr auto f = [](auto... a) {
        static_assert(sizeof...(a) == K);
        using S = std::tuple_element_t<0, std::tuple<decltype(a)...>>;
        const std::array<S, K> all{a...};
        S u0[M];
        for (int i = 0; i < M; ++i) u0[i] = all[i];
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

    // min over steps and interfaces of |a|, on the double forward's own path.
    static double min_wave_speed(const std::array<double, K>& x) {
        double u[M];
        for (int i = 0; i < M; ++i) u[i] = x[i];
        double m = INFINITY;
        for (int n = 0; n < N; ++n) {
            double F[M];
            for (int i = 0; i < M; ++i) {
                const int ip = (i + 1) % M;
                const double a = 0.5 * (u[i] + u[ip]);
                m = std::min(m, std::fabs(a));
                F[i] = a >= 0.0 ? 0.5 * u[i] * u[i] : 0.5 * u[ip] * u[ip];
            }
            for (int i = 0; i < M; ++i) u[i] = u[i] - 0.5 * (F[i] - F[(i + M - 1) % M]);
        }
        return m;
    }

    static std::array<double, K> smooth(double sign) {
        std::array<double, K> x{};
        for (int i = 0; i < M; ++i) x[i] = sign * (0.55 + 0.35 * std::sin(6.283185307179586 * i / M));
        return x;
    }

    static aad::verify::spec<K> make_spec(const char* name, std::array<double, K> mixed) {
        aad::verify::spec<K> s{name, {}, {}, {}};
        for (std::size_t i = 0; i < K; ++i) s.domain[i] = {-1.0, 1.0};
        s.v1_points.push_back(smooth(1.0));
        s.v1_points.push_back(smooth(-1.0));
        s.v1_points.push_back(mixed);
        s.v23_points.push_back(std::array<double, K>{});   // u0 = 0: every a == 0
        if constexpr (M % 2 == 0) {
            std::array<double, K> alt{};
            for (int i = 0; i < M; ++i) alt[i] = (i % 2 == 0) ? 0.5 : -0.5;
            s.v23_points.push_back(alt);
        }
        s.v23_points.push_back(smooth(1.0));
        s.v23_points.push_back(mixed);
        return s;
    }
};

using B46 = burgers_case<4, 6>;
using B85 = burgers_case<8, 5>;
using B32 = burgers_case<3, 2>;
using B11 = burgers_case<1, 1>;

static const auto spec_4_6 = B46::make_spec("burgers_steps<4,6>", {0.9, 0.7, 0.2, -0.4, -0.8, -0.1});
static const auto spec_8_5 = B85::make_spec("burgers_steps<8,5>", {-0.6, 0.5, 0.8, 0.3, -0.2});
static const auto spec_3_2 = B32::make_spec("burgers_steps<3,2>", {0.7, -0.3});
static const auto spec_1_1 = B11::make_spec("burgers_steps<1,1>", {-0.45});

#define BURGERS_VERIFY(LABEL, SPEC, CASE)                                                              \
    TEST_CASE("kink clearance of the V1 points: " LABEL) {                                            \
        double m = INFINITY;                                                                           \
        for (const auto& x : ::aad::verify::points(SPEC, SPEC.v1_points)) m = std::min(m, CASE::min_wave_speed(x)); \
        MESSAGE("min |a| over V1 points " << m << " (" LABEL ")");                                     \
        CHECK(m >= 1e-4);                                                                              \
    }                                                                                                  \
    TEST_CASE("V1 finite difference: " LABEL) { ::aad::verify::v1(SPEC, CASE::f, CASE::adj); }         \
    TEST_CASE("V2 dot-product: " LABEL) { ::aad::verify::v2(SPEC, CASE::f, CASE::adj); }              \
    TEST_CASE("V3 contract: " LABEL) { ::aad::verify::v3(SPEC, CASE::f, CASE::adj); }

BURGERS_VERIFY("burgers_steps<4,6>", spec_4_6, B46)
BURGERS_VERIFY("burgers_steps<8,5>", spec_8_5, B85)
BURGERS_VERIFY("burgers_steps<3,2>", spec_3_2, B32)
BURGERS_VERIFY("burgers_steps<1,1>", spec_1_1, B11)
