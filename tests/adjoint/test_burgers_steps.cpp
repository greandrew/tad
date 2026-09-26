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

// burgers_steps<STEPS, CELLS>(u0[CELLS]): the differentiated argument is the initial-state array, flattened.
// Kink: the upwind select at each interface, a = (u_i + u_{i+1}) / 2 >= 0, at every step.
// Random domains are sign-definite, so every predicate stays far from 0 by construction: for data of one sign the
// Murman-Roe update is the convex combination (1 - nu) u_i + nu u_{i-1}, nu = lambda (u_i + u_{i-1}) / 2 in (0, 0.5],
// so the state stays in [lo, hi] and |a| >= 0.1. Case A: u0 in [0.1, 1] (taken arm everywhere); case B: u0 in
// [-1, -0.1] (else arm everywhere).
// V1 hand points (h = eps^(1/3) * 1 ~ 6.1e-6, 10h ~ 6.1e-5): the opposite sign-definite state (other arm everywhere,
// |a| >= 0.2), and a shock + transonic-rarefaction state exercising both arms, traced by hand over every step:
// A [0.8 x3, -0.4 x3], 4 steps: min |a| = 0.0765; B [0.8 x2, -0.4 x3], 3 steps: min |a| = 0.1022.
// V2/V3 kink points: +-0.5 blocks give a = 0 exactly at both sign changes at step 0; the zero state is a = 0 everywhere.
// Cases: 4 steps on 6 cells and 3 steps on 5 cells.

template <int STEPS, int CELLS>
struct burgers_steps_case {
    static constexpr std::size_t N = std::size_t(CELLS);

    // Forward on double / dual<double>: pack the flat arguments into the array, call.
    static constexpr auto f = [](auto... a) {
        static_assert(sizeof...(a) == N);
        using S = std::tuple_element_t<0, std::tuple<decltype(a)...>>;
        const std::array<S, N> all{a...};
        S u0[CELLS];
        for (int i = 0; i < CELLS; ++i) u0[i] = all[std::size_t(i)];
        return burgers_steps<STEPS, CELLS>(u0);
    };

    // Adjoint: the same packing on ad<double> (struct copies carry .v and .a both ways; test code only).
    static constexpr auto adj = [](auto&... a) {
        static_assert(sizeof...(a) == N + 1);
        aad::ad<double>* p[] = {&a...};
        aad::ad<double> u0[CELLS];
        for (int i = 0; i < CELLS; ++i) u0[i] = *p[i];
        burgers_steps_adj<STEPS, CELLS>(u0, *p[N]);
        for (int i = 0; i < CELLS; ++i) *p[i] = u0[i];
    };

    static aad::verify::spec<N> make_spec(const char* name, aad::verify::range dom,
                                          std::array<double, N> other_arm, std::array<double, N> mixed,
                                          std::array<double, N> on_kink) {
        aad::verify::spec<N> s{name, {}, {}, {}};
        for (std::size_t i = 0; i < N; ++i) s.domain[i] = dom;
        s.v1_points.push_back(other_arm);
        s.v1_points.push_back(mixed);
        s.v23_points.push_back(other_arm);
        s.v23_points.push_back(mixed);
        s.v23_points.push_back(on_kink);
        s.v23_points.push_back(std::array<double, N>{});
        return s;
    }
};

using case_a = burgers_steps_case<4, 6>;
using case_b = burgers_steps_case<3, 5>;
static const auto spec_a = case_a::make_spec("burgers_steps N4 M6", {0.1, 1.0},
                                             {-0.2, -0.9, -0.5, -0.3, -0.8, -0.6},
                                             {0.8, 0.8, 0.8, -0.4, -0.4, -0.4},
                                             {0.5, 0.5, 0.5, -0.5, -0.5, -0.5});
static const auto spec_b = case_b::make_spec("burgers_steps N3 M5", {-1.0, -0.1},
                                             {0.3, 0.9, 0.5, 0.2, 0.7},
                                             {0.8, 0.8, -0.4, -0.4, -0.4},
                                             {0.5, 0.5, -0.5, -0.5, -0.5});

TEST_CASE("V1 finite difference: burgers_steps") {
    ::aad::verify::v1(spec_a, case_a::f, case_a::adj);
    ::aad::verify::v1(spec_b, case_b::f, case_b::adj);
}
TEST_CASE("V2 dot-product: burgers_steps") {
    ::aad::verify::v2(spec_a, case_a::f, case_a::adj);
    ::aad::verify::v2(spec_b, case_b::f, case_b::adj);
}
TEST_CASE("V3 contract: burgers_steps") {
    ::aad::verify::v3(spec_a, case_a::f, case_a::adj);
    ::aad::verify::v3(spec_b, case_b::f, case_b::adj);
}


// ================================================================================================
// Session B2 (study/PROTOCOL.md §12): the experimenter's Tier B points, added after this adjoint was
// installed verbatim from study run B/burgers_steps/full/r0. They are the frozen hidden test of that session
// (study/hidden_tests/tierB/burgers_steps_points.hpp and test_burgers_steps.cpp, sha256 in study/hidden_tests/tierB/
// SHA256SUMS), inlined so the test stays self-contained: points on the kinks and ties (V2/V3), clear of
// them (V1), and the smallest instantiation (one iteration of every loop). Every repeat's adjoint passed
// them (study/results/runs/B/burgers_steps/full/r<k>.hidden.json).
#include <array>
#include <cmath>
#include <cstdint>
#include <random>
#include <type_traits>
#include <vector>
#include "src/forward/tierB/burgers_steps.hpp"

namespace hidden {
template <class S>
inline constexpr bool is_ad = std::is_same_v<std::remove_cvref_t<S>, aad::ad<double>>;

// Standard normals for the LIBOR paths: Box-Muller on the verify generator (stdlib-independent).
inline std::array<double, 40> normals(std::uint64_t seed) {
    std::mt19937_64 g(seed);
    std::array<double, 40> z{};
    for (double& v : z) {
        const double u1 = 1.0 - aad::verify::u01(g), u2 = aad::verify::u01(g);
        v = std::sqrt(-2.0 * std::log(u1)) * std::cos(6.283185307179586 * u2);
    }
    return z;
}

template <std::size_t N>
std::array<double, N> fill(double v) { std::array<double, N> a{}; a.fill(v); return a; }
}  // namespace hidden

#define B2_VERIFY(LABEL, SPEC, F, ADJ)                                                        \
    TEST_CASE("V1 finite difference: " LABEL " (B2 points)") { ::aad::verify::v1(SPEC, F, ADJ); }                          \
    TEST_CASE("V2 dot-product: " LABEL " (B2 points)") { ::aad::verify::v2(SPEC, F, ADJ); }                          \
    TEST_CASE("V3 contract: " LABEL " (B2 points)") { ::aad::verify::v3(SPEC, F, ADJ); }
#define B2_VERIFY_IO(LABEL, SPEC, F, ADJ)                                                     \
    TEST_CASE("V1 finite difference: " LABEL " (B2 points)") { ::aad::verify::v1_io(SPEC, F, ADJ); }                       \
    TEST_CASE("V2 dot-product: " LABEL " (B2 points)") { ::aad::verify::v2_io(SPEC, F, ADJ); }                       \
    TEST_CASE("V3 contract: " LABEL " (B2 points)") { ::aad::verify::v3_io(SPEC, F, ADJ); }

namespace hidden {
template <int M>
std::array<double, M> burgers_profile(double base, double amp, double phase) {
    std::array<double, M> u{};
    for (int i = 0; i < M; ++i) u[i] = base + amp * std::sin(6.283185307179586 * i / M + phase);
    return u;
}
template <int M>
std::array<double, M> burgers_alternating(double v) {
    std::array<double, M> u{};
    for (int i = 0; i < M; ++i) u[i] = (i % 2 == 0) ? v : -v;
    return u;
}
template <int M>
std::array<double, M> burgers_one_tie() {   // positive state with one cell negated: two interfaces on a = 0
    std::array<double, M> u = fill<M>(0.6);
    u[1] = -0.6;
    return u;
}

template <int N, int M>
aad::verify::spec<M> burgers_steps_spec(const char* name) {
    aad::verify::spec<M> s{name, {}, {}, {}};
    for (int i = 0; i < M; ++i) s.domain[i] = {-1, 1};
    s.v1_points = {burgers_profile<M>(0.5, 0.3, 0), burgers_profile<M>(-0.5, 0.3, 0.4),
                   burgers_profile<M>(0.1, 0.7, 0.3)};
    s.v23_points = {fill<M>(0.0), burgers_alternating<M>(0.5), fill<M>(0.5), fill<M>(-0.5),
                    burgers_one_tie<M>()};
    return s;
}
inline const auto burgers_16_16 = burgers_steps_spec<16, 16>("hidden:burgers_steps<16,16>");
inline const auto burgers_1_3 = [] {
    aad::verify::spec<3> s{"hidden:burgers_steps<1,3>", {{-1, 1}, {-1, 1}, {-1, 1}}, {}, {}};
    s.v1_points = {{0.3, 0.6, 0.9}, {-0.3, -0.6, -0.9}};
    s.v23_points = {{0, 0, 0}, {0.5, -0.5, 0.2}, {0.4, 0.4, 0.4}};
    return s;
}();

template <int N, int M>
struct burgers_pack {
    template <class... A>
    static auto f(A... a) {
        using S = std::common_type_t<A...>;
        S u[M] = {a...};
        return burgers_steps<N>(u);
    }
    template <class... A>
    static void adj(A&... a) {   // M inputs, then the output
        aad::ad<double>* p[M + 1] = {&a...};
        aad::ad<double> u[M];
        for (int i = 0; i < M; ++i) u[i] = *p[i];
        burgers_steps_adj<N>(u, *p[M]);
        for (int i = 0; i < M; ++i) *p[i] = u[i];
    }
};
}  // namespace hidden

using B16 = hidden::burgers_pack<16, 16>;
using B1 = hidden::burgers_pack<1, 3>;
B2_VERIFY("burgers_steps<16,16>", hidden::burgers_16_16, [](auto... x) { return B16::f(x...); }, [](auto&... a) { B16::adj(a...); })
B2_VERIFY("burgers_steps<1,3>", hidden::burgers_1_3, [](auto... x) { return B1::f(x...); }, [](auto&... a) { B1::adj(a...); })
