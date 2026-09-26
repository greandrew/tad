// tests/adjoint/test_burgers_steps.cpp — V1/V2/V3 for burgers_steps (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierB/burgers_steps.hpp"
#include "src/adjoint/burgers_steps_adj.hpp"

#include <array>
#include <type_traits>

// burgers_steps<N, M>(u0[M]) = sum_i (u_i^N)^2. The M cells of u0 are flattened into the driver's
// argument list. Kinks: the flux select a = (u_i + u_{i+1})/2 >= 0 at every step and interface.
// Random domains are same-sign, [0.2, 0.9] or [-0.9, -0.2]: there the Murman-Roe flux is plain
// upwind, monotone for lambda*max|u| <= 0.45, so every state stays in the domain and |a| >= 0.2
// at every step (>> 10h, h ~ 5.5e-6).
// Hand-chosen V1 points (predicates >= 10h from flipping at every step):
//  - mixed sign (0.8, 0.6, -0.4, -0.8, -0.6, 0.4), both arms in the same step, min |a| ~ 0.034 over
//    5 steps (hand-simulated); its reflection-negation v_j = -u_{-j} (-0.8, -0.4, 0.6, 0.8, 0.4, -0.6)
//    has the same |a| (the scheme is equivariant away from ties);
//  - period-2 data: a is the conserved mean at every interface and step, so (0.7, -0.3, ...) takes the
//    a >= 0 arm with negative u_i (|a| = 0.2) and (-0.8, 0.3, ...) the a < 0 arm with positive u_{i+1}
//    (|a| = 0.25).
// V2/V3 extra points on the kink: (0.5, -0.5, ...) has a == 0 at every interface and step (tie arm
// a >= 0), (0.3, -0.3, 0.6, ...) has a == 0 at one interface at step 0, and all-zero data.
// Sizes: N = 5, M = 6 (main); N = 3, M = 2 (ip == im, periodic aliasing); N = 2, M = 1 (i == ip == im).

namespace {

template <int N, int M>
auto forward() {
    return [](auto... x) {
        static_assert(sizeof...(x) == M);
        using S = std::common_type_t<decltype(x)...>;
        const S a[M] = {x...};
        return burgers_steps<N, M>(a);
    };
}

// Adjoint: the driver passes M ad<double>& cells then the ad<double>& output; pack the cells into the
// array parameter and unpack afterwards (struct copies carry .v and .a both ways; test code only).
template <int N, int M>
auto adjoint() {
    return [](auto&... a) {
        static_assert(sizeof...(a) == M + 1);
        static_assert((std::is_same_v<std::remove_reference_t<decltype(a)>, aad::ad<double>> && ...));
        aad::ad<double>* p[M + 1] = {&a...};
        aad::ad<double> x[M];
        for (int i = 0; i < M; ++i) x[i] = *p[i];
        burgers_steps_adj<N, M>(x, *p[M]);
        for (int i = 0; i < M; ++i) *p[i] = x[i];
    };
}

template <int M>
aad::verify::spec<M> make_spec(const char* name, double lo, double hi,
                               std::vector<std::array<double, M>> v1, std::vector<std::array<double, M>> v23) {
    aad::verify::spec<M> s{name, {}, {}, {}};
    for (int i = 0; i < M; ++i) s.domain[i] = {lo, hi};
    s.v1_points = v1;
    s.v23_points = v23;
    return s;
}

const aad::verify::spec<6> spec_pos6 = make_spec<6>(
    "burgers_steps N=5 M=6 positive", 0.2, 0.9,
    {{0.8, 0.6, -0.4, -0.8, -0.6, 0.4}, {0.7, -0.3, 0.7, -0.3, 0.7, -0.3}},
    {{0.8, 0.6, -0.4, -0.8, -0.6, 0.4}, {0.5, -0.5, 0.5, -0.5, 0.5, -0.5}, {0.3, -0.3, 0.6, 0.7, 0.5, 0.4},
     {0.0, 0.0, 0.0, 0.0, 0.0, 0.0}});
const aad::verify::spec<6> spec_neg6 = make_spec<6>(
    "burgers_steps N=5 M=6 negative", -0.9, -0.2,
    {{-0.8, -0.4, 0.6, 0.8, 0.4, -0.6}, {-0.8, 0.3, -0.8, 0.3, -0.8, 0.3}},
    {{-0.8, -0.4, 0.6, 0.8, 0.4, -0.6}, {-0.8, 0.3, -0.8, 0.3, -0.8, 0.3}});
const aad::verify::spec<2> spec_pos2 = make_spec<2>(
    "burgers_steps N=3 M=2 positive", 0.2, 0.9,
    {{0.7, -0.3}, {-0.8, 0.3}},
    {{0.7, -0.3}, {-0.8, 0.3}, {0.5, -0.5}});
const aad::verify::spec<2> spec_neg2 = make_spec<2>("burgers_steps N=3 M=2 negative", -0.9, -0.2, {}, {});
const aad::verify::spec<1> spec_1 = make_spec<1>(
    "burgers_steps N=2 M=1", 0.2, 0.9, {{-0.5}}, {{-0.5}, {0.0}});

}  // namespace

TEST_CASE("V1 finite difference: burgers_steps") {
    ::aad::verify::v1(spec_pos6, forward<5, 6>(), adjoint<5, 6>());
    ::aad::verify::v1(spec_neg6, forward<5, 6>(), adjoint<5, 6>());
    ::aad::verify::v1(spec_pos2, forward<3, 2>(), adjoint<3, 2>());
    ::aad::verify::v1(spec_neg2, forward<3, 2>(), adjoint<3, 2>());
    ::aad::verify::v1(spec_1, forward<2, 1>(), adjoint<2, 1>());
}
TEST_CASE("V2 dot-product: burgers_steps") {
    ::aad::verify::v2(spec_pos6, forward<5, 6>(), adjoint<5, 6>());
    ::aad::verify::v2(spec_neg6, forward<5, 6>(), adjoint<5, 6>());
    ::aad::verify::v2(spec_pos2, forward<3, 2>(), adjoint<3, 2>());
    ::aad::verify::v2(spec_neg2, forward<3, 2>(), adjoint<3, 2>());
    ::aad::verify::v2(spec_1, forward<2, 1>(), adjoint<2, 1>());
}
TEST_CASE("V3 contract: burgers_steps") {
    ::aad::verify::v3(spec_pos6, forward<5, 6>(), adjoint<5, 6>());
    ::aad::verify::v3(spec_neg6, forward<5, 6>(), adjoint<5, 6>());
    ::aad::verify::v3(spec_pos2, forward<3, 2>(), adjoint<3, 2>());
    ::aad::verify::v3(spec_neg2, forward<3, 2>(), adjoint<3, 2>());
    ::aad::verify::v3(spec_1, forward<2, 1>(), adjoint<2, 1>());
}
