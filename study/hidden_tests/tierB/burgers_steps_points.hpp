// study/hidden_tests/tierB/burgers_steps_points.hpp — hidden-test specs and pack for burgers_steps.
#pragma once
#include "hidden_common.hpp"
#include "src/forward/tierB/burgers_steps.hpp"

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
