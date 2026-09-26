// study/hidden_tests/tierB/lorenz_rk4_points.hpp — hidden-test specs for lorenz_rk4.
#pragma once
#include "hidden_common.hpp"
#include "src/forward/tierB/lorenz_rk4.hpp"

namespace hidden {
inline aad::verify::spec<6> lorenz_rk4_spec(const char* name) {
    aad::verify::spec<6> s{name, {{-15, 15}, {-15, 15}, {5, 40}, {8, 12}, {20, 35}, {2, 3.5}}, {}, {}};
    const std::vector<std::array<double, 6>> pts = {
        {1, 1, 1, 10, 28, 8.0 / 3},        // the classic start
        {0, 0, 0, 10, 28, 8.0 / 3},        // the fixed point at the origin
        {5, -3, 20, 10, 28, 8.0 / 3},      // a symmetric pair: z and its (z0, sigma, rho, beta)
        {-5, 3, 20, 10, 28, 8.0 / 3},      //   gradient agree, the (x0, y0) gradient changes sign
        {0.5, -2, 25, 10, 28, 8.0 / 3},    // near the lobe switch (x crosses 0)
    };
    s.v1_points = pts;
    s.v23_points = pts;
    return s;
}
inline const auto lorenz_32 = lorenz_rk4_spec("hidden:lorenz_rk4<32>");
inline const auto lorenz_1 = lorenz_rk4_spec("hidden:lorenz_rk4<1>");

template <int N>
struct lorenz_pack {
    template <class S>
    static S f(S x, S y, S z, S s, S r, S b) { return lorenz_rk4<N>(x, y, z, s, r, b); }
    template <class A>
    static void adj(A& x, A& y, A& z, A& s, A& r, A& b, A& out) { lorenz_rk4_adj<N>(x, y, z, s, r, b, out); }
};
}  // namespace hidden
