// study/hidden_tests/tierC/mode8_loglik_points.hpp — hidden-test spec for mode8_loglik (scale 1).
// Slots: M (M_earth), R (R_earth) | ln L. The observations (TRAPPIST-1 f: 1.039 +- 0.031, 1.045 +- 0.013)
// are R7 constants of the instantiation, passed as double.
#pragma once
#include "hidden_common.hpp"
#include "src/forward/tierC/mode8_loglik.hpp"

namespace hidden {
inline const aad::verify::spec<2> mode8_loglik_spec{
    "hidden:mode8_loglik",
    {{0.9, 1.2}, {0.9, 1.2}},
    {{1.0, 0.98427090424847552}, {1.1, 1.05}},
    {{1.039, 1.045},     // zero residuals: pow(0, 2)
     {1.039, 1.0014813658553696},
     {0.95, 1.045}},
};
struct mode8_loglik_call {
    static constexpr std::size_t NI = 2;
    static constexpr std::array<double, 3> sc = {1, 1, 1};
    static constexpr double Mobs = 1.039, sM = 0.031, Robs = 1.045, sR = 0.013;
    template <class A>
    static void call(std::array<A, 2>& in, std::array<A, 1>& out) {
        if constexpr (is_ad<A>) mode8_loglik_adj(in[0], in[1], Mobs, sM, Robs, sR, out[0]);
        else out[0] = mode8_loglik(in[0], in[1], A(Mobs), A(sM), A(Robs), A(sR));
    }
};
using mode8_loglik_pack = scalar_pack<mode8_loglik_call>;
}  // namespace hidden
