// study/hidden_tests/tierC/debye3_points.hpp — hidden-test spec for debye3 (dimensionless: scale 1).
// Regions: series x < 2·√2·√ε ≈ 4.2e-8; Chebyshev x ≤ 4; exp-sum x < 35.35 (count ⌊708.396/x⌋, at most 177;
// a count change moves D3 by ~e^-708, so it is not a kink); asymptote below / above xcut = 708.396.
// The series region is on V2/V3 points only: with f ≈ 1 at x ≈ 1e-8, the §9 step (6e-6·x) leaves a
// central difference dominated by rounding.
#pragma once
#include "hidden_common.hpp"
#include "src/forward/tierC/debye3.hpp"

namespace hidden {
inline constexpr double debye3_x_series = 2.0 * 1.41421356237309504880168872421 * 1.4901161193847656e-08;
inline constexpr double debye3_x_expsum = -(0.69314718055994530942 + (-3.6043653389117154e+01));
inline constexpr double debye3_xcut = -(-7.0839641853226408e+02);

inline const aad::verify::spec<1> debye3_spec{
    "hidden:debye3",
    {{0.5, 30}},
    {   // V1: interior of every region but the series
        {2.0}, {3.9}, {4.1}, {17.0}, {50.0}, {200.0}, {1000.0},
    },
    {   // V2/V3: on the region boundaries and the exp-sum count changes
        {0.0},                          // series at x = 0
        {1e-9},                         // series
        {debye3_x_series},              // series / Chebyshev boundary (Chebyshev at equality)
        {4.0},                          // Chebyshev / exp-sum boundary (x <= 4 is Chebyshev)
        {debye3_xcut / 177},            // largest exp-sum count, just above x = 4
        {debye3_xcut / 100},            // a count change inside the exp-sum region
        {debye3_x_expsum},              // exp-sum / asymptote boundary
        {debye3_xcut},                  // asymptote / pure power boundary
        {0.5},
    },
};

struct debye3_call {
    static constexpr std::size_t NI = 1;
    static constexpr std::array<double, 2> sc = {1, 1};
    template <class A>
    static void call(std::array<A, 1>& in, std::array<A, 1>& out) {
        if constexpr (is_ad<A>) debye3_adj(in[0], out[0]);
        else out[0] = debye3(in[0]);
    }
};
using debye3_pack = scalar_pack<debye3_call>;
}  // namespace hidden
