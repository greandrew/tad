// study/hidden_tests/tierB/piecewise_mix_points.hpp — hidden-test spec for piecewise_mix.
#pragma once
#include "hidden_common.hpp"
#include "src/forward/tierB/piecewise_mix.hpp"

namespace hidden {
inline const aad::verify::spec<3> piecewise_mix_spec{
    "hidden:piecewise_mix",
    {{-2, 2}, {-2, 2}, {-2, 2}},
    {   // V1: >= 10h from every tie, the atan2 cut and the origin
        {0.5, 1.2, -0.7}, {-1.3, 0.8, 0.4}, {1.5, -0.6, 0.9}, {-0.4, -1.1, 1.6},
    },
    {   // V2/V3: exactly on the ties and kinks
        {0.3, 0.3, -1},      // x = y: min and the lo2 branch
        {1, -0.5, -0.5},     // y = z: max and the hi2 branch
        {0.7, -1, 0.7},      // z = x: abs at 0, sign(0) = +1
        {0, 0.5, -0.5},      // d = r exactly: the hinge branch
        {-1, 0, 0.3},        // y = 0, x < 0: on the atan2 cut
        {1, 1, 1},           // x = y = z: three ties at once
        {0.7, 0, 1.2},       // hypot on an axis
    },
};
struct piecewise_mix_pack {
    template <class S>
    static S f(S x, S y, S z) { return piecewise_mix(x, y, z); }
    template <class A>
    static void adj(A& x, A& y, A& z, A& out) { piecewise_mix_adj(x, y, z, out); }
};
}  // namespace hidden
