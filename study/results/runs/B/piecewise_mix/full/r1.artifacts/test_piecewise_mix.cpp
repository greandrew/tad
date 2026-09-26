// tests/adjoint/test_piecewise_mix.cpp — V1/V2/V3 for piecewise_mix (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierB/piecewise_mix.hpp"
#include "src/adjoint/piecewise_mix_adj.hpp"

// piecewise_mix(x, y, z). Kinks at x == y (min and the b1 branch, tie -> x), y == z (max and the b2
// branch, tie -> y), z == x (abs, sign(0) = +1), d == r (b3 branch, d = |z - x|, r = hypot(x, y)).
// hypot/atan2 partials are undefined at x = y = 0 and atan2 jumps at y = 0, x < 0: the random domain
// keeps y in [0.25, 2] so r > 0 and neither applies. V1 step is domain-scaled: h_i = eps^(1/3) *
// max(|x_i|, 2) ~ 1.2e-5, so 10h ~ 1.2e-4; each V1 kink point sits 1e-3 (~83h) on one side of exactly
// one kink and far from the others. (1.5, -0.5, 0.3) exercises atan2 with y < 0, x > 0 (smooth there).
// V2/V3 points sit exactly on the kinks (incl. the triple tie x = y = z and y = 0, x < 0 for atan2).
static const aad::verify::spec<3> piecewise_mix_spec{
    "piecewise_mix",
    {{-2.0, 2.0}, {0.25, 2.0}, {-2.0, 2.0}},
    {
        {0.8, 0.801, -1.0}, {0.8, 0.799, -1.0},     // x vs y (b1, min), d > r arm
        {1.0, 1.001, 1.5},  {1.0, 0.999, 1.5},      // x vs y (b1, min), d < r arm
        {-1.0, 0.7, 0.701}, {-1.0, 0.7, 0.699},     // y vs z (b2, max)
        {0.5, 1.5, 0.501},  {0.5, 1.5, 0.499},      // z vs x (abs)
        {0.6, 0.8, 1.601},  {0.6, 0.8, 1.599},      // d vs r (b3), z = x + r
        {0.6, 0.8, -0.401}, {0.6, 0.8, -0.399},     // d vs r (b3), z = x - r
        {1.5, -0.5, 0.3},                            // atan2 with y < 0, x > 0
    },   // V1 extra points, >= 10h from every kink
    {
        {0.8, 0.8, -1.0}, {1.0, 1.0, 1.5}, {-1.0, 0.7, 0.7}, {0.5, 1.5, 0.5},
        {0.6, 0.8, 1.6}, {0.6, 0.8, -0.4}, {1.0, 1.0, 1.0}, {-1.0, 0.0, 0.5},
        {0.8, 0.801, -1.0}, {0.6, 0.8, 1.599}, {1.5, -0.5, 0.3},
    },   // V2/V3 extra points, incl. exactly on each kink
};

AAD_VERIFY_ADJOINT(piecewise_mix, piecewise_mix_spec)
