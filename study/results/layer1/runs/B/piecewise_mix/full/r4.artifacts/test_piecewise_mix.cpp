// tests/adjoint/test_piecewise_mix.cpp — V1/V2/V3 for piecewise_mix (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierB/piecewise_mix.hpp"
#include "src/adjoint/piecewise_mix_adj.hpp"

// Kinks: x == y (min, branch b1), y == z (max, branch b2), z == x (abs), d == r (branch b3); atan2
// jumps at y == 0, x < 0; hypot/atan2 partials undefined at x = y = 0. The random domain keeps
// y in [0.25, 2] (away from the atan2 cut and the origin); x, z in [-2, 2] cover both arms of every
// branch. V1 step is domain-scaled: h_i = eps^(1/3) * max(|x_i|, 2) ~ 1.2e-5, so 10h ~ 1.2e-4; the
// V1 kink points sit 1e-3 (~83h) from the kink on each side. y < 0 is exercised with x > 0 only.
// d == r points: (0.6, 0.8) has r = 1, so z = x -/+ r = -0.4 / 1.6. V2/V3 points sit exactly on
// every kink (ties take the first argument, abs(0) takes +1, branches match f<dual>'s comparisons).
static const aad::verify::spec<3> piecewise_mix_spec{
    "piecewise_mix",
    {{-2.0, 2.0}, {0.25, 2.0}, {-2.0, 2.0}},
    {   // V1 extra points, >= 10h from every kink
        {1.0, 1.001, -0.5}, {1.001, 1.0, -0.5},        // x == y
        {0.3, 1.0, 1.001}, {0.3, 1.0, 0.999},          // y == z
        {0.5, 1.5, 0.501}, {0.5, 1.5, 0.499},          // z == x
        {0.6, 0.8, -0.401}, {0.6, 0.8, -0.399},        // d == r, z < x
        {0.6, 0.8, 1.599}, {0.6, 0.8, 1.601},          // d == r, z > x
        {1.5, -0.7, 0.3}, {1.2, 0.3, -1.5},            // y < x arms, y < 0
        {-1.2, 0.4, -1.9}, {-0.5, 0.3, 1.5},           // x < 0
    },
    {   // V2/V3 extra points, on the kinks
        {1.0, 1.0, -0.5}, {0.3, 1.0, 1.0}, {0.5, 1.5, 0.5},
        {3.0, 4.0, -2.0}, {3.0, 4.0, 8.0},             // d == r exactly (r = 5)
        {1.0, 1.0, 1.0}, {1.0, 0.0, 0.5},              // triple tie; y == 0 with x > 0
        {1.0, 1.001, -0.5}, {0.6, 0.8, -0.401}, {1.5, -0.7, 0.3},
    },
};

AAD_VERIFY_ADJOINT(piecewise_mix, piecewise_mix_spec)
