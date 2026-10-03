// tests/adjoint/test_piecewise_mix.cpp — V1/V2/V3 for piecewise_mix (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierB/piecewise_mix.hpp"
#include "src/adjoint/piecewise_mix_adj.hpp"

// Domain [-2, 2]^3. Kinks at x = y (min, b1), y = z (max, b2), z = x (abs), d = r (b3); a jump at
// y = 0 with x < 0 (atan2); hypot/atan2 partials undefined at x = y = 0 (never used as a point).
// V1 step h = eps^(1/3) * max(|x_i|, 2) ~ 1.2e-5, 10h ~ 1.2e-4: the V1 points below sit 1e-3 (~ 83h) on
// each side of every kink and of the atan2 jump. V2/V3 points sit exactly on them (ties take the first
// argument; abs(0) takes sign +1; hypot(0.75, 1) = 1.25 exactly, so |z - x| = r exactly at z = 2, -0.5).
static const aad::verify::spec<3> piecewise_mix_spec{
    "piecewise_mix",
    {{-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}},
    {   // V1 extra points, >= 10h from every kink
        {0.5, 0.501, -1.0},      // x < y: b1 true, min -> x
        {0.501, 0.5, -1.0},      // x > y: b1 false, min -> y
        {1.0, 0.3, 0.299},       // y > z: b2 true, max -> y; d < r: e = 0
        {1.0, 0.3, 0.301},       // y < z: b2 false, max -> z
        {0.8, -0.5, 0.801},      // z > x: abs arm +
        {0.8, -0.5, 0.799},      // z < x: abs arm -
        {0.6, 0.8, 1.601},       // d - r ~ +1e-3: b3 true (z > x)
        {0.6, 0.8, 1.599},       // d - r ~ -1e-3: b3 false
        {0.6, 0.8, -0.401},      // d - r ~ +1e-3: b3 true (z < x)
        {0.6, 0.8, -0.399},      // d - r ~ -1e-3: b3 false
        {-1.0, 1e-3, 0.5},       // x < 0, y just above the atan2 jump
        {-1.0, -1e-3, 0.5},      // x < 0, y just below the atan2 jump
    },
    {   // V2/V3 extra points, on the kinks and ties
        {0.5, 0.5, -1.0},        // x == y
        {1.0, 0.3, 0.3},         // y == z
        {0.8, -0.5, 0.8},        // z == x: d = 0
        {0.75, 1.0, 2.0},        // d == r == 1.25 (z > x)
        {0.75, 1.0, -0.5},       // d == r == 1.25 (z < x)
        {-1.0, 0.0, 0.5},        // on the atan2 jump (y = +0, x < 0)
        {-1.0, -0.0, 0.5},       // on the atan2 jump (y = -0, x < 0)
        {0.5, 0.5, 0.5},         // x == y == z: every tie at once
        {0.5, 0.501, -1.0},
        {0.6, 0.8, 1.601},
        {-1.0, 1e-3, 0.5},
    },
};

AAD_VERIFY_ADJOINT(piecewise_mix, piecewise_mix_spec)
