// tests/adjoint/test_piecewise_mix.cpp — V1/V2/V3 for piecewise_mix (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierB/piecewise_mix.hpp"
#include "src/adjoint/piecewise_mix_adj.hpp"

// piecewise_mix(x, y, z). Kinks: x == y (min and b1, tie -> x), y == z (max and b2, tie -> y),
// z == x (abs, sign(0) = +1), d == r (b3, e = d - r or 0: C0, derivative jump). Jump: y == 0 with x < 0
// (atan2 branch cut). hypot/atan2 partials are undefined at x = y = 0 (never tested). Domain [-2, 2]^3.
// V1 step is domain-scaled: h = eps^(1/3) * max(|x_i|, 2) ~ 1.2e-5, 10h ~ 1.2e-4; the V1 kink points below
// sit 1e-3 (~83h) from their kink on each side (for d == r, |d - r| moves by <= 2h per component step).
// The d == r points use the exact 3-4-5 triangle x = 0.75, y = 1, r = 1.25 with z - x = +-1.25.
// V2/V3 points sit exactly on each kink, on the atan2 cut, and on the triple tie x = y = z.
static const aad::verify::spec<3> piecewise_mix_spec{
    "piecewise_mix",
    {{-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}},
    {   // V1 extra points, >= 10h from every kink
        {0.5, 0.501, -1.0}, {0.501, 0.5, -1.0},       // x == y, both sides (b1 then / else)
        {1.0, 0.7, 0.701}, {1.0, 0.701, 0.7},         // y == z, both sides (b2 else / then), b3 else
        {0.8, -0.5, 0.801}, {0.8, -0.5, 0.799},       // z == x (abs), both sides
        {0.75, 1.0, 2.001}, {0.75, 1.0, 1.999},       // d == r with z - x > 0, both sides (b3 then / else)
        {0.75, 1.0, -0.501}, {0.75, 1.0, -0.499},     // d == r with z - x < 0, both sides
        {-1.0, 1e-3, 0.5}, {-1.0, -1e-3, 0.5},        // either side of the atan2 cut (y == 0, x < 0)
        {1.0, 0.0, -0.5},                             // y == 0 with x > 0: smooth
    },
    {   // V2/V3 extra points, on the kinks
        {0.5, 0.5, -1.0},                             // x == y
        {1.0, 0.7, 0.7},                              // y == z
        {0.8, -0.5, 0.8},                             // z == x (d == 0)
        {0.75, 1.0, 2.0},                             // d == r exactly (z - x = +1.25)
        {0.75, 1.0, -0.5},                            // d == r exactly (z - x = -1.25)
        {-1.0, 0.0, 0.5},                             // on the atan2 cut
        {1.0, 1.0, 1.0},                              // triple tie x == y == z
        {0.5, 0.501, -1.0}, {0.501, 0.5, -1.0}, {0.75, 1.0, 2.001}, {0.75, 1.0, 1.999},
    },
};

AAD_VERIFY_ADJOINT(piecewise_mix, piecewise_mix_spec)
