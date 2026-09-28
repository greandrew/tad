// tests/adjoint/test_piecewise_mix.cpp — V1/V2/V3 for piecewise_mix (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierB/piecewise_mix.hpp"
#include "src/adjoint/piecewise_mix_adj.hpp"

// piecewise_mix(x, y, z) = r*min(x,y) + atan2(y,x)*hi2 + |z-x|*lo2 + max(y,z)*e, r = hypot(x, y).
// Kinks: x == y (min, branch b1), y == z (max, branch b2), z == x (abs), d == r (branch b3); jump
// at y == 0, x < 0 (atan2); hypot/atan2 partials undefined at x = y = 0 (never sampled).
// V1 step is domain-scaled: h_i = eps^(1/3) * max(|x_i|, 2) ~ 1.2e-5, so 10h ~ 1.2e-4; every V1
// kink point sits 1e-3 (~83h) from its kink and >= 0.2 from every other kink. The x == y and
// y == z points exercise both arms of b1/b2 (and min/max), the z == x points both signs of abs,
// the d == r points both arms of b3 (d = |z - x|, r = hypot(0.6, 0.8) = 1), the atan2 points both
// sides of the jump. V2/V3 points sit exactly on each kink, on the jump, and on a triple tie.
// The 8 seeded random points on [-2, 2]^3 lie >= 0.10 from every kink and have |y| >= 1.17
// wherever x < 0 (checked once against the harness generator), and cover all arms of b1, b2, b3.
static const aad::verify::spec<3> piecewise_mix_spec{
    "piecewise_mix",
    {{-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}},
    {
        {1.0, 1.001, -1.5}, {1.0, 0.999, -1.5},     // x == y: b1 true / false
        {0.5, 1.2, 1.201}, {0.5, 1.2, 1.199},       // y == z: b2 false / true
        {1.5, -0.5, 1.501}, {1.5, -0.5, 1.499},     // z == x: abs sign + / -
        {0.6, 0.8, -0.401}, {0.6, 0.8, -0.399},     // d == r: b3 true / false
        {-1.0, 1e-3, 0.5}, {-1.0, -1e-3, 0.5},      // atan2 jump at y == 0, x < 0: both sides
    },
    {
        {1.0, 1.0, -1.5},                           // on x == y (tie -> x, both min and b1)
        {0.5, 1.2, 1.2},                            // on y == z (tie -> y, both max and b2)
        {1.5, -0.5, 1.5},                           // on z == x (sign(0) = +1)
        {0.6, 0.8, -0.4},                           // on d == r
        {-1.0, 0.0, 0.5},                           // on the atan2 jump
        {1.0, 1.0, 1.0},                            // triple tie x == y == z
        {1.0, 1.001, -1.5}, {0.6, 0.8, -0.399},     // off-kink arms
    },
};

AAD_VERIFY_ADJOINT(piecewise_mix, piecewise_mix_spec)
