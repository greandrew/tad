// tests/adjoint/test_piecewise_mix.cpp — V1/V2/V3 for piecewise_mix (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierB/piecewise_mix.hpp"
#include "src/adjoint/piecewise_mix_adj.hpp"

// Kinks: x == y (min, b1), y == z (max, b2), z == x (abs), d == r (b3); jump at y == 0, x < 0
// (atan2); hypot/atan2 partials undefined at x = y = 0. The random domain keeps every predicate far
// from its threshold: y - x >= 0.1, z - y >= 1.5, d - r >= 2.0 - hypot(0.5, 1.0) ~ 0.88, x > 0.
// V1 step is domain-scaled: h_i = eps^(1/3) * max(|x_i|, D_i) ~ 3.0e-6 (x), 6.1e-6 (y), 1.8e-5 (z),
// so 10h <= 1.8e-4 (larger only for points outside the domain, still << the gaps below). Hand-chosen
// V1 points reach the other arm of every select/branch and sit 1e-3 (>= 55h) from the near kinks.
// V2/V3 points sit exactly on each kink (ties take the first argument / the recorded arm).
static const aad::verify::spec<3> piecewise_mix_spec{
    "piecewise_mix",
    {{0.2, 0.5}, {0.6, 1.0}, {2.5, 3.0}},
    {
        {1.0, 0.5, 3.0},       // x > y (lo2 = y, min -> y), y < z, d > r
        {0.3, 1.0, 0.6},       // y > z (hi2 = y, max -> y), d < r (e = 0)
        {0.8, 0.9, 0.2},       // z < x (abs negative arm), y > z, d < r
        {0.3, 0.4, -2.5},      // z < x with d > r, y > z
        {-0.8, 0.5, 0.1},      // x < 0, y > 0 (atan2 quadrant II), d < r by 0.043
        {-0.7, -0.4, 1.5},     // x < 0, y < 0 (atan2 quadrant III), d > r
        {0.5, 0.501, 2.8},     // x < y by 1e-3
        {0.501, 0.5, 2.8},     // x > y by 1e-3
        {0.3, 0.8, 0.801},     // y < z by 1e-3
        {0.3, 0.801, 0.8},     // y > z by 1e-3
        {0.3, 0.4, 0.801},     // d - r = +1e-3 (r = 0.5)
        {0.3, 0.4, 0.799},     // d - r = -1e-3
        {0.3, 0.9, 0.301},     // z - x = +1e-3 (abs)
        {0.3, 0.9, 0.299},     // z - x = -1e-3 (abs)
    },
    {
        {0.5, 0.5, 2.8},       // x == y
        {0.3, 0.8, 0.8},       // y == z
        {0.3, 0.9, 0.3},       // z == x (d = 0, sign(0) = +1)
        {0.6, 0.8, 1.6},       // d == r == 1
        {1.0, 1.0, 1.0},       // x == y == z
        {-0.5, 0.0, 1.0},      // on the atan2 jump (y = 0, x < 0)
        {1.0, 0.5, 3.0},
        {0.3, 1.0, 0.6},
        {0.3, 0.4, -2.5},
        {-0.8, 0.5, 0.1},
    },
};

AAD_VERIFY_ADJOINT(piecewise_mix, piecewise_mix_spec)
