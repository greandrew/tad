// tests/adjoint/test_piecewise_mix.cpp — V1/V2/V3 for piecewise_mix (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierB/piecewise_mix.hpp"
#include "src/adjoint/piecewise_mix_adj.hpp"

// piecewise_mix(x, y, z) = r*lo + th*hi2 + d*lo2 + hi*e, r = hypot(x, y), th = atan2(y, x),
// lo = min(x, y), hi = max(y, z), d = |z - x|, lo2/hi2/e the source-level branch forms.
// Kinks: x == y (min, b1), y == z (max, b2), z == x (abs), d == r (b3). atan2 jumps at y == 0, x < 0
// and hypot/atan2 partials are undefined at x == y == 0: the random domain keeps x in [0.25, 2] so
// neither is reached; hand points with x < 0 keep |y| = 0.5 away from the jump.
// V1 step is domain-scaled: h_x = h_y = eps^(1/3) * 2 ~ 1.2e-5, h_z = eps^(1/3) * 3 ~ 1.8e-5, so
// 10h <= 1.8e-4; every V1 kink point sits 1e-3 (>= 55h) from its kink on each side, and at least
// that far from every other kink. V2/V3 points sit exactly on the kinks (incl. a triple tie).
static const aad::verify::spec<3> piecewise_mix_spec{
    "piecewise_mix",
    {{0.25, 2.0}, {-2.0, 2.0}, {-3.0, 3.0}},
    {
        {1.0, 1.001, -1.5}, {1.0, 0.999, -1.5},     // x == y (b1, min), d > r
        {0.5, 1.2, 1.201}, {0.5, 1.2, 1.199},       // y == z (b2, max), d < r (e = 0 arm)
        {1.5, -1.0, -1.001}, {1.5, -1.0, -0.999},   // y == z, d > r (e = d - r arm)
        {1.0, 0.3, 1.001}, {1.0, 0.3, 0.999},       // z == x (abs)
        {0.6, 0.8, 1.601}, {0.6, 0.8, 1.599},       // d == r (b3) with z > x, r = 1
        {0.6, 0.8, -0.401}, {0.6, 0.8, -0.399},     // d == r (b3) with z < x, r = 1
        {-1.0, 0.5, 0.2}, {-1.0, -0.5, 0.2},        // x < 0, away from the atan2 jump
    },
    {
        {1.0, 1.0, -1.5}, {0.5, 1.2, 1.2}, {1.5, -1.0, -1.0}, {1.0, 0.3, 1.0},
        {0.6, 0.8, 1.6}, {0.6, 0.8, -0.4}, {1.0, 1.0, 1.0}, {-1.0, 0.5, 0.2},
        {1.0, 1.001, -1.5}, {0.6, 0.8, 1.599},
    },
};

AAD_VERIFY_ADJOINT(piecewise_mix, piecewise_mix_spec)
