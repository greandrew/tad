// tests/adjoint/test_piecewise_mix.cpp — V1/V2/V3 for piecewise_mix (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierB/piecewise_mix.hpp"
#include "src/adjoint/piecewise_mix_adj.hpp"

// piecewise_mix(x, y, z) = r*lo + th*hi2 + d*lo2 + hi*e, r = hypot(x, y), th = atan2(y, x),
// lo = min(x, y), hi = max(y, z), d = |z - x|, lo2/hi2/e the source-level branch forms.
// Kinks: x == y (min, b1), y == z (max, b2), z == x (abs), d == r (b3); jump at y == 0, x < 0
// (atan2 branch cut); hypot/atan2 partials undefined at x = y = 0 (not tested).
// V1 step is domain-scaled: h_i = eps^(1/3) * max(|x_i|, 2) ~ 1.2e-5, so 10h ~ 1.2e-4; every V1
// kink point sits at 1e-3 (~83h) from its kink, on both sides, and far from the other kinks.
// d == r points use the exact 3-4-5 triangles (0.75, 1.0) -> r = 1.25 and (0.6, 0.8) -> r = 1.
// V2/V3 points sit exactly on each kink, on the triple tie x = y = z, and on the atan2 cut.
static const aad::verify::spec<3> piecewise_mix_spec{
    "piecewise_mix",
    {{-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}},
    {
        {0.5, 0.501, -1.0}, {0.5, 0.499, -1.0},        // x == y
        {1.0, -0.5, -0.499}, {1.0, -0.5, -0.501},      // y == z
        {1.0, 1.5, 1.001}, {1.0, 1.5, 0.999},          // z == x
        {0.75, 1.0, -0.499}, {0.75, 1.0, -0.501},      // d == r, z < x
        {0.6, 0.8, 1.599}, {0.6, 0.8, 1.601},          // d == r, z > x
        {-1.0, 1.5, 0.3}, {-1.5, -1.0, 0.5},           // x < 0, away from the atan2 cut
    },
    {
        {0.5, 0.5, -1.0},      // x == y
        {1.0, -0.5, -0.5},     // y == z
        {1.0, 1.5, 1.0},       // z == x
        {0.75, 1.0, -0.5},     // d == r exactly, z < x
        {0.75, 1.0, 2.0},      // d == r exactly, z > x
        {1.0, 1.0, 1.0},       // x == y == z
        {-1.0, 0.0, 0.5},      // on the atan2 cut
        {0.5, 0.501, -1.0}, {-1.5, -1.0, 0.5},
    },
};

AAD_VERIFY_ADJOINT(piecewise_mix, piecewise_mix_spec)
