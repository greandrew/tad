// tests/adjoint/test_piecewise_mix.cpp — V1/V2/V3 for piecewise_mix (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierB/piecewise_mix.hpp"
#include "src/adjoint/piecewise_mix_adj.hpp"

// piecewise_mix(x, y, z) = r*lo + th*hi2 + d*lo2 + hi*e, r = hypot(x, y), th = atan2(y, x),
// lo = min(x, y), hi = max(y, z), d = |z - x|; source branches lo2 (x <= y), hi2 (y >= z),
// e = d - r if d >= r else 0 (recorded bools b1, b2, b3). Kinks: x = y, y = z, z = x, d = r;
// jump at y = 0, x < 0 (atan2); hypot/atan2 partials undefined at x = y = 0.
// Random domain: x in [0.5, 3] keeps the random points off the atan2 jump and the origin; y, z in
// [-3, 3] reach both arms of every branch. V1 step h_i = eps^(1/3) * max(|x_i|, 3) ~ 1.8e-5, so
// 10h ~ 1.8e-4; the V1 kink points sit 1e-3 (~55h) on both sides of each kink, and the x < 0 points
// keep |y| >= 0.01 from the atan2 jump. V2/V3 points sit exactly on the kinks (x = y, y = z, z = x,
// the triple tie, d = r via hypot(3, 4) = 5) and on the atan2 jump (y = 0, x = -1).
static const aad::verify::spec<3> piecewise_mix_spec{
    "piecewise_mix",
    {{0.5, 3.0}, {-3.0, 3.0}, {-3.0, 3.0}},
    {
        {1.5, 1.501, 0.2}, {1.5, 1.499, 0.2},                                 // x = y +- 1e-3
        {1.0, 0.5, 0.501}, {1.0, 0.5, 0.499},                                 // y = z +- 1e-3
        {1.0, 2.0, 1.001}, {1.0, 2.0, 0.999},                                 // z = x +- 1e-3
        {1.0, 0.5, -0.119033988749895}, {1.0, 0.5, -0.117033988749895},       // d = r +- 1e-3 (z < x)
        {0.8, -0.6, 1.801}, {0.8, -0.6, 1.799},                               // d = r +- 1e-3 (z > x)
        {-1.5, 0.7, -0.4}, {-1.5, -0.7, 0.4}, {-2.0, 0.01, 1.0}, {-2.0, -0.01, 1.0},   // x < 0, off the jump
    },
    {
        {1.0, 1.0, 0.2}, {1.0, 0.5, 0.5}, {1.0, 2.0, 1.0}, {1.0, 1.0, 1.0},  // x = y, y = z, z = x, triple tie
        {3.0, 4.0, -2.0}, {3.0, -4.0, 8.0},                                   // d = r exactly (5 = 5)
        {-1.0, 0.0, 0.5},                                                     // atan2 jump y = 0, x < 0
        {1.5, 1.501, 0.2}, {0.8, -0.6, 1.801}, {-1.5, -0.7, 0.4},
    },
};

AAD_VERIFY_ADJOINT(piecewise_mix, piecewise_mix_spec)
