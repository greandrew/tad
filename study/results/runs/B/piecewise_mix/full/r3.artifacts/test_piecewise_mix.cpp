// tests/adjoint/test_piecewise_mix.cpp — V1/V2/V3 for piecewise_mix (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierB/piecewise_mix.hpp"
#include "src/adjoint/piecewise_mix_adj.hpp"

// piecewise_mix(x, y, z) = r*lo + th*hi2 + d*lo2 + hi*e, r = hypot(x, y), th = atan2(y, x), lo = min(x, y),
// hi = max(y, z), d = |z - x|; source branches lo2 (x <= y), hi2 (y >= z), e (d >= r). Kinks at x = y, y = z,
// z = x and d = r. Constraints (partials.md): hypot/atan2 partials undefined at x = y = 0, atan2 jumps at y = 0,
// x < 0. The random domain keeps y in [0.2, 2] (y > 0: no atan2 jump, r > 0) while x, z in [-2, 2] reach
// every kink and both arms of every branch. V1 step h_i = eps^(1/3) * max(|x_i|, 2) ~ 1.2e-5, 10h ~ 1.2e-4;
// V1 kink points sit 1e-3 (~80h) from their kink on both sides, far from all others. Points with y < 0 lie
// only on the x > 0 side (continuous atan2) or at x < 0 with |y| >> h (no crossing of the jump).
// V2/V3 points sit exactly on each kink (ties: min/max first argument, abs sign(0) = +1, source ifs take
// the <=, >= arm — the same arms f<dual> takes), plus the triple tie x = y = z.
static const aad::verify::spec<3> piecewise_mix_spec{
    "piecewise_mix",
    {{-2.0, 2.0}, {0.2, 2.0}, {-2.0, 2.0}},
    {
        {0.5, 0.501, -1.0}, {0.501, 0.5, -1.0},       // x = y (min, b1), d > r
        {-1.0, 0.8, 0.801}, {-1.0, 0.8, 0.799},       // y = z (max, b2), d > r
        {1.0, 0.5, 1.001}, {1.0, 0.5, 0.999},         // z = x (abs), d < r
        {-1.0, 0.75, 0.251}, {-1.0, 0.75, 0.249},     // d = r (b3): r = 1.25, z - x = 1.25
        {1.5, -0.5, 0.3}, {-1.2, -0.6, 0.4},          // y < 0 away from the atan2 jump
    },
    {
        {0.5, 0.5, -1.0}, {-1.0, 0.8, 0.8}, {1.0, 0.5, 1.0}, {-1.0, 0.75, 0.25}, {0.5, 0.5, 0.5},   // on the kinks
        {0.5, 0.501, -1.0}, {-1.0, 0.75, 0.249}, {1.5, -0.5, 0.3}, {-1.2, -0.6, 0.4},
    },
};

AAD_VERIFY_ADJOINT(piecewise_mix, piecewise_mix_spec)
