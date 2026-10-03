// tests/adjoint/test_piecewise_mix.cpp — V1/V2/V3 for piecewise_mix (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierB/piecewise_mix.hpp"
#include "src/adjoint/piecewise_mix_adj.hpp"

// piecewise_mix(x, y, z): kinks at x == y (min, branch b1), y == z (max, branch b2), z == x (abs),
// d == r (branch b3); atan2 jumps at y == 0, x < 0; hypot/atan2 partials undefined at x = y = 0.
// Random domain keeps x in [0.5, 2] (away from the origin and the atan2 cut); y, z straddle x so
// every kink has both sides in range. V1 step is domain-scaled: h_i = eps^(1/3) * max(|x_i|, D_i)
// with D = 2, 2, 2.5, so h <= 1.6e-5 and 10h <= 1.6e-4; the V1 kink points sit 1e-3 (>= 60h) from
// the kink on both sides and far from every other kink. One V1 point is on the x < 0 side of the
// atan2 cut (y = 1e-3 > 0). V2/V3 points sit exactly on each kink (first-argument / sign(0) = +1
// arms, matching f<dual>), on the triple tie x = y = z, and on the atan2 cut y = 0, x < 0.
static const aad::verify::spec<3> piecewise_mix_spec{
    "piecewise_mix",
    {{0.5, 2.0}, {-2.0, 2.0}, {-2.5, 2.5}},
    {
        {1.0, 1.001, -1.0}, {1.0, 0.999, -1.0},      // x == y (b1, min)
        {1.5, 0.5, 0.501},  {1.5, 0.5, 0.499},       // y == z (b2, max)
        {1.0, -0.5, 1.001}, {1.0, -0.5, 0.999},      // z == x (abs)
        {0.75, 1.0, -0.501}, {0.75, 1.0, -0.499},    // d == r (b3): r = 1.25
        {-1.0, 1e-3, 0.5},                           // x < 0 just above the atan2 cut
    },
    {
        {1.0, 1.0, -1.0}, {1.5, 0.5, 0.5}, {1.0, -0.5, 1.0}, {0.75, 1.0, -0.5},   // on each kink
        {1.0, 1.0, 1.0},                                                           // triple tie
        {-1.0, 0.0, 0.5},                                                          // on the atan2 cut
        {1.0, 1.001, -1.0}, {0.75, 1.0, -0.501}, {0.75, 1.0, -0.499},              // near kinks
    },
};

AAD_VERIFY_ADJOINT(piecewise_mix, piecewise_mix_spec)
