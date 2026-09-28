// tests/adjoint/test_piecewise_mix.cpp — V1/V2/V3 for piecewise_mix (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierB/piecewise_mix.hpp"
#include "src/adjoint/piecewise_mix_adj.hpp"

// Kinks: x == y (min, b1), y == z (max, b2), z == x (abs), d == r (b3: e = d - r or 0); jump of
// atan2 across y = 0 for x < 0; hypot/atan2 partials undefined at x = y = 0 (never used as a point).
// Domain [-2, 2]^3 covers both sides of every kink. V1 step is domain-scaled:
// h = eps^(1/3) * max(|x_i|, 2) ~ 1.2e-5, so 10h ~ 1.2e-4; each V1 kink point sits 1e-3 (~83h) from
// its kink on either side, and >= 0.1 from every other kink. V2/V3 points sit exactly on the kinks
// (first-argument / sign(0) = +1 / b arms taken, matching f<dual>), on the atan2 cut (y = 0, x < 0),
// and at the triple tie x == y == z.
static const aad::verify::spec<3> piecewise_mix_spec{
    "piecewise_mix",
    {{-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}},
    {
        {0.5, 0.501, -1.0}, {0.5, 0.499, -1.0},     // x == y (min, b1)
        {1.0, 0.3, 0.301},  {1.0, 0.3, 0.299},      // y == z (max, b2), e = 0 arm
        {-1.5, 0.3, 0.301}, {-1.5, 0.3, 0.299},     // y == z (max, b2), e = d - r arm
        {0.7, 1.5, 0.701},  {0.7, 1.5, 0.699},      // z == x (abs)
        {0.3, 0.4, 0.801},  {0.3, 0.4, 0.799},      // d == r (b3): r = 0.5, d = |z - x|
        {-1.0, 1e-3, 0.5},  {-1.0, -1e-3, 0.5},     // either side of the atan2 cut, x < 0
    },
    {
        {0.5, 0.5, -1.0},   // x == y
        {1.0, 0.3, 0.3},    // y == z, e = 0 arm
        {-1.5, 0.3, 0.3},   // y == z, e = d - r arm
        {0.7, 1.5, 0.7},    // z == x (abs at 0)
        {0.3, 0.4, 0.8},    // d == r (to rounding)
        {-1.0, 0.0, 0.5},   // on the atan2 cut
        {1.0, 1.0, 1.0},    // x == y == z
        {0.5, 0.501, -1.0}, {0.3, 0.4, 0.799},
    },
};

AAD_VERIFY_ADJOINT(piecewise_mix, piecewise_mix_spec)
