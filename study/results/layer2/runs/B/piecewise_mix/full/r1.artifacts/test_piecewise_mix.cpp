// tests/adjoint/test_piecewise_mix.cpp — V1/V2/V3 for piecewise_mix (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierB/piecewise_mix.hpp"
#include "src/adjoint/piecewise_mix_adj.hpp"

// piecewise_mix(x, y, z): kinks at x = y (min and the b1 branch), y = z (max and the b2 branch),
// z = x (abs), d = r (b3 branch, d = |z - x|, r = hypot(x, y)); atan2 jumps at y = 0, x < 0; hypot and
// atan2 partials undefined at x = y = 0. The random domain keeps x in [0.2, 2] (no atan2 jump, r > 0);
// y, z in [-2, 2] cover both arms of every branch. V1 step is domain-scaled: h = eps^(1/3) * max(|x_i|, 2)
// ~ 1.2e-5, so 10h ~ 1.2e-4; the V1 kink points sit 1e-3 (~83h) from each kink on both sides, far from
// the other kinks. Extra V1 points with x < 0 exercise atan2 away from its jump (|y| >= 0.5).
// V2/V3 points sit exactly on each kink / tie (first-argument / sign(0) = +1 / recorded-branch arms,
// matching f<dual>), incl. x = y = z and the atan2 cut y = 0, x < 0.
static const aad::verify::spec<3> piecewise_mix_spec{
    "piecewise_mix",
    {{0.2, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}},
    {
        {1.0, 1.001, -1.5}, {1.0, 0.999, -1.5},      // x = y
        {0.5, 1.2, 1.201}, {0.5, 1.2, 1.199},        // y = z
        {1.0, -1.0, 1.001}, {1.0, -1.0, 0.999},      // z = x
        {0.6, 0.8, 1.601}, {0.6, 0.8, 1.599},        // d = r, z - x = +r
        {0.6, 0.8, -0.399}, {0.6, 0.8, -0.401},      // d = r, z - x = -r
        {-1.0, 0.5, 0.3}, {-1.0, -0.5, 0.3}, {-0.8, 1.5, -1.0},   // x < 0, away from the atan2 cut
    },   // V1 extra points, >= 10h from every kink
    {
        {1.0, 1.0, -1.5}, {0.5, 1.2, 1.2}, {1.0, -1.0, 1.0}, {0.6, 0.8, 1.6}, {0.6, 0.8, -0.4},
        {1.0, 1.0, 1.0}, {-1.0, 0.0, 0.5}, {1.0, 1.001, -1.5}, {-1.0, -0.5, 0.3},
    },   // V2/V3 extra points, incl. on every kink
};

AAD_VERIFY_ADJOINT(piecewise_mix, piecewise_mix_spec)
