// tests/adjoint/test_piecewise_mix.cpp — V1/V2/V3 for piecewise_mix (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierB/piecewise_mix.hpp"
#include "src/adjoint/piecewise_mix_adj.hpp"

// Kinks: x == y (min, b1), y == z (max, b2), z == x (abs, sign(0) = +1), d == r (b3). atan2 jumps at
// y = 0, x < 0 and hypot/atan2 partials are undefined at x = y = 0: the domain keeps y in [0.25, 2],
// so neither is reached; x and z span [-2, 2] so every branch takes both arms and atan2 sees both
// half-planes. V1 step is domain-scaled: h_i = eps^(1/3) * max(|x_i|, 2) ~ 1.2e-5, so 10h ~ 1.2e-4;
// V1 kink points sit 1e-3 (~83h) from each kink on both sides. V2/V3 points sit exactly on each kink
// (ties take the first argument / the >=, <= arm, matching f<dual>), incl. a triple tie x = y = z and
// d == r exactly (hypot(0.75, 1) = 1.25, |z - x| = 1.25 for z = -0.5 and z = 2).
static const aad::verify::spec<3> piecewise_mix_spec{
    "piecewise_mix",
    {{-2.0, 2.0}, {0.25, 2.0}, {-2.0, 2.0}},
    {
        {0.7, 0.701, -1.0}, {0.701, 0.7, -1.0},      // x vs y (b1, min)
        {-1.0, 1.2, 1.201}, {-1.0, 1.2, 1.199},      // y vs z (b2, max)
        {0.5, 1.5, 0.501}, {0.5, 1.5, 0.499},        // z vs x (abs)
        {0.75, 1.0, -0.501}, {0.75, 1.0, -0.499},    // d vs r (b3)
        {0.75, 1.0, 2.001}, {0.75, 1.0, 1.999},      // d vs r (b3), z > x side
        {-1.5, 0.3, 0.5},                            // x < 0 half-plane of atan2
    },   // V1 extra points, >= 10h from every kink
    {
        {0.7, 0.7, -1.0},                            // x == y
        {-1.0, 1.2, 1.2},                            // y == z
        {0.5, 1.5, 0.5},                             // z == x (abs at 0)
        {0.75, 1.0, -0.5}, {0.75, 1.0, 2.0},         // d == r
        {1.0, 1.0, 1.0},                             // x == y == z
        {0.7, 0.701, -1.0}, {-1.5, 0.3, 0.5},
    },   // V2/V3 extra points, incl. on every kink
};

AAD_VERIFY_ADJOINT(piecewise_mix, piecewise_mix_spec)
