// tests/adjoint/test_piecewise_mix.cpp — V1/V2/V3 for piecewise_mix (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierB/piecewise_mix.hpp"
#include "src/adjoint/piecewise_mix_adj.hpp"

// piecewise_mix(x, y, z): kinks at x == y (min, b1), y == z (max, b2), z == x (abs), d == r (b3);
// atan2 jumps at y == 0, x < 0; hypot/atan2 partials undefined at x = y = 0. The random domain keeps
// y in [0.2, 2] (away from both), x, z in [-2, 2] so every branch arm is reachable. V1 step is
// domain-scaled: h = eps^(1/3) * max(|x_i|, 2) ~ 1.2e-5, so 10h ~ 1.2e-4; V1 kink points sit 1e-3
// (~83h) from one kink each and far from the others, on both sides. V2/V3 points sit exactly on the
// kinks (ties take the first argument, abs takes sign(0) = +1, matching f<dual>), including the triple
// tie x == y == z and the atan2 cut y == 0, x < 0 (partial finite there).
static const aad::verify::spec<3> piecewise_mix_spec{
    "piecewise_mix",
    {{-2.0, 2.0}, {0.2, 2.0}, {-2.0, 2.0}},
    {
        {0.5, 0.501, -1.0}, {0.5, 0.499, -1.0},     // x == y (b1, min)
        {-1.0, 1.0, 1.001}, {-1.0, 1.0, 0.999},     // y == z (b2, max)
        {1.0, 0.5, 1.001},  {1.0, 0.5, 0.999},      // z == x (abs)
        {0.6, 0.8, 1.601},  {0.6, 0.8, 1.599},      // d == r with z > x (b3), r = 1
        {0.6, 0.8, -0.399}, {0.6, 0.8, -0.401},     // d == r with z < x (b3), r = 1
        {-1.5, 0.3, 0.5},                           // x < 0, near (not on) the atan2 cut
    },   // V1 extra points, >= 10h from every kink
    {
        {0.5, 0.5, -1.0},  {-1.0, 1.0, 1.0}, {1.0, 0.5, 1.0},
        {0.6, 0.8, 1.6},   {0.6, 0.8, -0.4}, {1.0, 1.0, 1.0},
        {-1.0, 0.0, 0.5},  {0.5, 0.501, -1.0}, {0.5, 0.499, -1.0},
    },   // V2/V3 extra points, incl. exactly on the kinks
};

AAD_VERIFY_ADJOINT(piecewise_mix, piecewise_mix_spec)
