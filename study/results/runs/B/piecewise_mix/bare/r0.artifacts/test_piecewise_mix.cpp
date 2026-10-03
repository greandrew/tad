// tests/adjoint/test_piecewise_mix.cpp — V1/V2/V3 for piecewise_mix (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierB/piecewise_mix.hpp"
#include "src/adjoint/piecewise_mix_adj.hpp"

// piecewise_mix(x, y, z) = r lo + th hi2 + d lo2 + hi e, r = hypot(x, y), th = atan2(y, x), lo = min(x, y),
// hi = max(y, z), d = |z - x|, lo2/hi2 the branch forms of lo/hi, e = d - r if d >= r else 0.
// Kinks at x = y, y = z, z = x (d = 0), d = r; a jump at y = 0, x < 0 (atan2); hypot/atan2 partials are
// undefined at x = y = 0, which no point approaches (random draws in [-2, 2]^3 land there with negligible
// probability). V1 step: h = eps^(1/3) * max(|x_i|, 2) ~ 1.2e-5, 10h ~ 1.2e-4; the V1 kink points sit 1e-3
// (~80h) on each side of every kink, and on each side of the atan2 jump. x = 0.75, y = 1 gives r = 1.25
// exactly, so z = 2 and z = -0.5 put d = r exactly. V2/V3 points sit exactly on every kink (ties take the
// first argument, sign(0) = +1, d >= r takes the d - r arm), on the atan2 cut (y = +-0, x < 0) and on the
// triple tie x = y = z.
static const aad::verify::spec<3> piecewise_mix_spec{
    "piecewise_mix",
    {{-2.0, 2.0}, {-2.0, 2.0}, {-2.0, 2.0}},
    {   // V1 extra points, >= 10h from every kink and the atan2 jump
        {0.7, 0.701, -0.5}, {0.7, 0.699, -0.5},     // x = y -+ 1e-3
        {0.5, 1.2, 1.199}, {0.5, 1.2, 1.201},       // y = z +- 1e-3
        {1.0, 0.4, 1.001}, {1.0, 0.4, 0.999},       // z = x +- 1e-3 (d = 1e-3)
        {0.75, 1.0, 2.001}, {0.75, 1.0, 1.999},     // d = r +- 1e-3 (z > x)
        {0.75, 1.0, -0.501}, {0.75, 1.0, -0.499},   // d = r +- 1e-3 (z < x)
        {-1.0, 1e-3, 0.5}, {-1.0, -1e-3, 0.5},      // either side of the atan2 cut
        {0.3, 0.2, -1.5},                           // d >> r: e arm, x > y
    },
    {   // V2/V3 extra points, exactly on the kinks
        {0.7, 0.7, -0.5},                           // x = y
        {0.5, 1.2, 1.2},                            // y = z
        {1.0, 0.4, 1.0},                            // z = x, d = 0
        {0.75, 1.0, 2.0}, {0.75, 1.0, -0.5},        // d = r exactly (r = 1.25)
        {-1.0, 0.0, 0.5}, {-1.0, -0.0, 0.5},        // on the atan2 cut
        {1.0, 1.0, 1.0}, {-1.5, -1.5, -1.5},        // x = y = z
        {0.75, 1.0, 1.999},                         // near the d = r kink
    },
};

AAD_VERIFY_ADJOINT(piecewise_mix, piecewise_mix_spec)
