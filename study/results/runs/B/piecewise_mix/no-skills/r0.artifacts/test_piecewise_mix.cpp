// tests/adjoint/test_piecewise_mix.cpp — V1/V2/V3 for piecewise_mix (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierB/piecewise_mix.hpp"
#include "src/adjoint/piecewise_mix_adj.hpp"

// piecewise_mix(x, y, z) = r*lo + th*hi2 + d*lo2 + hi*e, r = hypot(x, y), th = atan2(y, x), lo = min(x, y),
// hi = max(y, z), d = |z - x|; lo2, hi2, e are source-level branches (recorded bools). Kinks at x = y,
// y = z, z = x, d = r; atan2 jumps at y = 0, x < 0; hypot/atan2 partials undefined at x = y = 0.
// Random domain keeps y in [0.25, 2] (away from the origin and the atan2 cut), x and z in [-2, 2].
// V1 step h_i = eps^(1/3) * max(|x_i|, 2) ~ 1.2e-5, so 10h ~ 1.2e-4; V1 kink points sit 1e-3 (~80h) from
// each kink on both sides. V2/V3 points sit exactly on each tie (first argument / sign(0) = +1 / d >= r
// arm, matching f<dual>): x = y, y = z, z = x, and d = r at (0.75, 1, 2) where hypot = 1.25 = |2 - 0.75|
// exactly; plus both sides of the atan2 cut and a negative-y point.
static const aad::verify::spec<3> piecewise_mix_spec{
    "piecewise_mix",
    {{-2.0, 2.0}, {0.25, 2.0}, {-2.0, 2.0}},
    {{1.0, 1.001, 0.5}, {1.0, 0.999, 0.5},          // x = y
     {0.5, 1.0, 1.001}, {0.5, 1.0, 0.999},          // y = z
     {1.0, 0.5, 1.001}, {1.0, 0.5, 0.999},          // z = x
     {0.75, 1.0, 2.001}, {0.75, 1.0, 1.999},        // d = r
     {-1.0, 0.001, 0.5}, {-1.0, -0.001, 0.5},       // both sides of the atan2 cut
     {1.5, -0.7, -1.2}},                            // negative y, x > 0
    {{1.0, 1.0, 0.5}, {0.5, 1.0, 1.0}, {1.0, 0.5, 1.0}, {0.75, 1.0, 2.0}, {1.0, 1.0, 1.0},
     {-1.0, 0.0, 0.5}, {-1.0, 0.001, 0.5}, {-1.0, -0.001, 0.5}, {1.5, -0.7, -1.2}},
};

AAD_VERIFY_ADJOINT(piecewise_mix, piecewise_mix_spec)
