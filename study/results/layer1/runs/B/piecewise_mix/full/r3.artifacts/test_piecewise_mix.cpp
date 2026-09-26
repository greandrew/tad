// tests/adjoint/test_piecewise_mix.cpp — V1/V2/V3 for piecewise_mix (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierB/piecewise_mix.hpp"
#include "src/adjoint/piecewise_mix_adj.hpp"

// piecewise_mix(x, y, z) = r*lo + th*hi2 + d*lo2 + hi*e, r = hypot(x, y), th = atan2(y, x),
// lo = min(x, y), hi = max(y, z), d = |z - x|, lo2/hi2/e source-level branches. Kinks at x = y,
// y = z, z = x, d = r; atan2 jumps at y = 0, x < 0; hypot/atan2 partials undefined at x = y = 0.
// Random domain: y in [0.25, 2] keeps the atan2 cut and the origin out; x, z in [-2, 2] cover both
// arms of every branch. V1 step: h_i = eps^(1/3) * max(|x_i|, 2) ~ 1.2e-5, 10h ~ 1.2e-4; V1 kink
// points sit 1e-3 (~80h) off each kink on both sides. d = r points use x = 0.75, y = 1 (r = 1.25
// exactly), z = x +- r. Negative-y points (x > 0 and x < 0) are V1 points well away from y = 0.
// V2/V3 points sit exactly on the kinks, on the atan2 cut (y = +0, x < 0) and on the triple tie.
static const aad::verify::spec<3> piecewise_mix_spec{
    "piecewise_mix",
    {{-2.0, 2.0}, {0.25, 2.0}, {-2.0, 2.0}},
    {
        {0.8, 0.801, -1.0}, {0.8, 0.799, -1.0},     // x = y (b1, min) both sides
        {1.0, 0.5, 0.501},  {1.0, 0.5, 0.499},      // y = z (b2, max) both sides
        {0.7, 1.5, 0.701},  {0.7, 1.5, 0.699},      // z = x (abs) both sides
        {0.75, 1.0, 2.001}, {0.75, 1.0, 1.999},     // d = r (b3), z = x + r, both sides
        {0.75, 1.0, -0.501}, {0.75, 1.0, -0.499},   // d = r (b3), z = x - r, both sides
        {-1.0, -0.5, 0.3},  {-1.5, 1.0, -0.2},      // atan2 with x < 0, y of either sign
        {1.2, -0.7, 0.4},   {1.5, 0.3, -1.2},       // y < 0, x > 0; else arm of b1 with e > 0
    },
    {
        {0.8, 0.8, -1.0}, {1.0, 0.5, 0.5}, {0.7, 1.5, 0.7},   // on x = y, y = z, z = x
        {0.75, 1.0, 2.0}, {0.75, 1.0, -0.5},                  // on d = r
        {1.0, 1.0, 1.0},                                      // triple tie, d = 0
        {-1.0, 0.0, 0.5},                                     // on the atan2 cut (y = +0)
        {-1.0, -0.5, 0.3}, {1.2, -0.7, 0.4}, {1.5, 0.3, -1.2},
    },
};

AAD_VERIFY_ADJOINT(piecewise_mix, piecewise_mix_spec)
