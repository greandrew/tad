// tests/adjoint/test_piecewise_mix.cpp — V1/V2/V3 for piecewise_mix (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierB/piecewise_mix.hpp"
#include "src/adjoint/piecewise_mix_adj.hpp"

// piecewise_mix(x, y, z) = r*lo + th*hi2 + d*lo2 + hi*e, r = hypot(x, y), th = atan2(y, x),
// lo = min(x, y), hi = max(y, z), d = |z - x|; branches lo2 (x <= y), hi2 (y >= z), e (d >= r).
// Kinks at x == y, y == z, z == x, d == r; atan2 jumps at y == 0, x < 0; hypot/atan2 partials are
// undefined at x == y == 0. The random domain keeps x in [0.5, 3] (no origin, no atan2 jump);
// y, z in [-1, 3] exercise both arms of every select/branch. V1 step is domain-scaled:
// h_i = eps^(1/3) * max(|x_i|, 3) ~ 1.8e-5, so 10h ~ 1.8e-4; the V1 kink points sit 1e-3 (~55h)
// on both sides of each kink, and every other predicate at those points is O(0.1) from its
// threshold. Points with x < 0 (y away from 0) cover the other atan2 quadrants. V2/V3 points sit
// exactly on each kink (first-argument / "then" arm taken, matching f<dual>), including the triple
// tie x == y == z, the exact d == r point (3, 4, 8) and the atan2 cut (y == 0, x < 0).
static const aad::verify::spec<3> piecewise_mix_spec{
    "piecewise_mix",
    {{0.5, 3.0}, {-1.0, 3.0}, {-1.0, 3.0}},
    {
        {1.0, 1.001, 2.0}, {1.0, 0.999, 2.0},     // x vs y (min, b1)
        {1.0, 2.0, 2.001}, {1.0, 2.0, 1.999},     // y vs z (max, b2)
        {1.0, 2.0, 1.001}, {1.0, 2.0, 0.999},     // z vs x (abs)
        {0.6, 0.8, 1.601}, {0.6, 0.8, 1.599},     // d vs r (b3), z > x side, r = 1
        {0.6, 0.8, -0.401}, {0.6, 0.8, -0.399},   // d vs r (b3), z < x side
        {-1.5, 0.7, 0.3}, {-1.5, -0.7, 0.3}, {-0.8, 1.2, -1.5},   // x < 0: other atan2 quadrants
    },   // V1 extra points, >= 10h from every kink
    {
        {1.0, 1.0, 2.0}, {1.0, 2.0, 2.0}, {1.0, 2.0, 1.0}, {1.0, 1.0, 1.0},   // on x == y, y == z, z == x, all three
        {3.0, 4.0, 8.0}, {3.0, 4.0, -2.0},                                   // exactly d == r (r = 5)
        {-1.0, 0.0, 0.5},                                                    // atan2 cut, y == 0, x < 0
        {1.0, 1.001, 2.0}, {1.0, 0.999, 2.0}, {0.6, 0.8, 1.601}, {-1.5, -0.7, 0.3},
    },   // V2/V3 extra points, incl. on the kinks
};

AAD_VERIFY_ADJOINT(piecewise_mix, piecewise_mix_spec)
