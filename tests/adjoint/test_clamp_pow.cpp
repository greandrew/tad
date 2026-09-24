// tests/adjoint/test_clamp_pow.cpp — V1/V2/V3 for clamp_pow (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/clamp_pow.hpp"
#include "src/adjoint/clamp_pow_adj.hpp"

// clamp_pow(x, y) = max(x, y)^1.5 + x^y. Kink at x == y (max, tie -> first argument x; library
// select, no recorded bool). Constraints (partials.md): pow(x, y) with differentiated y needs x > 0
// (d/dy = v * log x); pow(m, 1.5) needs m >= 0, automatic since m = max(x, y) >= x > 0. The random
// domain keeps x in [0.5, 3]; y in [-1, 3] covers both sides of the kink and negative exponents.
// V1 step is domain-scaled: h_i = eps^(1/3) * max(|x_i|, 3) ~ 1.8e-5, so 10h ~ 1.8e-4; the V1 kink
// points sit at |x - y| = 1e-3 (~55h) on both sides of the tie. V2/V3 points sit exactly on it
// (x arm taken, matching f<dual>).
static const aad::verify::spec<2> clamp_pow_spec{
    "clamp_pow",
    {{0.5, 3.0}, {-1.0, 3.0}},
    {{1.5, 1.501}, {1.5, 1.499}, {0.8, 0.801}, {0.8, 0.799}, {2.0, -0.5}},   // V1 extra points, >= 10h from x = y
    {{1.5, 1.5}, {0.8, 0.8}, {1.0, 1.0}, {1.5, 1.501}, {1.5, 1.499}, {2.0, -0.5}},   // V2/V3 extra points, incl. on the kink
};

AAD_VERIFY_ADJOINT(clamp_pow, clamp_pow_spec)
