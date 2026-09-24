// tests/adjoint/test_rational.cpp — V1/V2/V3 for rational (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/rational.hpp"
#include "src/adjoint/rational_adj.hpp"

// Branch at x == 0 (x > 0 takes the first arm). Denominators x + 2 (only when x > 0) and 1 + y*y
// never vanish on [-2, 2]^2. V1 step is domain-scaled: h = eps^(1/3) * max(|x|, 2) ~ 1.2e-5, so
// 10h ~ 1.2e-4; the V1 points at |x| = 1e-3 on both sides of the branch are ~ 83h from it.
// V2/V3 points sit exactly on it (else arm taken, matching f<dual>).
static const aad::verify::spec<2> rational_spec{
    "rational",
    {{-2.0, 2.0}, {-2.0, 2.0}},
    {{1e-3, 0.5}, {-1e-3, 0.5}, {1e-3, -1.0}, {-1e-3, -1.0}},   // V1 extra points, >= 10h from x = 0
    {{0.0, 0.5}, {0.0, -1.0}, {1e-3, 0.5}, {-1e-3, 0.5}},        // V2/V3 extra points, incl. on the branch
};

AAD_VERIFY_ADJOINT(rational, rational_spec)
