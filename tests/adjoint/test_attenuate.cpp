// tests/adjoint/test_attenuate.cpp — V1/V2/V3 for attenuate (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/attenuate.hpp"
#include "src/adjoint/attenuate_adj.hpp"

// attenuate(x, y) = exp(-t) * log(1 + t), t = sqrt(x*x + y): smooth, no branches or kinks.
// Constraint (partials.md): sqrt's partial 1/(2v) is infinite at x*x + y = 0, and log(1 + t) needs
// t > -1 (automatic for t >= 0). The random domain keeps y in [0.5, 3] so x*x + y >= 0.5 everywhere;
// extra points cover x = 0 (d/dx = 0, t = sqrt(y)), a negative x, y at the lower edge with |x| large
// (t dominated by x*x), and y at the lower edge with x small (t closest to 0 within the domain).
static const aad::verify::spec<2> attenuate_spec{
    "attenuate",
    {{-2.0, 2.0}, {0.5, 3.0}},
    {{0.0, 1.0}, {-1.5, 0.8}, {2.0, 0.5}, {0.1, 0.5}},   // V1 extra points (no kinks, so no distance constraint applies)
    {{0.0, 1.0}, {-1.5, 0.8}, {2.0, 0.5}, {0.1, 0.5}},   // V2/V3 extra points
};

AAD_VERIFY_ADJOINT(attenuate, attenuate_spec)
