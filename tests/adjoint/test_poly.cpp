// tests/adjoint/test_poly.cpp — V1/V2/V3 for poly (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/poly.hpp"
#include "src/adjoint/poly_adj.hpp"

// Polynomial: no domain constraints, no branches or kinks. Extra points exercise the origin
// (all partials vanish except d/dx = 2) and a mixed-sign point.
static const aad::verify::spec<2> poly_spec{
    "poly",
    {{-2.0, 2.0}, {-2.0, 2.0}},
    {{0.0, 0.0}, {1.0, -1.0}},   // V1 extra points (no kinks, so no distance constraint applies)
    {{0.0, 0.0}, {1.0, -1.0}},   // V2/V3 extra points
};

AAD_VERIFY_ADJOINT(poly, poly_spec)
