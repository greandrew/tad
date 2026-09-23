// tests/adjoint/test_f_example.cpp — V1/V2/V3 for f_example (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/f_example.hpp"
#include "src/adjoint/f_example_adj.hpp"

// f_example(x1, x2) = sin(x1*x2) + x1: smooth everywhere, no constraints, no kinks.
// Random domain [-2, 2]^2; extra points cover x1 = 0 (d/dx2 = 0), x2 = 0 (d/dx1 = 1, d/dx2 = x1),
// x1*x2 = pi/2 (cos t = 0, so d/dx1 = 1 and d/dx2 = 0), and a negative product.
static const aad::verify::spec<2> f_example_spec{
    "f_example",
    {{-2.0, 2.0}, {-2.0, 2.0}},
    {{0.0, 1.3}, {1.7, 0.0}, {1.0, 1.5707963267948966}, {-1.2, 0.8}},   // V1 extra points (no kinks, so no distance constraint applies)
    {{0.0, 1.3}, {1.7, 0.0}, {1.0, 1.5707963267948966}, {-1.2, 0.8}},   // V2/V3 extra points
};

AAD_VERIFY_ADJOINT(f_example, f_example_spec)
