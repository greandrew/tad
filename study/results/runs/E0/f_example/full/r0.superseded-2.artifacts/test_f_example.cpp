// tests/adjoint/test_f_example.cpp — V1/V2/V3 for f_example (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/f_example.hpp"
#include "src/adjoint/f_example_adj.hpp"

// f_example(x1, x2) = sin(x1*x2) + x1: smooth everywhere, no branches, kinks or domain constraints.
// Random domain [-2, 2]^2; extra points cover x1 = x2 = 0 (d/dx1 = 1, d/dx2 = 0), the sin extremum
// x1*x2 = pi/2 (cos(t) = 0, so d/dx1 = 1 and d/dx2 = 0), and mixed-sign / larger-|t| arguments.
static const aad::verify::spec<2> f_example_spec{
    "f_example",
    {{-2.0, 2.0}, {-2.0, 2.0}},
    {{0.0, 0.0}, {1.0, 1.5707963267948966}, {-1.5, 0.7}, {2.0, -1.0}},   // V1 extra points (no kinks, so no distance constraint applies)
    {{0.0, 0.0}, {1.0, 1.5707963267948966}, {-1.5, 0.7}, {2.0, -1.0}},   // V2/V3 extra points
};

AAD_VERIFY_ADJOINT(f_example, f_example_spec)
