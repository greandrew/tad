// tests/adjoint/test_ba_weight.cpp — V1/V2/V3 for ba_weight (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/gradbench/ba_weight.hpp"
#include "src/adjoint/ba_weight_adj.hpp"

// Polynomial 1 - w^2: no domain constraints, no branches or kinks. Domain [-2, 2] covers the
// GradBench weights (near 1) and both signs. Extra points: w = 0 (derivative vanishes), w = 1
// (value vanishes) and a negative weight.
static const aad::verify::spec<1> ba_weight_spec{
    "ba_weight",
    {{-2.0, 2.0}},
    {{0.0}, {1.0}, {-1.5}},   // V1 extra points (no kinks, so no distance constraint applies)
    {{0.0}, {1.0}, {-1.5}},   // V2/V3 extra points
};

AAD_VERIFY_ADJOINT(ba_weight, ba_weight_spec)
