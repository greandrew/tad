// tests/adjoint/test_ba_weight.cpp — V1/V2/V3 for ba_weight (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/gradbench/ba_weight.hpp"
#include "src/adjoint/ba_weight_adj.hpp"

// Polynomial 1 - w^2: smooth everywhere, no branches, no kinks, no domain restriction. Domain
// [-2, 2] brackets the GradBench observation weights (nominally 1). Hand-chosen points: w = 0
// (stationary point, derivative 0), w = 1 (nominal weight, value 0), w = -1 (sign symmetry) and
// both ends of the domain.
static const aad::verify::spec<1> ba_weight_spec{
    "ba_weight",
    {{-2.0, 2.0}},
    {{0.0}, {1.0}, {-1.0}, {2.0}, {-2.0}},   // V1 extra points
    {{0.0}, {1.0}, {-1.0}, {2.0}, {-2.0}},   // V2/V3 extra points
};

AAD_VERIFY_ADJOINT(ba_weight, ba_weight_spec)
