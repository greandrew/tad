// tests/adjoint/test_ba_weight.cpp — V1/V2/V3 for ba_weight (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/gradbench/ba_weight.hpp"
#include "src/adjoint/ba_weight_adj.hpp"

// ba_weight(w) = 1 - w*w: polynomial, smooth everywhere, no domain constraints, no kinks.
// Random domain [-2, 2] (covers GradBench weights near 1 and both signs). Extra points: w = 0
// (derivative 0), w = 1 and w = -1 (value 0, derivative -2 / +2), a large weight.
static const aad::verify::spec<1> ba_weight_spec{
    "ba_weight",
    {{-2.0, 2.0}},
    {{0.0}, {1.0}, {-1.0}, {1.9}},   // V1 extra points (no kinks)
    {{0.0}, {1.0}, {-1.0}, {1.9}},   // V2/V3 extra points
};

AAD_VERIFY_ADJOINT(ba_weight, ba_weight_spec)
