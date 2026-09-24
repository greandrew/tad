// tests/adjoint/test_exponential_tail.cpp — V1/V2/V3 for exponential_tail (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/exponential_tail.hpp"
#include "src/adjoint/exponential_tail_adj.hpp"

// Smooth on the whole domain: no branches, no kinks; exp(u) never vanishes. Domain [0, 20] is the
// ring-radius / disc-scale-length ratio, kept well below the exp overflow band. Hand-chosen points
// cover both ends of the domain (u = 0 where the value is 1, u = 20 where value and derivative are
// ~1e-8) and the interior.
static const aad::verify::spec<1> exponential_tail_spec{
    "exponential_tail",
    {{0.0, 20.0}},
    {{0.0}, {1.0}, {5.0}, {20.0}},   // V1 extra points
    {{0.0}, {1.0}, {5.0}, {20.0}},   // V2/V3 extra points
};

AAD_VERIFY_ADJOINT(exponential_tail, exponential_tail_spec)
