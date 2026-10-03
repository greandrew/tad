// tests/adjoint/test_lambert_w_host.cpp — V1/V2/V3 for lambert_w_host (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/lambert_w_host.hpp"
#include "src/adjoint/lambert_w_host_adj.hpp"

// lambert_w_host(y): Newton iteration from log1p(y), exit when |dw| < 1e-13, no cap (host-only
// loop, R5; no V4). The only discontinuity is the recorded count n: a change of n between y and
// y +- h drops or adds a step whose |dw| < 1e-13, far below V1's resolution (§9), so it is not a
// kink. Domain y in [0, 20] as documented by the forward function.
// Hand-chosen points: y = 0 (w = 0, dw = 0 exactly: exit after one step), y = 1e-3 (near zero),
// y = e (W = 1), y = 20 (top of the domain).
namespace {

const aad::verify::spec<1> spec{
    "lambert_w_host",
    {{0.0, 20.0}},
    {{0.0}, {1e-3}, {2.718281828459045}, {20.0}},   // V1 extra points
    {{0.0}, {1e-3}, {2.718281828459045}, {20.0}},   // V2/V3 extra points
};

}  // namespace

AAD_VERIFY_ADJOINT(lambert_w_host, spec)
