// tests/adjoint/test_lambert_w.cpp — V1/V2/V3 for lambert_w (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/lambert_w.hpp"
#include "src/adjoint/lambert_w_adj.hpp"

// lambert_w<NMAX>(y): Newton iteration from log1p(y), exit when |dw| < 1e-13 or after NMAX steps
// (bounded loop, R5). NMAX is a template parameter, so AAD_VERIFY_ADJOINT (which calls NAME(x...))
// cannot deduce it; the drivers are called with wrapper lambdas that fix NMAX instead.
// The only discontinuity is the recorded count n. At NMAX = 32 the exit always fires; a change of n
// between y and y +- h drops or adds a step whose |dw| < 1e-13, far below V1's resolution (§9), so
// it is not a kink. Domain y in [0, 20] as documented by the forward function.
// Hand-chosen points: y = 0 (w = 0, dw = 0 exactly: exit after one step), y = 1e-3 (near zero),
// y = e (W = 1), y = 20 (top of the domain).
// Cap case NMAX = 2: on y in [0.5, 20] two Newton steps from log1p(y) never reach 1e-13, so n = NMAX
// at every point and at y +- h (the exit test never fires) — this exercises the n = NMAX path.
namespace {

template <int NMAX>
auto forward_n() {
    return [](auto... x) { return lambert_w<NMAX>(x...); };
}
template <int NMAX>
auto adjoint_n() {
    return [](auto&... a) { lambert_w_adj<NMAX>(a...); };
}

const aad::verify::spec<1> spec32{
    "lambert_w NMAX=32",
    {{0.0, 20.0}},
    {{0.0}, {1e-3}, {2.718281828459045}, {20.0}},   // V1 extra points
    {{0.0}, {1e-3}, {2.718281828459045}, {20.0}},   // V2/V3 extra points
};

const aad::verify::spec<1> spec2{
    "lambert_w NMAX=2",
    {{0.5, 20.0}},
    {{0.5}, {2.718281828459045}, {20.0}},   // V1 extra points
    {{0.5}, {2.718281828459045}, {20.0}},   // V2/V3 extra points
};

}  // namespace

TEST_CASE("V1 finite difference: lambert_w") {
    ::aad::verify::v1(spec32, forward_n<32>(), adjoint_n<32>());
    ::aad::verify::v1(spec2, forward_n<2>(), adjoint_n<2>());
}
TEST_CASE("V2 dot-product: lambert_w") {
    ::aad::verify::v2(spec32, forward_n<32>(), adjoint_n<32>());
    ::aad::verify::v2(spec2, forward_n<2>(), adjoint_n<2>());
}
TEST_CASE("V3 contract: lambert_w") {
    ::aad::verify::v3(spec32, forward_n<32>(), adjoint_n<32>());
    ::aad::verify::v3(spec2, forward_n<2>(), adjoint_n<2>());
}
