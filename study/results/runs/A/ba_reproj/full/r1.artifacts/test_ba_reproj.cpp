// tests/adjoint/test_ba_reproj.cpp — V1/V2/V3 for ba_reproj (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/gradbench/ba_reproj.hpp"
#include "src/adjoint/ba_reproj_adj.hpp"

#include <type_traits>

// ba_reproj(cam[11], X[3], w, feat[2], err[2]): the `_io` drivers take a flat argument list, so the
// arrays are flattened: arguments 0-10 are cam, 11-13 X, 14 w (pure inputs), 15-16 the err output
// slots (io mask true); the lambdas pack them into C arrays for the call and unpack afterwards.
// The err slots are written once and never read: their pre-state is ignored (domain [0, 1] is
// arbitrary) and their adjoint on exit is 0 whatever the seed.
// feat is R7 data (no adjoint), so it is not a slot of the flat list (V1 would difference it): the
// lambdas pass the fixed observation feat = (0.3, -0.2) to both f and f_adj.
// Domain: rotation r = cam[0..2] in [-0.3, 0.3] (theta <= 0.52), centre cam[3..5] in [-0.5, 0.5],
// focal cam[6] in [0.5, 2], principal point cam[7..8] in [-0.5, 0.5], distortion cam[9..10] in
// [-0.1, 0.1], X[0..1] in [-1, 1], X[2] in [5, 10], w in [0.5, 1.5]. The point stays in front of the
// camera: y2 >= 4.5 cos(0.52) - 2.1 sin(0.52) > 2.8, so the divisions by y2 are safe.
// Branch b1 = (|r|^2 > 0): the else arm is taken only at r == 0 exactly. The random points are far
// from it. V1 step on r is h = eps^(1/3) * 0.3 ~ 1.8e-6, so 10h ~ 1.8e-5; the small-rotation V1 points
// (|r| ~ 1e-3, ~ 550h) sit on the b1 arm; r == 0 (else arm, the first-order form) is in V2/V3 only.
static const aad::verify::io_spec<17> ba_reproj_spec{
    "ba_reproj",
    {false, false, false, false, false, false, false, false, false, false, false,
     false, false, false,
     false,
     true, true},
    {{-0.3, 0.3}, {-0.3, 0.3}, {-0.3, 0.3}, {-0.5, 0.5}, {-0.5, 0.5}, {-0.5, 0.5},
     {0.5, 2.0}, {-0.5, 0.5}, {-0.5, 0.5}, {-0.1, 0.1}, {-0.1, 0.1},
     {-1.0, 1.0}, {-1.0, 1.0}, {5.0, 10.0},
     {0.5, 1.5},
     {0.0, 1.0}, {0.0, 1.0}},
    {   // V1 extra points (b1 arm, >= 10h from r == 0)
        {1e-3, 0.0, 0.0, 0.1, -0.2, 0.3, 1.2, 0.1, -0.1, 0.05, -0.02, 0.4, -0.6, 7.0, 1.0, 0, 0},     // small rotation, one axis
        {1e-3, -2e-3, 5e-4, -0.3, 0.2, 0.1, 0.8, -0.2, 0.3, -0.08, 0.06, -0.7, 0.9, 5.5, 0.7, 0, 0},  // small rotation, general axis
        {0.3, -0.3, 0.3, 0.5, -0.5, 0.5, 2.0, 0.5, -0.5, 0.1, 0.1, 1.0, -1.0, 5.0, 1.5, 0, 0},         // domain corner, largest rotation
    },
    {   // V2/V3 extra points
        {0.0, 0.0, 0.0, 0.1, -0.2, 0.3, 1.2, 0.1, -0.1, 0.05, -0.02, 0.4, -0.6, 7.0, 1.0, 0, 0},      // r == 0: else arm
        {0.0, 0.0, 0.0, -0.3, 0.2, 0.1, 0.8, -0.2, 0.3, -0.08, 0.06, -0.7, 0.9, 5.5, 0.7, 0, 0},      // r == 0: else arm
        {1e-3, 0.0, 0.0, 0.1, -0.2, 0.3, 1.2, 0.1, -0.1, 0.05, -0.02, 0.4, -0.6, 7.0, 1.0, 0, 0},
        {1e-3, -2e-3, 5e-4, -0.3, 0.2, 0.1, 0.8, -0.2, 0.3, -0.08, 0.06, -0.7, 0.9, 5.5, 0.7, 0, 0},
        {0.3, -0.3, 0.3, 0.5, -0.5, 0.5, 2.0, 0.5, -0.5, 0.1, 0.1, 1.0, -1.0, 5.0, 1.5, 0, 0},
    },
};

// Forward on double / dual<double>: pack the flat slots into the array parameters, call, unpack err.
static constexpr auto ba_reproj_flat = [](auto&... a) {
    static_assert(sizeof...(a) == 17);
    using S = std::common_type_t<std::remove_reference_t<decltype(a)>...>;
    S* p[] = {&a...};
    const S cam[11] = {*p[0], *p[1], *p[2], *p[3], *p[4], *p[5], *p[6], *p[7], *p[8], *p[9], *p[10]};
    const S X[3] = {*p[11], *p[12], *p[13]};
    const S feat[2] = {S(0.3), S(-0.2)};
    S err[2] = {*p[15], *p[16]};
    ba_reproj(cam, X, *p[14], feat, err);
    *p[15] = err[0];
    *p[16] = err[1];
};

// Adjoint: the same packing on ad<double> (struct copies carry .v and .a both ways; test code only).
static constexpr auto ba_reproj_adj_flat = [](auto&... a) {
    static_assert(sizeof...(a) == 17);
    static_assert((std::is_same_v<std::remove_reference_t<decltype(a)>, aad::ad<double>> && ...));
    aad::ad<double>* p[] = {&a...};
    aad::ad<double> cam[11];
    for (int i = 0; i < 11; ++i) cam[i] = *p[i];
    aad::ad<double> X[3] = {*p[11], *p[12], *p[13]};
    const double feat[2] = {0.3, -0.2};
    aad::ad<double> err[2] = {*p[15], *p[16]};
    ba_reproj_adj(cam, X, *p[14], feat, err);
    for (int i = 0; i < 11; ++i) *p[i] = cam[i];
    *p[11] = X[0];
    *p[12] = X[1];
    *p[13] = X[2];
    *p[15] = err[0];
    *p[16] = err[1];
};

TEST_CASE("V1 finite difference: ba_reproj") {
    ::aad::verify::v1_io(ba_reproj_spec, ba_reproj_flat, ba_reproj_adj_flat);
}
TEST_CASE("V2 dot-product: ba_reproj") {
    ::aad::verify::v2_io(ba_reproj_spec, ba_reproj_flat, ba_reproj_adj_flat);
}
TEST_CASE("V3 contract: ba_reproj") {
    ::aad::verify::v3_io(ba_reproj_spec, ba_reproj_flat, ba_reproj_adj_flat);
}
