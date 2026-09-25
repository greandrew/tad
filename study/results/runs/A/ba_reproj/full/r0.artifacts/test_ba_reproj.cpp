// tests/adjoint/test_ba_reproj.cpp — V1/V2/V3 for ba_reproj (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/gradbench/ba_reproj.hpp"
#include "src/adjoint/ba_reproj_adj.hpp"

#include <type_traits>

// ba_reproj(cam[11], X[3], w, feat[2], err[2]): 15 differentiated inputs, the R7 data feat[2] and two pure
// output slots. The `_io` drivers take a flat argument list: arguments 0-10 are cam, 11-13 X, 14 w, 15-16
// the err slots (io mask true); the lambdas pack them into C arrays for the call and unpack afterwards.
// The err slots are written once and never read, so their pre-state is ignored (domain [0, 1] is arbitrary)
// and their adjoint on exit is 0 whatever the seed. feat is data, not differentiated (R7), so it is not a
// driver argument (V1 would difference it): it is the fixed observation ba_feat below, passed as plain T.
// Domain: rotation |r_k| <= 0.3 (theta <= 0.52), centre |c_k| <= 0.5, focal 0.5-2, principal point
// |x0_k| <= 0.2, distortion |kappa_k| <= 0.1, point X in [-1,1]^2 x [4,6] so the camera-frame depth
// y2 >= 3.5 cos(0.52) - 1.5 sqrt(2) sin(0.52) > 1.9 stays far from the division's pole; w in [0.5, 1.5].
// Branch theta2 > 0: its only flip is the single point r = 0, where the else arm (first-order rotation)
// is taken. Random points and the V1 hand points keep |r| >= 1e-4 >> 10h (h = 6.06e-6 * 0.3 = 1.8e-6 for
// r); r = 0 exactly (else arm) is a V2/V3 point only, where its perturbations would fall in the then arm.
static constexpr double ba_feat[2] = {0.12, -0.07};

static const aad::verify::io_spec<17> ba_reproj_spec{
    "ba_reproj",
    {false, false, false, false, false, false, false, false, false, false, false,
     false, false, false,
     false,
     true, true},
    {{-0.3, 0.3}, {-0.3, 0.3}, {-0.3, 0.3}, {-0.5, 0.5}, {-0.5, 0.5}, {-0.5, 0.5},
     {0.5, 2.0}, {-0.2, 0.2}, {-0.2, 0.2}, {-0.1, 0.1}, {-0.1, 0.1},
     {-1.0, 1.0}, {-1.0, 1.0}, {4.0, 6.0},
     {0.5, 1.5},
     {0.0, 1.0}, {0.0, 1.0}},
    {   // V1 extra points (cam[0..10], X[0..2], w, err[0..1] ignored)
        {2e-4, -1e-4, 1.5e-4, 0.1, -0.2, 0.3, 1.2, 0.05, -0.03, 0.02, -0.01, 0.4, -0.6, 5.0, 0.9, 0, 0},   // small rotation, then arm near the kink
        {1e-3, 0.0, 0.0, -0.3, 0.2, 0.1, 0.8, -0.1, 0.1, -0.05, 0.03, -0.7, 0.3, 4.5, 1.3, 0, 0},       // one nonzero rotation component
        {0.3, -0.3, 0.3, 0.5, -0.5, -0.5, 2.0, 0.2, -0.2, 0.1, 0.1, 1.0, -1.0, 4.0, 0.5, 0, 0},         // domain corner, largest rotation
        {0.8, 0.5, -0.4, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.05, -0.02, 0.2, -0.1, 5.0, 1.0, 0, 0},         // rotation ~1 rad
    },
    {   // V2/V3 extra points
        {0.0, 0.0, 0.0, 0.1, -0.2, 0.3, 1.2, 0.05, -0.03, 0.02, -0.01, 0.4, -0.6, 5.0, 0.9, 0, 0},      // r = 0: else arm, on the flip
        {2e-4, -1e-4, 1.5e-4, 0.1, -0.2, 0.3, 1.2, 0.05, -0.03, 0.02, -0.01, 0.4, -0.6, 5.0, 0.9, 0, 0},
        {1e-3, 0.0, 0.0, -0.3, 0.2, 0.1, 0.8, -0.1, 0.1, -0.05, 0.03, -0.7, 0.3, 4.5, 1.3, 0, 0},
        {0.3, -0.3, 0.3, 0.5, -0.5, -0.5, 2.0, 0.2, -0.2, 0.1, 0.1, 1.0, -1.0, 4.0, 0.5, 0, 0},
        {0.8, 0.5, -0.4, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.05, -0.02, 0.2, -0.1, 5.0, 1.0, 0, 0},
    },
};

// Forward on double / dual<double>: pack the 17 flat slots into the array parameters, call, unpack err.
static constexpr auto ba_reproj_flat = [](auto& a0, auto&... rest) {
    static_assert(sizeof...(rest) == 16);
    using S = std::remove_reference_t<decltype(a0)>;
    S* p[17] = {&a0, &rest...};
    S cam[11], X[3], err[2];
    for (int i = 0; i < 11; ++i) cam[i] = *p[i];
    for (int i = 0; i < 3; ++i) X[i] = *p[11 + i];
    const S feat[2] = {S(ba_feat[0]), S(ba_feat[1])};
    err[0] = *p[15];
    err[1] = *p[16];
    ba_reproj(cam, X, *p[14], feat, err);
    *p[15] = err[0];
    *p[16] = err[1];
};

// Adjoint: the same packing on ad<double> (struct copies carry .v and .a both ways; test code only).
static constexpr auto ba_reproj_adj_flat = [](aad::ad<double>& a0, auto&... rest) {
    static_assert(sizeof...(rest) == 16);
    static_assert((std::is_same_v<std::remove_reference_t<decltype(rest)>, aad::ad<double>> && ...));
    aad::ad<double>* p[17] = {&a0, &rest...};
    aad::ad<double> cam[11], X[3], err[2];
    for (int i = 0; i < 11; ++i) cam[i] = *p[i];
    for (int i = 0; i < 3; ++i) X[i] = *p[11 + i];
    err[0] = *p[15];
    err[1] = *p[16];
    ba_reproj_adj(cam, X, *p[14], ba_feat, err);
    for (int i = 0; i < 11; ++i) *p[i] = cam[i];
    for (int i = 0; i < 3; ++i) *p[11 + i] = X[i];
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
