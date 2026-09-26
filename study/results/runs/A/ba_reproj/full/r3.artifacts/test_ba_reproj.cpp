// tests/adjoint/test_ba_reproj.cpp — V1/V2/V3 for ba_reproj (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/gradbench/ba_reproj.hpp"
#include "src/adjoint/ba_reproj_adj.hpp"

#include <type_traits>

// ba_reproj(cam[11], X[3], w, feat[2], err[2]): cam, X, w are pure inputs, feat is observation data
// (R7, no adjoint), err is two pure output slots. The `_io` drivers take a flat argument list of
// differentiated slots, so the arrays are flattened: arguments 0-10 are cam, 11-13 X, 14 w, 15-16 the
// err slots (io mask true; their pre-state is ignored and their adjoint on exit is 0 whatever the seed).
// feat is not a differentiated argument, so it is not a driver slot: it is the fixed observation
// (ba_feat0, ba_feat1) below, passed as a constant in both lambdas (its value shifts err by -w*feat
// and so enters the w partial, which V1/V2 check).
// Branch: theta2 = |r|^2 > 0 (Rodrigues) vs theta2 == 0 (first-order form r x p). The else arm is taken
// only at r == (0, 0, 0) exactly, where the function is smooth (the first-order form has the exact
// value and first derivative), so no FD step can straddle a jump; r == 0 and a tiny rotation
// (theta = 1e-8, c rounds to 1) are V2/V3-only points (§9: the branch point is never a V1 point).
// Domain (normalised image coordinates): p = X - c has p2 in [4, 11] and |p0|, |p1| <= 1.5, and |r| <=
// 0.52 rad, so the rotated depth y2 >= |p| cos(58 deg) > 2 and |u| <= 1.6: the division by y2 never
// comes near zero. Focal length and principal point are O(1) so |err| <= ~20 and the FD rounding
// error eps*|err|/h stays below 1e-8 even for the smallest step (kappa2, h ~ 6e-7).
static constexpr double ba_feat0 = 0.1;
static constexpr double ba_feat1 = -0.2;

static const aad::verify::io_spec<17> ba_reproj_spec{
    "ba_reproj",
    {false, false, false, false, false, false, false, false, false, false, false,
     false, false, false,
     false,
     true, true},
    {{-0.3, 0.3}, {-0.3, 0.3}, {-0.3, 0.3},     // r
     {-0.5, 0.5}, {-0.5, 0.5}, {-1.0, 1.0},     // camera centre
     {0.5, 2.0},                                // focal length
     {-0.5, 0.5}, {-0.5, 0.5},                  // principal point
     {-0.3, 0.3}, {-0.1, 0.1},                  // kappa1, kappa2
     {-1.0, 1.0}, {-1.0, 1.0}, {5.0, 10.0},     // X
     {0.5, 1.5},                                // w
     {0.0, 1.0}, {0.0, 1.0}},                   // err slots (pre-state ignored)
    {   // V1 extra points (all on the theta2 > 0 arm; the branch predicate cannot flip under any FD step)
        {1e-3, -2e-3, 5e-4, 0.1, -0.2, 0.3, 1.2, 0.05, -0.05, 0.1, 0.01, 0.4, -0.3, 7.0, 1.1, 0, 0},   // small rotation
        {0.3, -0.3, 0.3, 0.5, 0.5, -1.0, 2.0, 0.5, -0.5, -0.3, 0.1, -1.0, 1.0, 5.0, 1.5, 0, 0},        // largest rotation, corner
        {0.0, 0.0, 0.2, -0.4, 0.3, 0.5, 0.8, -0.1, 0.2, 0.2, -0.05, 0.7, 0.9, 9.0, 0.6, 0, 0},         // rotation about one axis
    },
    {   // V2/V3 extra points
        {0.0, 0.0, 0.0, 0.1, -0.2, 0.3, 1.2, 0.05, -0.05, 0.1, 0.01, 0.4, -0.3, 7.0, 1.1, 0, 0},       // r == 0: else arm
        {0.0, 0.0, 1e-8, 0.1, -0.2, 0.3, 1.2, 0.05, -0.05, 0.1, 0.01, 0.4, -0.3, 7.0, 1.1, 0, 0},      // tiny rotation, b1 arm
        {1e-3, -2e-3, 5e-4, 0.1, -0.2, 0.3, 1.2, 0.05, -0.05, 0.1, 0.01, 0.4, -0.3, 7.0, 1.1, 0, 0},   // small rotation
        {0.3, -0.3, 0.3, 0.5, 0.5, -1.0, 2.0, 0.5, -0.5, -0.3, 0.1, -1.0, 1.0, 5.0, 1.5, 0, 0},        // largest rotation, corner
        {0.0, 0.0, 0.2, -0.4, 0.3, 0.5, 0.8, -0.1, 0.2, 0.2, -0.05, 0.7, 0.9, 9.0, 0.6, 0, 0},         // rotation about one axis
    },
};

// Forward on double / dual<double>: pack the flat slots into the array parameters, call, unpack err.
static constexpr auto ba_reproj_flat = [](auto& c0, auto& c1, auto& c2, auto& c3, auto& c4, auto& c5, auto& c6,
                                          auto& c7, auto& c8, auto& c9, auto& c10, auto& x0, auto& x1, auto& x2,
                                          auto& w, auto& e0, auto& e1) {
    using S = std::remove_reference_t<decltype(w)>;
    const S cam[11] = {c0, c1, c2, c3, c4, c5, c6, c7, c8, c9, c10};
    const S X[3] = {x0, x1, x2};
    const S feat[2] = {S(ba_feat0), S(ba_feat1)};
    S err[2] = {e0, e1};
    ba_reproj(cam, X, w, feat, err);
    e0 = err[0];
    e1 = err[1];
};

// Adjoint: the same packing on ad<double> (struct copies carry .v and .a both ways; test code only).
static constexpr auto ba_reproj_adj_flat = [](auto& c0, auto& c1, auto& c2, auto& c3, auto& c4, auto& c5, auto& c6,
                                              auto& c7, auto& c8, auto& c9, auto& c10, auto& x0, auto& x1, auto& x2,
                                              auto& w, auto& e0, auto& e1) {
    static_assert(std::is_same_v<std::remove_reference_t<decltype(w)>, aad::ad<double>>);
    aad::ad<double> cam[11] = {c0, c1, c2, c3, c4, c5, c6, c7, c8, c9, c10};
    aad::ad<double> X[3] = {x0, x1, x2};
    const double feat[2] = {ba_feat0, ba_feat1};
    aad::ad<double> err[2] = {e0, e1};
    ba_reproj_adj(cam, X, w, feat, err);
    c0 = cam[0]; c1 = cam[1]; c2 = cam[2]; c3 = cam[3]; c4 = cam[4]; c5 = cam[5];
    c6 = cam[6]; c7 = cam[7]; c8 = cam[8]; c9 = cam[9]; c10 = cam[10];
    x0 = X[0]; x1 = X[1]; x2 = X[2];
    e0 = err[0]; e1 = err[1];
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
