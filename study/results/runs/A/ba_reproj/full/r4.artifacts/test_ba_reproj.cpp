// tests/adjoint/test_ba_reproj.cpp — V1/V2/V3 for ba_reproj (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/gradbench/ba_reproj.hpp"
#include "src/adjoint/ba_reproj_adj.hpp"

#include <type_traits>

// ba_reproj(cam[11], X[3], w, feat[2], err[2]): cam, X, w differentiated inputs, feat R7 data, err two pure
// output slots. The `_io` drivers take a flat argument list: arguments 0-10 are cam, 11-13 X, 14 w, 15-16 the
// output slots (io mask true); the lambdas pack them into C arrays for the call and unpack err afterwards.
// feat is not differentiated (its adjoint is never accumulated), so it is not a driver argument: it is the
// fixed observation ba_feat below, identical in the forward and adjoint lambdas. The output slots are
// written once and never read, so their pre-state is ignored (domain [0, 1] arbitrary) and their adjoint on
// exit is 0 whatever the seed.
// Domain: rotation r = cam[0..2] in [-0.3, 0.3]^3 (|r| <= 0.52 rad); centre cam[3..5] in [-0.5, 0.5]^3;
// focal cam[6] in [100, 500]; principal point cam[7..8] in [-50, 50]; distortion cam[9] in [-0.1, 0.1],
// cam[10] in [-0.01, 0.01]; point X[0..1] in [-1, 1], X[2] in [4, 8]; weight w in [0.5, 1.5]. Then
// p = X - c has p2 in [3.5, 8.5] and |p0|, |p1| <= 1.5, so p is within 0.55 rad of the optical axis and the
// rotated y within 1.07 rad: y2 >= 3.5 cos(1.07) > 1.6, the division by y2 is safe and |u| < 2.
// Branch: theta2 = |r|^2 > 0 (Rodrigues) else the first-order rotation y + r x y; it flips only at r = 0
// exactly. The random points have |r| far from 0 (V1 step on r: h = eps^(1/3) * 0.3 ~ 1.8e-6).
// Hand-chosen points (cam[0..10], X[0..2], w, then 2 ignored slots):
//   small rotation   : r = (1e-3, -2e-3, 1.5e-3), each component ~ 55h (10h ~ 1.8e-5) and |r| ~ 150h from r = 0;
//                      Rodrigues arm with theta ~ 2.7e-3. V1 ok.
//   single axis      : r = (0, 0, 1e-3), two exact zeros but theta2 >= 1e-6 under any FD step. V1 ok.
//   domain corner    : r = (0.3, -0.3, 0.3), c = (0.5, -0.5, -0.5), X = (-1, 1, 4) (largest off-axis
//                      angle), f = 500, strong distortion (kappa = (-0.1, 0.01)). V1 ok.
//   r = 0 exactly    : the else arm (first-order rotation), two different point/camera settings. On the flip,
//                      V2/V3 only.
static constexpr double ba_feat[2] = {12.5, -7.25};

static const aad::verify::io_spec<17> ba_reproj_spec{
    "ba_reproj",
    {false, false, false, false, false, false, false, false, false, false, false,
     false, false, false,
     false,
     true, true},
    {{-0.3, 0.3}, {-0.3, 0.3}, {-0.3, 0.3}, {-0.5, 0.5}, {-0.5, 0.5}, {-0.5, 0.5},
     {100.0, 500.0}, {-50.0, 50.0}, {-50.0, 50.0}, {-0.1, 0.1}, {-0.01, 0.01},
     {-1.0, 1.0}, {-1.0, 1.0}, {4.0, 8.0},
     {0.5, 1.5},
     {0.0, 1.0}, {0.0, 1.0}},
    {   // V1 extra points, every predicate >= 10h from its threshold
        {1e-3, -2e-3, 1.5e-3, 0.1, -0.2, 0.3, 300.0, 10.0, -20.0, 0.05, -0.005, 0.4, -0.6, 5.0, 1.2, 0, 0},   // small rotation
        {0.0, 0.0, 1e-3, -0.3, 0.2, 0.1, 250.0, -5.0, 15.0, -0.08, 0.008, -0.7, 0.3, 6.0, 0.8, 0, 0},       // single axis
        {0.3, -0.3, 0.3, 0.5, -0.5, -0.5, 500.0, 50.0, -50.0, -0.1, 0.01, -1.0, 1.0, 4.0, 1.5, 0, 0},       // domain corner
    },
    {   // V2/V3 extra points, incl. on the branch flip
        {0.0, 0.0, 0.0, 0.1, -0.2, 0.3, 300.0, 10.0, -20.0, 0.05, -0.005, 0.4, -0.6, 5.0, 1.2, 0, 0},       // r = 0
        {0.0, 0.0, 0.0, -0.5, 0.5, 0.5, 500.0, -50.0, 50.0, -0.1, 0.01, 1.0, -1.0, 4.0, 0.5, 0, 0},         // r = 0, corner
        {1e-3, -2e-3, 1.5e-3, 0.1, -0.2, 0.3, 300.0, 10.0, -20.0, 0.05, -0.005, 0.4, -0.6, 5.0, 1.2, 0, 0},   // small rotation
        {0.0, 0.0, 1e-3, -0.3, 0.2, 0.1, 250.0, -5.0, 15.0, -0.08, 0.008, -0.7, 0.3, 6.0, 0.8, 0, 0},       // single axis
        {0.3, -0.3, 0.3, 0.5, -0.5, -0.5, 500.0, 50.0, -50.0, -0.1, 0.01, -1.0, 1.0, 4.0, 1.5, 0, 0},       // domain corner
    },
};

// Forward on double / dual<double>: pack the flat arguments into the array parameters, call, unpack err.
static constexpr auto ba_reproj_flat = [](auto& c0, auto& c1, auto& c2, auto& c3, auto& c4, auto& c5, auto& c6,
                                          auto& c7, auto& c8, auto& c9, auto& c10, auto& x0, auto& x1, auto& x2,
                                          auto& w, auto& e0, auto& e1) {
    using S = std::remove_reference_t<decltype(c0)>;
    const S cam[11] = {c0, c1, c2, c3, c4, c5, c6, c7, c8, c9, c10};
    const S X[3]    = {x0, x1, x2};
    const S feat[2] = {S(ba_feat[0]), S(ba_feat[1])};
    S err[2]        = {e0, e1};
    ba_reproj(cam, X, w, feat, err);
    e0 = err[0];
    e1 = err[1];
};

// Adjoint: the same packing on ad<double> (struct copies carry .v and .a both ways; test code only).
static constexpr auto ba_reproj_adj_flat = [](auto& c0, auto& c1, auto& c2, auto& c3, auto& c4, auto& c5, auto& c6,
                                              auto& c7, auto& c8, auto& c9, auto& c10, auto& x0, auto& x1,
                                              auto& x2, auto& w, auto& e0, auto& e1) {
    static_assert(std::is_same_v<std::remove_reference_t<decltype(c0)>, aad::ad<double>>);
    aad::ad<double> cam[11] = {c0, c1, c2, c3, c4, c5, c6, c7, c8, c9, c10};
    aad::ad<double> X[3]    = {x0, x1, x2};
    aad::ad<double> err[2]  = {e0, e1};
    ba_reproj_adj(cam, X, w, ba_feat, err);
    c0 = cam[0]; c1 = cam[1]; c2 = cam[2]; c3 = cam[3]; c4 = cam[4]; c5 = cam[5];
    c6 = cam[6]; c7 = cam[7]; c8 = cam[8]; c9 = cam[9]; c10 = cam[10];
    x0 = X[0]; x1 = X[1]; x2 = X[2];
    e0 = err[0];
    e1 = err[1];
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
