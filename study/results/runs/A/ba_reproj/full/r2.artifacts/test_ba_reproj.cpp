// tests/adjoint/test_ba_reproj.cpp — V1/V2/V3 for ba_reproj (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/gradbench/ba_reproj.hpp"
#include "src/adjoint/ba_reproj_adj.hpp"

#include <type_traits>

// ba_reproj(cam[11], X[3], w, feat[2], err[2]): cam, X, w are differentiated pure inputs, feat is data
// (R7: not differentiated, so it is not a driver argument; fixed to ba_feat below), err[2] is a pure
// output array. The `_io` drivers take a flat argument list: 0-10 cam, 11-13 X, 14 w, 15-16 err (io mask
// true). The err pre-states are ignored by the function (domain [0, 1] arbitrary), their adjoint on exit is 0.
// Domain: rotation r = cam[0..2] in [-0.3, 0.3] (theta <= 0.52), centre in [-1, 1], point X[0..1] in
// [-1, 1] and X[2] in [4, 8], so p2 = X2 - c2 in [3, 9], |p_perp| <= 2.83 and the rotated depth
// y2 >= 3 cos(0.52) - 2.83 sin(0.52) > 1.2 never approaches the division pole; focal [0.5, 2], principal
// point [-0.5, 0.5], distortion [-0.1, 0.1], weight [0.5, 1.5].
// Branch at theta2 == 0 (the first-order rotation arm, taken only at r == 0 exactly, where value and
// first derivative agree with the Rodrigues arm). V1 step for r is h = eps^(1/3) * 0.3 ~ 1.8e-6, so
// 10h ~ 1.8e-5; the V1 near-threshold point has |r_i| >= 5e-4 (~ 280h). r == 0 is in V2/V3 only (else
// arm, which f<dual> also takes). A single-axis rotation (v0 = v1 = 0) and a large rotation with
// maximal distortion cover the other corners.
static constexpr double ba_feat[2] = {0.1, -0.2};

static const aad::verify::io_spec<17> ba_reproj_spec{
    "ba_reproj",
    {false, false, false, false, false, false, false, false, false, false, false,
     false, false, false,
     false,
     true, true},
    {{-0.3, 0.3}, {-0.3, 0.3}, {-0.3, 0.3}, {-1.0, 1.0}, {-1.0, 1.0}, {-1.0, 1.0},
     {0.5, 2.0}, {-0.5, 0.5}, {-0.5, 0.5}, {-0.1, 0.1}, {-0.1, 0.1},
     {-1.0, 1.0}, {-1.0, 1.0}, {4.0, 8.0},
     {0.5, 1.5},
     {0.0, 1.0}, {0.0, 1.0}},
    {   // V1 extra points (>= 10h from theta2 == 0)
        {1e-3, -1e-3, 5e-4, 0.1, -0.2, 0.3, 1.2, 0.05, -0.05, 0.05, -0.02, 0.5, -0.3, 5.0, 0.9, 0, 0},   // small rotation
        {0.0, 0.0, 0.25, -0.4, 0.6, -0.5, 0.8, -0.1, 0.2, -0.08, 0.06, -0.7, 0.9, 6.0, 1.3, 0, 0},      // single-axis rotation
        {0.3, -0.3, 0.3, 1.0, -1.0, 1.0, 2.0, 0.5, -0.5, 0.1, 0.1, -1.0, 1.0, 4.0, 1.5, 0, 0},          // large rotation, max distortion
    },
    {   // V2/V3 extra points
        {0.0, 0.0, 0.0, 0.1, -0.2, 0.3, 1.2, 0.05, -0.05, 0.05, -0.02, 0.5, -0.3, 5.0, 0.9, 0, 0},      // on the branch: theta2 == 0
        {1e-3, -1e-3, 5e-4, 0.1, -0.2, 0.3, 1.2, 0.05, -0.05, 0.05, -0.02, 0.5, -0.3, 5.0, 0.9, 0, 0},   // small rotation
        {0.0, 0.0, 0.25, -0.4, 0.6, -0.5, 0.8, -0.1, 0.2, -0.08, 0.06, -0.7, 0.9, 6.0, 1.3, 0, 0},      // single-axis rotation
        {0.3, -0.3, 0.3, 1.0, -1.0, 1.0, 2.0, 0.5, -0.5, 0.1, 0.1, -1.0, 1.0, 4.0, 1.5, 0, 0},          // large rotation, max distortion
    },
};

// Forward on double / dual<double>: pack the flat slots into the array parameters, call, unpack err.
static constexpr auto ba_reproj_flat = [](auto&... a) {
    static_assert(sizeof...(a) == 17);
    using S = std::common_type_t<std::remove_reference_t<decltype(a)>...>;
    S* p[17] = {&a...};
    S cam[11];
    for (int i = 0; i < 11; ++i) cam[i] = *p[i];
    S X[3] = {*p[11], *p[12], *p[13]};
    S w = *p[14];
    const S feat[2] = {S(ba_feat[0]), S(ba_feat[1])};
    S err[2] = {*p[15], *p[16]};
    ba_reproj(cam, X, w, feat, err);
    *p[15] = err[0];
    *p[16] = err[1];
};

// Adjoint: the same packing on ad<double> (struct copies carry .v and .a both ways; test code only).
static constexpr auto ba_reproj_adj_flat = [](auto&... a) {
    static_assert(sizeof...(a) == 17);
    static_assert((std::is_same_v<std::remove_reference_t<decltype(a)>, aad::ad<double>> && ...));
    aad::ad<double>* p[17] = {&a...};
    aad::ad<double> cam[11];
    for (int i = 0; i < 11; ++i) cam[i] = *p[i];
    aad::ad<double> X[3] = {*p[11], *p[12], *p[13]};
    aad::ad<double> err[2] = {*p[15], *p[16]};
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
