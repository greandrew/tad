// tests/adjoint/test_piecewise_mix.cpp — V1/V2/V3 for piecewise_mix (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierB/piecewise_mix.hpp"
#include "src/adjoint/piecewise_mix_adj.hpp"

// piecewise_mix(x, y, z): jump at z == y (branch b1: d = |z - x| if z > y else 0.5|z - x|), kinks
// at x == y (min, branch b2), y == z (max, branch b3), z == x (abs), d == r (branch b4, on either
// b1 arm); atan2 jumps at y == 0, x < 0; hypot/atan2 partials undefined at x = y = 0.
// Random domain keeps x in [0.5, 2] (away from the origin and the atan2 cut); y, z straddle x so
// every kink has both sides in range. V1 step is domain-scaled: h_i = eps^(1/3) * max(|x_i|, D_i)
// with D = 2, 2, 2.5, so h <= 1.6e-5 and 10h <= 1.6e-4; the V1 kink points sit 1e-3 (>= 60h) from
// the kink on both sides and far from every other kink. d == r is hit on the b1 arm at
// (0.75, 1, 2) (|z - x| = r = 1.25) and on the halved arm at (0.75, 1, -1.75) (0.5|z - x| = 1.25);
// z == x is hit on both b1 arms. One V1 point is on the x < 0 side of the atan2 cut (y = 1e-3 > 0).
// V2/V3 points sit exactly on each kink (first-argument / sign(0) = +1 / recorded-bool arms,
// matching f<dual>), on the triple tie x = y = z, and on the atan2 cut y = 0, x < 0.
static const aad::verify::spec<3> piecewise_mix_spec{
    "piecewise_mix",
    {{0.5, 2.0}, {-2.0, 2.0}, {-2.5, 2.5}},
    {
        {1.0, 1.001, -1.0}, {1.0, 0.999, -1.0},      // x == y (b2, min)
        {1.5, 0.5, 0.501},  {1.5, 0.5, 0.499},       // y == z (b1 jump, b3, max)
        {1.0, -0.5, 1.001}, {1.0, -0.5, 0.999},      // z == x (abs), b1 true
        {1.0, 1.5, 1.001},  {1.0, 1.5, 0.999},       // z == x (abs), b1 false
        {0.75, 1.0, 2.001}, {0.75, 1.0, 1.999},      // d == r (b4), b1 true: r = 1.25
        {0.75, 1.0, -1.749}, {0.75, 1.0, -1.751},    // d == r (b4), b1 false: r = 1.25
        {-1.0, 1e-3, 0.5},                           // x < 0 just above the atan2 cut
    },
    {
        {1.0, 1.0, -1.0}, {1.5, 0.5, 0.5}, {1.0, -0.5, 1.0}, {1.0, 1.5, 1.0},     // on each kink
        {0.75, 1.0, 2.0}, {0.75, 1.0, -1.75},                                      // on d == r
        {1.0, 1.0, 1.0},                                                           // triple tie
        {-1.0, 0.0, 0.5},                                                          // on the atan2 cut
        {1.0, 1.001, -1.0}, {0.75, 1.0, 2.001}, {0.75, 1.0, -1.751},               // near kinks
    },
};

AAD_VERIFY_ADJOINT(piecewise_mix, piecewise_mix_spec)


// ================================================================================================
// Session B2: the experimenter's Tier B points, added after this adjoint was
// installed verbatim from study run B/piecewise_mix/full/r0. They are the frozen hidden test of that session
// (kept outside this repository's snapshots), inlined so the test stays self-contained: points on the kinks and ties (V2/V3), clear of
// them (V1), and the smallest instantiation (one iteration of every loop). Every repeat's adjoint passed
// them.
#include <array>
#include <cmath>
#include <cstdint>
#include <random>
#include <type_traits>
#include <vector>
#include "src/forward/tierB/piecewise_mix.hpp"

namespace hidden {
template <class S>
inline constexpr bool is_ad = std::is_same_v<std::remove_cvref_t<S>, aad::ad<double>>;

// Standard normals for the LIBOR paths: Box-Muller on the verify generator (stdlib-independent).
inline std::array<double, 40> normals(std::uint64_t seed) {
    std::mt19937_64 g(seed);
    std::array<double, 40> z{};
    for (double& v : z) {
        const double u1 = 1.0 - aad::verify::u01(g), u2 = aad::verify::u01(g);
        v = std::sqrt(-2.0 * std::log(u1)) * std::cos(6.283185307179586 * u2);
    }
    return z;
}

template <std::size_t N>
std::array<double, N> fill(double v) { std::array<double, N> a{}; a.fill(v); return a; }
}  // namespace hidden

#define B2_VERIFY(LABEL, SPEC, F, ADJ)                                                        \
    TEST_CASE("V1 finite difference: " LABEL " (B2 points)") { ::aad::verify::v1(SPEC, F, ADJ); }                          \
    TEST_CASE("V2 dot-product: " LABEL " (B2 points)") { ::aad::verify::v2(SPEC, F, ADJ); }                          \
    TEST_CASE("V3 contract: " LABEL " (B2 points)") { ::aad::verify::v3(SPEC, F, ADJ); }
#define B2_VERIFY_IO(LABEL, SPEC, F, ADJ)                                                     \
    TEST_CASE("V1 finite difference: " LABEL " (B2 points)") { ::aad::verify::v1_io(SPEC, F, ADJ); }                       \
    TEST_CASE("V2 dot-product: " LABEL " (B2 points)") { ::aad::verify::v2_io(SPEC, F, ADJ); }                       \
    TEST_CASE("V3 contract: " LABEL " (B2 points)") { ::aad::verify::v3_io(SPEC, F, ADJ); }

namespace hidden {
inline const aad::verify::spec<3> piecewise_mix_spec{
    "hidden:piecewise_mix",
    {{-2, 2}, {-2, 2}, {-2, 2}},
    {   // V1: >= 10h from every tie, the atan2 cut and the origin
        {0.5, 1.2, -0.7}, {-1.3, 0.8, 0.4}, {1.5, -0.6, 0.9}, {-0.4, -1.1, 1.6},
    },
    {   // V2/V3: exactly on the ties and kinks
        {0.3, 0.3, -1},      // x = y: min and the lo2 branch
        {1, -0.5, -0.5},     // y = z: max and the hi2 branch
        {0.7, -1, 0.7},      // z = x: abs at 0, sign(0) = +1
        {0, 0.5, -0.5},      // d = r exactly: the hinge branch
        {-1, 0, 0.3},        // y = 0, x < 0: on the atan2 cut
        {1, 1, 1},           // x = y = z: three ties at once
        {0.7, 0, 1.2},       // hypot on an axis
    },
};
struct piecewise_mix_pack {
    template <class S>
    static S f(S x, S y, S z) { return piecewise_mix(x, y, z); }
    template <class A>
    static void adj(A& x, A& y, A& z, A& out) { piecewise_mix_adj(x, y, z, out); }
};
}  // namespace hidden

using PM = hidden::piecewise_mix_pack;
B2_VERIFY("piecewise_mix", hidden::piecewise_mix_spec, [](auto... x) { return PM::f(x...); }, [](auto&... a) { PM::adj(a...); })
