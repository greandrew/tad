// tests/adjoint/test_roe_flux.cpp — V1/V2/V3 for roe_flux (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierB/roe_flux.hpp"
#include "src/adjoint/roe_flux_adj.hpp"

#include <type_traits>

// roe_flux(qL[3], qR[3], F[3]): six differentiated inputs (rho, u, p left and right) and three pure output
// slots. The `_io` drivers take a flat argument list: arguments 0-2 are qL, 3-5 qR, 6-8 the F slots (io mask
// true); the lambdas pack them into C arrays for the call and unpack afterwards. The F slots are written once
// and never read, so their pre-state is ignored (domain [0, 1] is arbitrary) and their adjoint on exit is 0.
// Domain: rho, p in [0.2, 2] (sqrt(rho) and the Roe sound speed ct stay real and >= 0.37), u in [-1.5, 1.5].
// Branches and kinks: b1 flips at |ut - ct| = delta, b2 at |ut + ct| = delta (delta = 0.2 ct; the Harten
// fix is C1 there but not C2), and s2 = |ut| has a kink at ut = 0. For equal states rho = p = 1, ct = sqrt(1.4)
// and delta = 0.2366 whatever u, so the hand points below place each predicate analytically:
// u = +-1.2 puts one acoustic wave inside the Harten arm (|l| ~ 0.02, margin ~ 0.2 >> 10h ~ 1e-4);
// rho ~ 2, p ~ 0.2 (ct ~ 0.37) with |u| ~ 1 makes the flow supersonic (then arm with l1 > 0, or l3 < 0);
// u = +-1e-3 keeps ut ~ 100h from the |l2| kink on each side (h = 6.06e-6 * 1.5 = 9.1e-6 for u).
// On-flip points go in V2/V3 only: ut = 0 exactly (Sod shock tube, equal u = 0), and u = +-0.8 sqrt(1.4),
// +-1.2 sqrt(1.4) with rho = p = 1, which put |l1| or |l3| on delta up to rounding.
static const aad::verify::io_spec<9> roe_flux_spec{
    "roe_flux",
    {false, false, false, false, false, false, true, true, true},
    {{0.2, 2.0}, {-1.5, 1.5}, {0.2, 2.0}, {0.2, 2.0}, {-1.5, 1.5}, {0.2, 2.0}, {0.0, 1.0}, {0.0, 1.0}, {0.0, 1.0}},
    {   // V1 extra points (qL[0..2], qR[0..2], F[0..2] ignored)
        {1.0, 1.2, 1.0, 1.1, 1.2, 0.9, 0, 0, 0},       // l1 in the Harten arm (b1 false), l3 then arm
        {1.0, -1.2, 1.0, 1.1, -1.2, 0.9, 0, 0, 0},     // l3 in the Harten arm (b2 false), l1 then arm
        {2.0, 1.0, 0.2, 1.8, 0.9, 0.25, 0, 0, 0},      // supersonic right-moving: l1 > delta (then arm, l1 > 0)
        {2.0, -1.0, 0.2, 1.8, -0.9, 0.25, 0, 0, 0},    // supersonic left-moving: l3 < -delta (then arm, l3 < 0)
        {1.0, 1e-3, 1.0, 1.2, 1e-3, 0.9, 0, 0, 0},     // ut = +1e-3, right of the |l2| kink
        {1.0, -1e-3, 1.0, 1.2, -1e-3, 0.9, 0, 0, 0},   // ut = -1e-3, left of the |l2| kink
        {0.3, 0.5, 1.8, 1.9, -0.4, 0.3, 0, 0, 0},      // strong jumps in all three variables
    },
    {   // V2/V3 extra points
        {1.0, 0.0, 1.0, 0.125, 0.0, 0.1, 0, 0, 0},     // Sod shock tube: ut = 0 exactly, on the |l2| kink
        {1.0, 0.9465727652959386, 1.0, 1.0, 0.9465727652959386, 1.0, 0, 0, 0},     // l1 = -delta (flip of b1)
        {1.0, 1.4198591479439078, 1.0, 1.0, 1.4198591479439078, 1.0, 0, 0, 0},     // l1 = +delta (flip of b1)
        {1.0, -0.9465727652959386, 1.0, 1.0, -0.9465727652959386, 1.0, 0, 0, 0},   // l3 = +delta (flip of b2)
        {1.0, -1.4198591479439078, 1.0, 1.0, -1.4198591479439078, 1.0, 0, 0, 0},   // l3 = -delta (flip of b2)
        {1.0, 1.2, 1.0, 1.1, 1.2, 0.9, 0, 0, 0},
        {1.0, -1.2, 1.0, 1.1, -1.2, 0.9, 0, 0, 0},
        {2.0, 1.0, 0.2, 1.8, 0.9, 0.25, 0, 0, 0},
        {2.0, -1.0, 0.2, 1.8, -0.9, 0.25, 0, 0, 0},
        {0.3, 0.5, 1.8, 1.9, -0.4, 0.3, 0, 0, 0},
    },
};

// Forward on double / dual<double>: pack the 9 flat slots into the array parameters, call, unpack F.
static constexpr auto roe_flux_flat = [](auto& a0, auto&... rest) {
    static_assert(sizeof...(rest) == 8);
    using S = std::remove_reference_t<decltype(a0)>;
    S* p[9] = {&a0, &rest...};
    S qL[3], qR[3], F[3];
    for (int i = 0; i < 3; ++i) qL[i] = *p[i];
    for (int i = 0; i < 3; ++i) qR[i] = *p[3 + i];
    for (int i = 0; i < 3; ++i) F[i] = *p[6 + i];
    roe_flux(qL, qR, F);
    for (int i = 0; i < 3; ++i) *p[6 + i] = F[i];
};

// Adjoint: the same packing on ad<double> (struct copies carry .v and .a both ways; test code only).
static constexpr auto roe_flux_adj_flat = [](aad::ad<double>& a0, auto&... rest) {
    static_assert(sizeof...(rest) == 8);
    static_assert((std::is_same_v<std::remove_reference_t<decltype(rest)>, aad::ad<double>> && ...));
    aad::ad<double>* p[9] = {&a0, &rest...};
    aad::ad<double> qL[3], qR[3], F[3];
    for (int i = 0; i < 3; ++i) qL[i] = *p[i];
    for (int i = 0; i < 3; ++i) qR[i] = *p[3 + i];
    for (int i = 0; i < 3; ++i) F[i] = *p[6 + i];
    roe_flux_adj(qL, qR, F);
    for (int i = 0; i < 3; ++i) *p[i] = qL[i];
    for (int i = 0; i < 3; ++i) *p[3 + i] = qR[i];
    for (int i = 0; i < 3; ++i) *p[6 + i] = F[i];
};

TEST_CASE("V1 finite difference: roe_flux") {
    ::aad::verify::v1_io(roe_flux_spec, roe_flux_flat, roe_flux_adj_flat);
}
TEST_CASE("V2 dot-product: roe_flux") {
    ::aad::verify::v2_io(roe_flux_spec, roe_flux_flat, roe_flux_adj_flat);
}
TEST_CASE("V3 contract: roe_flux") {
    ::aad::verify::v3_io(roe_flux_spec, roe_flux_flat, roe_flux_adj_flat);
}


// ================================================================================================
// Session B2 (study/PROTOCOL.md §12): the experimenter's Tier B points, added after this adjoint was
// installed verbatim from study run B/roe_flux/full/r0. They are the frozen hidden test of that session
// (study/hidden_tests/tierB/roe_flux_points.hpp and test_roe_flux.cpp, sha256 in study/hidden_tests/tierB/
// SHA256SUMS), inlined so the test stays self-contained: points on the kinks and ties (V2/V3), clear of
// them (V1), and the smallest instantiation (one iteration of every loop). Every repeat's adjoint passed
// them (study/results/runs/B/roe_flux/full/r<k>.hidden.json).
#include <array>
#include <cmath>
#include <cstdint>
#include <random>
#include <type_traits>
#include <vector>
#include "src/forward/tierB/roe_flux.hpp"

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
inline const aad::verify::io_spec<9> roe_flux_spec{
    "hidden:roe_flux",
    {false, false, false, false, false, false, true, true, true},
    {{0.2, 2}, {-1.5, 1.5}, {0.2, 2}, {0.2, 2}, {-1.5, 1.5}, {0.2, 2}, {-1, 1}, {-1, 1}, {-1, 1}},
    {   // V1: each >= 10h from u~ = 0
        {1, 0.3, 1, 0.125, 0.1, 0.1, 0, 0, 0},              // Sod-like, moving
        {1, 1.05, 1, 1.1, 1.1, 1.05, 0, 0, 0},              // |lambda1| inside the Harten fix
        {1, 2.5, 1, 0.8, 2.4, 0.8, 0, 0, 0},                // supersonic: every |lambda| >= delta
        {0.6, -0.9, 1.4, 1.3, -1.2, 0.5, 0, 0, 0},          // left-moving, lambda3 inside the fix
    },
    {   // V2/V3: on the kinks
        {1, 0, 1, 0.125, 0, 0.1, 0, 0, 0},                  // Sod: uL = uR = 0, u~ = 0 (abs kink)
        {1, 0.5, 1, 0.25, -1, 0.5, 0, 0, 0},                // u~ = 0 exactly with different states
        {1, 0.5, 1, 1, 0.5, 1, 0, 0, 0},                    // qL = qR: zero wave strengths
        {1, 1.1832159566199232, 1, 1, 1.1832159566199232, 1, 0, 0, 0},   // sonic: lambda1 ~ 0
        {1, 1.1832159566199232, 1, 0.9, 1.2, 0.95, 0, 0, 0},             // near-sonic with jumps
    },
};

template <class S, class... A>
void roe_flux_pack(S& a0, A&... a) {
    static_assert(sizeof...(a) == 8);
    S* p[9] = {&a0, &a...};
    S qL[3], qR[3], F[3];
    for (int i = 0; i < 3; ++i) { qL[i] = *p[i]; qR[i] = *p[3 + i]; F[i] = *p[6 + i]; }
    if constexpr (is_ad<S>) {
        roe_flux_adj(qL, qR, F);
    } else {
        roe_flux(qL, qR, F);
    }
    for (int i = 0; i < 3; ++i) { *p[i] = qL[i]; *p[3 + i] = qR[i]; *p[6 + i] = F[i]; }
}
inline constexpr auto roe_flux_f = [](auto&... a) { roe_flux_pack(a...); };
}  // namespace hidden

B2_VERIFY_IO("roe_flux", hidden::roe_flux_spec, hidden::roe_flux_f, hidden::roe_flux_f)
