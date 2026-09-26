// study/hidden_tests/tierB/hidden_common.hpp — shared helpers for the Tier B hidden tests.
// Experimenter-written (Session B1), fixed before the first Tier B run, stripped from every blinded
// snapshot with the rest of study/ (PROTOCOL.md Amendments, 2026-09-25). A hidden test includes the
// run's adjoint header *before* its <name>_points.hpp, so the pack wrappers see <name>_adj; the B1
// checker (check_points.cpp) includes the points headers without any adjoint and never instantiates
// the adjoint branch.
#pragma once
#include <aad/aad.hpp>
#include "verify.hpp"

#include <array>
#include <cmath>
#include <cstdint>
#include <random>
#include <type_traits>
#include <vector>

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

// One hidden test per instantiation: the three verify drivers under names that cannot collide with
// the writer's own test cases (the harness never runs these files; study/hidden_verify.py does).
#define HIDDEN_VERIFY(LABEL, SPEC, F, ADJ)                                                        \
    TEST_CASE("hidden V1: " LABEL) { ::aad::verify::v1(SPEC, F, ADJ); }                          \
    TEST_CASE("hidden V2: " LABEL) { ::aad::verify::v2(SPEC, F, ADJ); }                          \
    TEST_CASE("hidden V3: " LABEL) { ::aad::verify::v3(SPEC, F, ADJ); }
#define HIDDEN_VERIFY_IO(LABEL, SPEC, F, ADJ)                                                     \
    TEST_CASE("hidden V1: " LABEL) { ::aad::verify::v1_io(SPEC, F, ADJ); }                       \
    TEST_CASE("hidden V2: " LABEL) { ::aad::verify::v2_io(SPEC, F, ADJ); }                       \
    TEST_CASE("hidden V3: " LABEL) { ::aad::verify::v3_io(SPEC, F, ADJ); }
