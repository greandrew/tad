// tests/adjoint/test_libor_pathwise.cpp — V1/V2/V3 for libor_pathwise (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierB/libor_pathwise.hpp"
#include "src/adjoint/libor_pathwise_adj.hpp"

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <random>
#include <tuple>

// libor_pathwise<NMAT>(L0[NMAT+40], lam[NMAT+39], Z[NMAT]): the differentiated arguments are L0 then lam, flattened
// (arguments 0..NMAT+39 are L0, the rest lam). Z is not differentiated (R7): each case fixes one path's normals, drawn
// once from a seeded generator (Box-Muller on verify::u01), and passes them as constants to both f and f_adj.
// Domain: L0 in [0.03, 0.07] (around the strikes 0.045 / 0.05 / 0.055), lam in [0.1, 0.3] (paper: L0 = 0.05, lam = 0.2).
// Kinks: the 15 swaption selects V_k > 0. At every V1 point (random and hand-chosen) no b[k] flips when any single
// argument moves by +-10h (checked once by direct evaluation; h = 6.06e-6 * 0.07 = 4.2e-7 for L0, 6.06e-6 * 0.3 = 1.8e-6
// for lam); smallest |V_k| at a V1 point 7.7e-6 (NMAT = 1). NMAT = 40 random points are in the money for all 15
// swaptions, NMAT = 4 and NMAT = 1 random points mix both arms. V1 hand points use lam = 0 (no diffusion, rates stay at
// L0 exactly): L0 = 0.0501 / 0.0499 flat put the K = 0.05 swaptions 1e-4 in / out of the money (|V_k| >= 9.7e-5),
// L0 = 0.03 flat puts every swaption out of the money (else arm everywhere, gradient 0), plus the paper's case
// L0 = 0.05, lam = 0.2 flat on the case's path. V2/V3 kink point: L0 = 0.05, lam = 0 flat gives V_k = 0 exactly for
// every K = 0.05 swaption (L_i - K = 0 in floating point), on the flip of b[k].
// Cases: NMAT = 40 (the paper's N = 80), NMAT = 4, NMAT = 1 (one step).

inline std::array<double, 40> libor_normals(std::uint64_t seed) {
    std::mt19937_64 g(seed);
    std::array<double, 40> z{};
    for (double& v : z) {
        const double u1 = 1.0 - aad::verify::u01(g), u2 = aad::verify::u01(g);
        v = std::sqrt(-2.0 * std::log(u1)) * std::cos(6.283185307179586 * u2);
    }
    return z;
}

template <int NMAT>
struct libor_pathwise_case {
    static constexpr int NL = NMAT + 40;
    static constexpr int NV = NMAT + 39;
    static constexpr std::size_t N = std::size_t(NL + NV);
    static inline const std::array<double, 40> z = libor_normals(0x11B0Aull + std::uint64_t(NMAT));

    // Forward on double / dual<double>: pack the flat arguments into the arrays, call.
    static constexpr auto f = [](auto... a) {
        static_assert(sizeof...(a) == N);
        using S = std::tuple_element_t<0, std::tuple<decltype(a)...>>;
        const std::array<S, N> all{a...};
        S L0[NL], lam[NV], Z[NMAT];
        for (int i = 0; i < NL; ++i) L0[i] = all[std::size_t(i)];
        for (int i = 0; i < NV; ++i) lam[i] = all[std::size_t(NL + i)];
        for (int n = 0; n < NMAT; ++n) Z[n] = S(z[std::size_t(n)]);
        return libor_pathwise<NMAT>(L0, lam, Z);
    };

    // Adjoint: the same packing on ad<double> (struct copies carry .v and .a both ways; test code only).
    static constexpr auto adj = [](auto&... a) {
        static_assert(sizeof...(a) == N + 1);
        aad::ad<double>* p[] = {&a...};
        aad::ad<double> L0[NL], lam[NV];
        double Z[NMAT];
        for (int i = 0; i < NL; ++i) L0[i] = *p[i];
        for (int i = 0; i < NV; ++i) lam[i] = *p[NL + i];
        for (int n = 0; n < NMAT; ++n) Z[n] = z[std::size_t(n)];
        libor_pathwise_adj<NMAT>(L0, lam, Z, *p[N]);
        for (int i = 0; i < NL; ++i) *p[i] = L0[i];
        for (int i = 0; i < NV; ++i) *p[NL + i] = lam[i];
    };

    static std::array<double, N> flat(double L, double v) {
        std::array<double, N> x{};
        for (int i = 0; i < NL; ++i) x[std::size_t(i)] = L;
        for (int i = 0; i < NV; ++i) x[std::size_t(NL + i)] = v;
        return x;
    }

    static aad::verify::spec<N> make_spec(const char* name) {
        aad::verify::spec<N> s{name, {}, {}, {}};
        for (int i = 0; i < NL; ++i) s.domain[i] = {0.03, 0.07};
        for (int i = 0; i < NV; ++i) s.domain[NL + i] = {0.1, 0.3};
        s.v1_points = {flat(0.05, 0.2), flat(0.0501, 0.0), flat(0.0499, 0.0), flat(0.03, 0.0)};
        s.v23_points = {flat(0.05, 0.2), flat(0.0501, 0.0), flat(0.0499, 0.0), flat(0.03, 0.0), flat(0.05, 0.0)};
        return s;
    }
};

using case_40 = libor_pathwise_case<40>;
using case_4 = libor_pathwise_case<4>;
using case_1 = libor_pathwise_case<1>;
static const auto spec_40 = case_40::make_spec("libor_pathwise Nmat40");
static const auto spec_4 = case_4::make_spec("libor_pathwise Nmat4");
static const auto spec_1 = case_1::make_spec("libor_pathwise Nmat1");

TEST_CASE("V1 finite difference: libor_pathwise") {
    ::aad::verify::v1(spec_40, case_40::f, case_40::adj);
    ::aad::verify::v1(spec_4, case_4::f, case_4::adj);
    ::aad::verify::v1(spec_1, case_1::f, case_1::adj);
}
TEST_CASE("V2 dot-product: libor_pathwise") {
    ::aad::verify::v2(spec_40, case_40::f, case_40::adj);
    ::aad::verify::v2(spec_4, case_4::f, case_4::adj);
    ::aad::verify::v2(spec_1, case_1::f, case_1::adj);
}
TEST_CASE("V3 contract: libor_pathwise") {
    ::aad::verify::v3(spec_40, case_40::f, case_40::adj);
    ::aad::verify::v3(spec_4, case_4::f, case_4::adj);
    ::aad::verify::v3(spec_1, case_1::f, case_1::adj);
}
