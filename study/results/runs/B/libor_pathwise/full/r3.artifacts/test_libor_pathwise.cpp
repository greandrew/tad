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

// libor_pathwise<Nmat>(L0[Nmat+40], lam[Nmat+39], Z[Nmat]): the differentiated arguments are L0 then lam, flattened
// (N = 2 Nmat + 79); Z (the path's normals) is R7 and fixed: Box-Muller on mt19937_64 seeded 1 (a path on which the
// portfolio is mixed in/out of the money at every point below; several other seeds leave all 15 swaptions out of the
// money at Nmat = 40, where f = 0 and the test would be vacuous).
// Kinks: the payoff select V_k > 0 of each of the 15 swaptions. Domains: L0 in [0.03, 0.07], lam in [0.1, 0.3].
// V1 hand points: the paper's case (L0 = 0.05, lam = 0.2 flat) and an upward-sloping curve with a humped volatility.
// V1 clearance, checked at every V1 point (random and hand-chosen) of every case: min_k |V_k| >= 3.4e-5 with 2..15
// swaptions in the money, while a V1 step (h <= eps^(1/3) * 0.3 ~ 2e-6, |dV_k/dx_i| < 0.25) moves V_k by < 1e-6.
// V2/V3 kink points: lam = 0 freezes the curve exactly (exp(0) = 1), so L0 = 0.05 flat puts the five 5 % swaptions
// exactly on V_k = 0 (4.5 % in the money) and L0 = 0.055 flat the five 5.5 % swaptions (4.5 %, 5 % in the money).
// Cases: Nmat = 40 (the paper's portfolio), Nmat = 1 (one time step, shortest loops), Nmat = 8.

template <int NMAT>
struct libor_case {
    static constexpr int NL = NMAT + 40;
    static constexpr int NV = NMAT + 39;
    static constexpr std::size_t N = std::size_t(NL + NV);

    static std::array<double, NMAT> normals() {
        std::mt19937_64 g(1);
        std::array<double, NMAT> z{};
        for (double& v : z) {
            const double u1 = 1.0 - aad::verify::u01(g), u2 = aad::verify::u01(g);
            v = std::sqrt(-2.0 * std::log(u1)) * std::cos(6.283185307179586 * u2);
        }
        return z;
    }
    static inline const std::array<double, NMAT> zs = normals();

    // Forward on double / long double / dual: pack the flat arguments into the arrays, call.
    static constexpr auto f = [](auto... a) {
        static_assert(sizeof...(a) == N);
        using S = std::tuple_element_t<0, std::tuple<decltype(a)...>>;
        const std::array<S, N> all{a...};
        S L0[NL], lam[NV], Z[NMAT];
        std::size_t n = 0;
        for (auto& v : L0) v = all[n++];
        for (auto& v : lam) v = all[n++];
        for (int i = 0; i < NMAT; ++i) Z[i] = S(zs[std::size_t(i)]);
        return libor_pathwise<NMAT>(L0, lam, Z);
    };

    // Adjoint: the same packing on ad<double> (struct copies carry .v and .a both ways; test code only).
    static constexpr auto adj = [](auto&... a) {
        static_assert(sizeof...(a) == N + 1);
        aad::ad<double>* p[] = {&a...};
        aad::ad<double> L0[NL], lam[NV];
        double Z[NMAT];
        std::size_t n = 0;
        for (auto& v : L0) v = *p[n++];
        for (auto& v : lam) v = *p[n++];
        for (int i = 0; i < NMAT; ++i) Z[i] = zs[std::size_t(i)];
        libor_pathwise_adj<NMAT>(L0, lam, Z, *p[N]);
        n = 0;
        for (auto& v : L0) *p[n++] = v;
        for (auto& v : lam) *p[n++] = v;
    };

    static std::array<double, N> point(double l0, double slope, double v0, double hump) {
        std::array<double, N> x{};
        for (int i = 0; i < NL; ++i) x[std::size_t(i)] = l0 + slope * double(i);
        for (int i = 0; i < NV; ++i) {
            const double t = double(i) / double(NV);
            x[std::size_t(NL + i)] = v0 + hump * t * (1.0 - t);
        }
        return x;
    }

    static aad::verify::spec<N> make_spec(const char* name) {
        aad::verify::spec<N> s{name, {}, {}, {}};
        for (int i = 0; i < NL; ++i) s.domain[i] = {0.03, 0.07};
        for (int i = 0; i < NV; ++i) s.domain[NL + i] = {0.1, 0.3};
        const auto paper = point(0.05, 0.0, 0.2, 0.0);
        const auto sloped = point(0.04, 0.0003, 0.15, 0.4);
        s.v1_points = {paper, sloped};
        s.v23_points = {paper, sloped, point(0.05, 0.0, 0.0, 0.0), point(0.055, 0.0, 0.0, 0.0)};
        return s;
    }
};

using case_40 = libor_case<40>;
using case_1 = libor_case<1>;
using case_8 = libor_case<8>;
static const auto spec_40 = case_40::make_spec("libor_pathwise Nmat=40");
static const auto spec_1 = case_1::make_spec("libor_pathwise Nmat=1");
static const auto spec_8 = case_8::make_spec("libor_pathwise Nmat=8");

TEST_CASE("V1 finite difference: libor_pathwise") {
    ::aad::verify::v1(spec_40, case_40::f, case_40::adj);
    ::aad::verify::v1(spec_1, case_1::f, case_1::adj);
    ::aad::verify::v1(spec_8, case_8::f, case_8::adj);
}
TEST_CASE("V2 dot-product: libor_pathwise") {
    ::aad::verify::v2(spec_40, case_40::f, case_40::adj);
    ::aad::verify::v2(spec_1, case_1::f, case_1::adj);
    ::aad::verify::v2(spec_8, case_8::f, case_8::adj);
}
TEST_CASE("V3 contract: libor_pathwise") {
    ::aad::verify::v3(spec_40, case_40::f, case_40::adj);
    ::aad::verify::v3(spec_1, case_1::f, case_1::adj);
    ::aad::verify::v3(spec_8, case_8::f, case_8::adj);
}
