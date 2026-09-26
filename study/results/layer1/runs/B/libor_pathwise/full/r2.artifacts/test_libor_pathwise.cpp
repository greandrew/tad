// tests/adjoint/test_libor_pathwise.cpp — V1/V2/V3 for libor_pathwise (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierB/libor_pathwise.hpp"
#include "src/adjoint/libor_pathwise_adj.hpp"

#include <array>
#include <cstddef>
#include <tuple>

// libor_pathwise<Nmat>(L0[Nmat + 40], lam[Nmat + 39], Z[Nmat]): scalar return; L0 and lam are the
// differentiated array inputs, flattened in the order L0, lam (N = 2 Nmat + 79 driver arguments); Z (the
// path's normal increments) is R7 data, fixed per case inside the lambdas by libor_z(n) in [-1.2, 1.2].
// Domains: L0 in [0.03, 0.07], lam in [0.1, 0.3]; 1 + delta L > 0 throughout. With L0 in [0.02, 0.08] the Nmat = 1
// random point 6 put V_1 at -8.7e-9, 0.08 V1 steps from its kink; with [0.03, 0.07] every random point of every case
// keeps each |V_k| >= 10 times the largest change of V_k under a single V1 step (checked when the test was written).
// Kinks: the 15 source-level branches V_k > 0 (swaption k exercised or not). Hand-chosen points:
//   "paper"  — L0 = 0.05, lam = 0.2 flat (Giles & Glasserman's test case), V1 and V2/V3;
//   "itm"    — lam = 0, L0 = 0.0501 flat: rates stay put, every V_k > 0 (5 % strikes by 1e-4 per unit
//              annuity, >= 1e-4 * 0.25 * 4 * 0.95 ~ 1e-5, while a V1 step moves V_k by <= ~1e-7), V1 and V2/V3;
//   "otm"    — lam = 0, L0 = 0.0499 flat: 4.5 % swaptions exercised, 5 % and 5.5 % not; same margin, V1 and V2/V3;
//   "kink"   — lam = 0, L0 = 0.05 flat: exp(0) = 1 keeps every rate at exactly 0.05, so the five 5 % swaptions
//              sit exactly on V_k = 0 (b = false taken) — V2/V3 only.
// No index parameters, so no aliasing case. Cases: Nmat = 40 (the paper's), Nmat = 4, Nmat = 1.

constexpr double libor_z(int n) { return 1.2 * (double((n * 5 + 3) % 11) / 5.0 - 1.0); }

template <int Nmat>
struct libor_case {
    static constexpr int NL = Nmat + 40;
    static constexpr int NV = Nmat + 39;
    static constexpr std::size_t N = std::size_t(NL + NV);

    // Forward on double / dual<double>: pack the flat arguments into L0 and lam, Z fixed, call.
    static constexpr auto f = [](auto... a) {
        static_assert(sizeof...(a) == N);
        using S = std::tuple_element_t<0, std::tuple<decltype(a)...>>;
        const std::array<S, N> all{a...};
        S L0[NL], lam[NV], Z[Nmat];
        std::size_t n = 0;
        for (auto& x : L0) x = all[n++];
        for (auto& x : lam) x = all[n++];
        for (int i = 0; i < Nmat; ++i) Z[i] = S(libor_z(i));
        return libor_pathwise<Nmat>(L0, lam, Z);
    };

    // Adjoint: the same packing on ad<double> (struct copies carry .v and .a both ways; test code only).
    static constexpr auto adj = [](auto&... a) {
        static_assert(sizeof...(a) == N + 1);
        aad::ad<double>* p[] = {&a...};
        aad::ad<double> L0[NL], lam[NV];
        double Z[Nmat];
        std::size_t n = 0;
        for (auto& x : L0) x = *p[n++];
        for (auto& x : lam) x = *p[n++];
        for (int i = 0; i < Nmat; ++i) Z[i] = libor_z(i);
        libor_pathwise_adj<Nmat>(L0, lam, Z, *p[N]);
        n = 0;
        for (auto& x : L0) *p[n++] = x;
        for (auto& x : lam) *p[n++] = x;
    };

    static std::array<double, N> flat(double L, double v) {
        std::array<double, N> x{};
        for (int i = 0; i < NL; ++i) x[std::size_t(i)] = L;
        for (int i = 0; i < NV; ++i) x[std::size_t(NL + i)] = v;
        return x;
    }

    static aad::verify::spec<N> make_spec(const char* name) {
        aad::verify::spec<N> s{name, {}, {}, {}};
        for (int i = 0; i < NL; ++i) s.domain[i] = {0.03, 0.07};        // L0
        for (int i = 0; i < NV; ++i) s.domain[NL + i] = {0.1, 0.3};     // lam
        s.v1_points = {flat(0.05, 0.2), flat(0.0501, 0.0), flat(0.0499, 0.0)};
        s.v23_points = {flat(0.05, 0.2), flat(0.0501, 0.0), flat(0.0499, 0.0), flat(0.05, 0.0)};
        return s;
    }
};

using case_40 = libor_case<40>;
using case_4  = libor_case<4>;
using case_1  = libor_case<1>;
static const auto spec_40 = case_40::make_spec("libor_pathwise Nmat40");
static const auto spec_4  = case_4::make_spec("libor_pathwise Nmat4");
static const auto spec_1  = case_1::make_spec("libor_pathwise Nmat1");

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
