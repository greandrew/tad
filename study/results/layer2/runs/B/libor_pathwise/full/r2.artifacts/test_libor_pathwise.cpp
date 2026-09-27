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

// libor_pathwise<Nmat>(L0[Nmat+40], lam[Nmat+39], Z[Nmat]): the differentiated arguments L0 and lam are flattened in that
// order (N = 2 Nmat + 79); Z (the path's normals) is R7 and fixed per case (libor_z, in [-1.6, 1.6]).
// Kinks: the source-level branch V_k > 0 of each swaption (b[k]). Hand-chosen points, lam = 0 flat (no diffusion, no
// drift, so every rate stays at L0 exactly): L0 = 0.05 flat puts every strike-0.05 swaption exactly on V_k = 0 (V2/V3
// only); L0 = 0.05 +- 1e-4 flat puts them on either arm at |V_k| >= 0.25 * 4 * 0.97 * 1e-4 ~ 1e-4, >= 10x any FD-step
// change of V_k (h_L0 = eps^(1/3) * 0.07 ~ 4e-7, h_lam = eps^(1/3) * 0.3 ~ 2e-6, |dV/dx| <= O(Nmat * 0.25 * 0.08)).
// The paper's test case L0 = 0.05, lam = 0.2 flat is a further V1 and V2/V3 point.
// Cases: Nmat = 1 (one step) and Nmat = 40 (the paper's N = 80).

constexpr double libor_z(int n) { return double((n * 37) % 17 - 8) / 5.0; }

template <int Nmat>
struct libor_pathwise_case {
    static constexpr int NL = Nmat + 40;
    static constexpr int NV = Nmat + 39;
    static constexpr std::size_t N = std::size_t(NL + NV);

    // Forward on double / dual<double>: pack the flat arguments into the arrays, call.
    static constexpr auto f = [](auto... a) {
        static_assert(sizeof...(a) == N);
        using S = std::tuple_element_t<0, std::tuple<decltype(a)...>>;
        const std::array<S, N> all{a...};
        S L0[NL], lam[NV], Z[Nmat];
        std::size_t n = 0;
        for (auto& x : L0) x = all[n++];
        for (auto& x : lam) x = all[n++];
        for (int j = 0; j < Nmat; ++j) Z[j] = S(libor_z(j));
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
        for (int j = 0; j < Nmat; ++j) Z[j] = libor_z(j);
        libor_pathwise_adj<Nmat>(L0, lam, Z, *p[N]);
        n = 0;
        for (auto& x : L0) *p[n++] = x;
        for (auto& x : lam) *p[n++] = x;
    };

    static std::array<double, N> flat(double l0, double vol) {
        std::array<double, N> p{};
        std::size_t n = 0;
        for (int i = 0; i < NL; ++i) p[n++] = l0;
        for (int i = 0; i < NV; ++i) p[n++] = vol;
        return p;
    }

    static aad::verify::spec<N> make_spec(const char* name) {
        aad::verify::spec<N> s{name, {}, {}, {}};
        std::size_t n = 0;
        for (int i = 0; i < NL; ++i) s.domain[n++] = {0.03, 0.07};   // L0
        for (int i = 0; i < NV; ++i) s.domain[n++] = {0.1, 0.3};     // lam
        s.v1_points.push_back(flat(0.05, 0.2));        // paper test case
        s.v1_points.push_back(flat(0.0501, 0.0));      // strike-0.05 swaptions in the money by ~1e-4
        s.v1_points.push_back(flat(0.0499, 0.0));      // strike-0.05 swaptions out of the money by ~1e-4
        s.v23_points.push_back(flat(0.05, 0.2));
        s.v23_points.push_back(flat(0.0501, 0.0));
        s.v23_points.push_back(flat(0.0499, 0.0));
        s.v23_points.push_back(flat(0.05, 0.0));       // exactly on V_k = 0 for every strike-0.05 swaption
        return s;
    }
};

using case_a = libor_pathwise_case<1>;
using case_b = libor_pathwise_case<40>;
static const auto spec_a = case_a::make_spec("libor_pathwise Nmat1");
static const auto spec_b = case_b::make_spec("libor_pathwise Nmat40");

TEST_CASE("V1 finite difference: libor_pathwise") {
    ::aad::verify::v1(spec_a, case_a::f, case_a::adj);
    ::aad::verify::v1(spec_b, case_b::f, case_b::adj);
}
TEST_CASE("V2 dot-product: libor_pathwise") {
    ::aad::verify::v2(spec_a, case_a::f, case_a::adj);
    ::aad::verify::v2(spec_b, case_b::f, case_b::adj);
}
TEST_CASE("V3 contract: libor_pathwise") {
    ::aad::verify::v3(spec_a, case_a::f, case_a::adj);
    ::aad::verify::v3(spec_b, case_b::f, case_b::adj);
}
