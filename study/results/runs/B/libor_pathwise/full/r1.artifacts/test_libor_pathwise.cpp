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

// libor_pathwise<Nmat>(L0[Nmat+40], lam[Nmat+39], Z[Nmat]): the differentiated arguments are L0 and lam, flattened in
// that order (N = 2 Nmat + 79); Z (the path's normal increments) is R7 and fixed per case by libor_z(n).
// Kink: the source-level `if (V > 0)` per swaption (V_k = 0). Hand-chosen points use lam = 0, where every exp factor is
// exactly 1 so L stays L0 bitwise: with L0 flat at 0.05 the five strike-0.05 swaptions have V_k = 0 exactly (V2/V3 only,
// on the kink, else arm); L0 flat at 0.05 +- 1e-4 puts them at |V_k| ~ 1e-4 on either side (V1: h <= eps^(1/3) * 0.07
// ~ 4.2e-7 moves V_k by <= 1e-6, so >= 10h from the flip). The paper's test case (L0 = 0.05, lam = 0.2 flat) is a V1 point.
// Random points: L0 in [0.03, 0.07], lam in [0.1, 0.3]; both arms of the branch occur (strikes 0.045 .. 0.055).
// Cases: Nmat = 3 and Nmat = 40 (the paper's setting, N = 80).

constexpr double libor_z(int n) { return double((n * 37) % 23 - 11) / 8.0; }   // in [-1.375, 1.375]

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
        s.v1_points.push_back(flat(0.05, 0.2));            // paper's test case
        s.v1_points.push_back(flat(0.05 + 1e-4, 0.0));     // strike-0.05 swaptions just in the money
        s.v1_points.push_back(flat(0.05 - 1e-4, 0.0));     // strike-0.05 swaptions just out of the money
        s.v23_points.push_back(flat(0.05, 0.2));
        s.v23_points.push_back(flat(0.05, 0.0));           // strike-0.05 swaptions exactly on the kink (V_k = 0)
        return s;
    }
};

using case_a = libor_pathwise_case<3>;
using case_b = libor_pathwise_case<40>;
static const auto spec_a = case_a::make_spec("libor_pathwise Nmat3");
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
