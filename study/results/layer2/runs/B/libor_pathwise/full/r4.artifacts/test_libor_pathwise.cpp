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

// libor_pathwise<Nmat>(L0[N], lam[N-1], Z[Nmat]), N = Nmat + 40: the differentiated arguments are L0 and lam, flattened
// in that order (2N - 1 arguments); Z (the path's normal increments) is R7 and fixed by libor_z.
// Kinks: the source-level branch V_k > 0, one per swaption (15). Hand-chosen points use lam = 0 flat, where every rate
// stays exactly at L0 (exp(0) = 1), so V_k = sum delta B (L0 - K_k) is known in sign: "above" (L0 = 0.0505 flat) has
// V_k > 0 for K = 0.045, 0.05 and V_k < 0 for K = 0.055 with |V_k| >= 4.6e-4, while one step h <= eps^(1/3) * 0.3 ~ 2e-6
// moves V_k by <= 1e-6 (>= 10h clear); "all out" (L0 = 0.03 flat) has every V_k < 0 (payoff 0); "on kink" (L0 = 0.05 flat)
// has V_k == 0 exactly for K = 0.05 (V2/V3 only). "paper" is Giles & Glasserman's L0 = 0.05, lam = 0.2 flat.
// Cases: Nmat = 4 and the paper's Nmat = 40.

constexpr double libor_z(int n) { return 0.3 * double((7 * n + 3) % 11 - 5); }   // in [-1.5, 1.5]

template <int Nmat>
struct libor_pathwise_case {
    static constexpr int N = Nmat + 40;
    static constexpr std::size_t A = std::size_t(2 * N - 1);

    // Forward on double / dual<double>: pack the flat arguments into the arrays, call.
    static constexpr auto f = [](auto... a) {
        static_assert(sizeof...(a) == A);
        using S = std::tuple_element_t<0, std::tuple<decltype(a)...>>;
        const std::array<S, A> all{a...};
        S L0[N], lam[N - 1], Z[Nmat];
        std::size_t n = 0;
        for (auto& v : L0) v = all[n++];
        for (auto& v : lam) v = all[n++];
        for (int j = 0; j < Nmat; ++j) Z[j] = S(libor_z(j));
        return libor_pathwise<Nmat>(L0, lam, Z);
    };

    // Adjoint: the same packing on ad<double> (struct copies carry .v and .a both ways; test code only).
    static constexpr auto adj = [](auto&... a) {
        static_assert(sizeof...(a) == A + 1);
        aad::ad<double>* p[] = {&a...};
        aad::ad<double> L0[N], lam[N - 1];
        double Z[Nmat];
        std::size_t n = 0;
        for (auto& v : L0) v = *p[n++];
        for (auto& v : lam) v = *p[n++];
        for (int j = 0; j < Nmat; ++j) Z[j] = libor_z(j);
        libor_pathwise_adj<Nmat>(L0, lam, Z, *p[A]);
        n = 0;
        for (auto& v : L0) *p[n++] = v;
        for (auto& v : lam) *p[n++] = v;
    };

    static std::array<double, A> flat(double L, double vol) {
        std::array<double, A> p{};
        std::size_t n = 0;
        for (int i = 0; i < N; ++i) p[n++] = L;
        for (int i = 0; i < N - 1; ++i) p[n++] = vol;
        return p;
    }

    static aad::verify::spec<A> make_spec(const char* name) {
        aad::verify::spec<A> s{name, {}, {}, {}};
        std::size_t n = 0;
        for (int i = 0; i < N; ++i) s.domain[n++] = {0.03, 0.07};       // L0
        for (int i = 0; i < N - 1; ++i) s.domain[n++] = {0.1, 0.3};     // lam
        s.v1_points.push_back(flat(0.05, 0.2));     // paper
        s.v1_points.push_back(flat(0.0505, 0.0));   // above
        s.v1_points.push_back(flat(0.03, 0.0));     // all out
        s.v23_points.push_back(flat(0.05, 0.2));    // paper
        s.v23_points.push_back(flat(0.0505, 0.0));  // above
        s.v23_points.push_back(flat(0.03, 0.0));    // all out
        s.v23_points.push_back(flat(0.05, 0.0));    // on kink (K = 0.05)
        return s;
    }
};

using case_a = libor_pathwise_case<4>;
using case_b = libor_pathwise_case<40>;
static const auto spec_a = case_a::make_spec("libor_pathwise Nmat4");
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
