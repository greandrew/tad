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
// that order (A = 2 Nmat + 79); Z (the path's normals) is not differentiated and fixed by libor_z below (values in
// [-1.5, 1.5], both signs). Cases: Nmat = 1 (one path step), Nmat = 4, Nmat = 40 (the paper's portfolio).
// Domains: L0 in [0.04, 0.06], lam in [0.1, 0.3] around the paper's case L0 = 0.05, lam = 0.2.
// Kinks: the source branch V_k > 0 per swaption (strikes 0.045, 0.05, 0.055). Hand-chosen points use lam = 0, where
// every exponent is exactly 0, so the rates stay exactly at L0: with L0 = K flat, L_i - K == 0 bit-exactly and every
// swaption with strike K has V_k == 0 exactly (5 kinks at once; V2/V3 only). V1 points sit at L0 = K +- 1e-4 flat, so
// |V_k| >= ~1e-4 while a 10h step moves V_k by <~1e-6 (h_L ~ 3.6e-7 with dV/dL0_i ~ delta B; h_lam ~ 1.8e-6 enters
// through the Z term only); L0 = 0.03 (all out of the money, payoff 0) and 0.07 (all in the money) cover both arms
// for every k. The paper's point (0.05, 0.2 flat) has an unknown kink margin and is in V2/V3 only.

constexpr double libor_z(int n) { return double((n * 7 + 3) % 11 - 5) * 0.3; }

template <int Nmat>
struct libor_case {
    static constexpr int N = Nmat + 40;
    static constexpr std::size_t A = std::size_t(2 * Nmat + 79);

    // Forward on double / long double / dual: pack the flat arguments into the arrays, call.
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

    static std::array<double, A> flat(double l, double v) {
        std::array<double, A> x{};
        for (int i = 0; i < N; ++i) x[std::size_t(i)] = l;
        for (int i = 0; i < N - 1; ++i) x[std::size_t(N + i)] = v;
        return x;
    }

    static aad::verify::spec<A> make_spec(const char* name) {
        aad::verify::spec<A> s{name, {}, {}, {}};
        for (int i = 0; i < N; ++i) s.domain[i] = {0.04, 0.06};          // L0
        for (int i = 0; i < N - 1; ++i) s.domain[N + i] = {0.1, 0.3};    // lam
        for (double K : {0.045, 0.05, 0.055}) {
            s.v1_points.push_back(flat(K - 1e-4, 0.0));
            s.v1_points.push_back(flat(K + 1e-4, 0.0));
            s.v23_points.push_back(flat(K, 0.0));                        // exactly on the kinks of strike K
        }
        s.v1_points.push_back(flat(0.03, 0.0));
        s.v1_points.push_back(flat(0.07, 0.0));
        s.v23_points.push_back(flat(0.05, 0.2));                         // the paper's test case
        return s;
    }
};

using case_1  = libor_case<1>;
using case_4  = libor_case<4>;
using case_40 = libor_case<40>;
static const auto spec_1  = case_1::make_spec("libor_pathwise Nmat=1");
static const auto spec_4  = case_4::make_spec("libor_pathwise Nmat=4");
static const auto spec_40 = case_40::make_spec("libor_pathwise Nmat=40");

TEST_CASE("V1 finite difference: libor_pathwise") {
    ::aad::verify::v1(spec_1, case_1::f, case_1::adj);
    ::aad::verify::v1(spec_4, case_4::f, case_4::adj);
    ::aad::verify::v1(spec_40, case_40::f, case_40::adj);
}
TEST_CASE("V2 dot-product: libor_pathwise") {
    ::aad::verify::v2(spec_1, case_1::f, case_1::adj);
    ::aad::verify::v2(spec_4, case_4::f, case_4::adj);
    ::aad::verify::v2(spec_40, case_40::f, case_40::adj);
}
TEST_CASE("V3 contract: libor_pathwise") {
    ::aad::verify::v3(spec_1, case_1::f, case_1::adj);
    ::aad::verify::v3(spec_4, case_4::f, case_4::adj);
    ::aad::verify::v3(spec_40, case_40::f, case_40::adj);
}
