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

// libor_pathwise<Nmat>(L0[Nmat+40], lam[Nmat+39], Z[Nmat]): the differentiated arguments are L0 then lam, flattened
// (N = 2 Nmat + 79); Z (the path's normal increments) is R7 data, fixed per step by libor_z.
// Domain: L0 in [0.03, 0.07] (around the strikes 0.045 / 0.05 / 0.055), lam in [0.1, 0.3] (the paper's 0.2 flat).
// Kinks: V_k = 0 for each of the 15 swaptions (the source-level branch b[k]). V1 points (random and hand-chosen) keep
// every b[k] unchanged at x +- 10 h_i for every component i (checked by a long-double scan at derivation time; the
// random points have 3-15 of the 15 swaptions in the money, so both arms run). Hand-chosen points: flat curves (L0 = c, lam = s)
// at the paper's test case (0.05, 0.2), mostly out of the money (0.035, 0.15) and all in the money (0.065, 0.25) for
// V1 and V2/V3; for V2/V3 only, a flat curve at lam = 0.2 whose level puts the first swaption (k = 0, 1 year,
// strike 0.045) on its kink V_0 = 0 (level from a long-double bisection).
// Cases: Nmat = 1 (one step), Nmat = 8, Nmat = 40 (the paper's 10-year expiry, N = 80 rates).

constexpr double libor_z(int n) { return 0.3 * double((7 * n + 3) % 11 - 5); }   // in [-1.5, 1.5]

template <int Nmat>
struct libor_case {
    static constexpr int NL = Nmat + 40;
    static constexpr int NV = Nmat + 39;
    static constexpr std::size_t N = std::size_t(NL + NV);

    // Forward on double / dual<double> / long double: pack the flat arguments into the arrays, call.
    static constexpr auto f = [](auto... a) {
        static_assert(sizeof...(a) == N);
        using S = std::tuple_element_t<0, std::tuple<decltype(a)...>>;
        const std::array<S, N> all{a...};
        S L0[NL], lam[NV], Z[Nmat];
        std::size_t n = 0;
        for (auto& v : L0) v = all[n++];
        for (auto& v : lam) v = all[n++];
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
        for (auto& v : L0) v = *p[n++];
        for (auto& v : lam) v = *p[n++];
        for (int j = 0; j < Nmat; ++j) Z[j] = libor_z(j);
        libor_pathwise_adj<Nmat>(L0, lam, Z, *p[N]);
        n = 0;
        for (auto& v : L0) *p[n++] = v;
        for (auto& v : lam) *p[n++] = v;
    };

    static std::array<double, N> flat(double c, double s) {
        std::array<double, N> p{};
        for (std::size_t i = 0; i < N; ++i) p[i] = (int(i) < NL) ? c : s;
        return p;
    }

    static aad::verify::spec<N> make_spec(const char* name, double kink_level) {
        aad::verify::spec<N> s{name, {}, {}, {}};
        for (std::size_t i = 0; i < N; ++i) s.domain[i] = (int(i) < NL) ? aad::verify::range{0.03, 0.07} : aad::verify::range{0.1, 0.3};
        for (const auto& p : {flat(0.05, 0.2), flat(0.035, 0.15), flat(0.065, 0.25)}) {
            s.v1_points.push_back(p);
            s.v23_points.push_back(p);
        }
        s.v23_points.push_back(flat(kink_level, 0.2));
        return s;
    }
};

using case_a = libor_case<1>;
using case_b = libor_case<8>;
using case_c = libor_case<40>;
static const auto spec_a = case_a::make_spec("libor_pathwise Nmat1", 0.048007999245465678);
static const auto spec_b = case_b::make_spec("libor_pathwise Nmat8", 0.041329031755836763);
static const auto spec_c = case_c::make_spec("libor_pathwise Nmat40", 0.047914958631307805);

TEST_CASE("V1 finite difference: libor_pathwise") {
    ::aad::verify::v1(spec_a, case_a::f, case_a::adj);
    ::aad::verify::v1(spec_b, case_b::f, case_b::adj);
    ::aad::verify::v1(spec_c, case_c::f, case_c::adj);
}
TEST_CASE("V2 dot-product: libor_pathwise") {
    ::aad::verify::v2(spec_a, case_a::f, case_a::adj);
    ::aad::verify::v2(spec_b, case_b::f, case_b::adj);
    ::aad::verify::v2(spec_c, case_c::f, case_c::adj);
}
TEST_CASE("V3 contract: libor_pathwise") {
    ::aad::verify::v3(spec_a, case_a::f, case_a::adj);
    ::aad::verify::v3(spec_b, case_b::f, case_b::adj);
    ::aad::verify::v3(spec_c, case_c::f, case_c::adj);
}
