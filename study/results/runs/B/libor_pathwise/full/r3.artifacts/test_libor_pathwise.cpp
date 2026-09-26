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

// libor_pathwise<Nmat>(L0[Nmat + 40], lam[Nmat + 39], Z[Nmat]): the differentiated arguments are L0 then lam, flattened
// (N = 2 Nmat + 79); Z (the path's normal increments) is R7 and fixed per case.
// Domain: L0 in [0.03, 0.07] (1 + delta L > 0), lam in [0.05, 0.3]. The strikes 0.045 / 0.05 / 0.055 sit inside the
// rate range, so the random points exercise both arms of `V > 0` across the 15 swaptions.
// Kink: `V_k > 0`. With lam = 0 every exp argument is exactly 0, so the rates stay at L0; L0 = 0.05 flat then makes
// V_k exactly 0 for the five strike-0.05 swaptions (V2/V3 only, on the kink, else arm taken). V1 points: L0 = 0.05 +- 5e-4
// flat, lam = 0, so those five V_k are +- ~1e-4 .. 6e-4 (both arms), while a step h <= eps^(1/3) * 0.3 ~ 2e-6 in any
// argument moves V_k by <= ~1e-6 (>= 10h). The paper's point (L0 = 0.05, lam = 0.2 flat) is a V2/V3 point.
// Cases: Nmat = 1, 4 and 40 (the paper's expiry, 80 rates).

constexpr double libor_z(int n) { return 0.3 * double((n * 7) % 11 - 5); }   // in [-1.5, 1.5]

template <int Nmat>
struct libor_case {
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

    static std::array<double, N> flat(double l, double v) {
        std::array<double, N> p{};
        std::size_t n = 0;
        for (int i = 0; i < NL; ++i) p[n++] = l;
        for (int i = 0; i < NV; ++i) p[n++] = v;
        return p;
    }

    static aad::verify::spec<N> make_spec(const char* name) {
        aad::verify::spec<N> s{name, {}, {}, {}};
        std::size_t n = 0;
        for (int i = 0; i < NL; ++i) s.domain[n++] = {0.03, 0.07};   // L0
        for (int i = 0; i < NV; ++i) s.domain[n++] = {0.05, 0.3};    // lam
        s.v1_points.push_back(flat(0.05 + 5e-4, 0.0));
        s.v1_points.push_back(flat(0.05 - 5e-4, 0.0));
        s.v23_points.push_back(flat(0.05, 0.0));
        s.v23_points.push_back(flat(0.05, 0.2));
        return s;
    }
};

using case_a = libor_case<1>;
using case_b = libor_case<4>;
using case_c = libor_case<40>;
static const auto spec_a = case_a::make_spec("libor_pathwise Nmat1");
static const auto spec_b = case_b::make_spec("libor_pathwise Nmat4");
static const auto spec_c = case_c::make_spec("libor_pathwise Nmat40");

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
