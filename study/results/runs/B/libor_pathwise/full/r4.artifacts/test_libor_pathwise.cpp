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
// that order (N = 2 Nmat + 79); Z (the path's normals) is R7 and fixed per case by libor_z below.
// Kinks: the 15 source-level branches V_k > 0 (swaption k in the money). Random points: L0_i in [0.04, 0.06],
// lam_i in [0.15, 0.25] (around the paper's L0 = 0.05, lambda = 0.2). V1 needs every V_k at >= 10h from 0; checked
// once for these seeds, domains and Z with a copy of the forward (a diagnostic run, not kept): the minimum over the V1
// points and k of |V_k| / max_i |V_k(x +- h_i e_i) - V_k(x)| is 2.5e3 (Nmat 1), 7.8e3 (Nmat 4) and 2.4e3 (Nmat 40),
// so no FD step comes near a kink. Hand-chosen points (V1 and V2/V3): the paper case (L0 = 0.05, lambda = 0.2 flat;
// mixed arms, 5/5/3 of 15 in the money), all out of the money (L0 = 0.03 flat: every b[k] false, payoff and gradient
// 0) and all in the money (L0 = 0.07 flat: every b[k] true). No point sits exactly on V_k = 0: that needs a root of
// the path, which has no closed form.
// Cases: Nmat = 1 (one time step), Nmat = 4, Nmat = 40 (the paper's portfolio setting).

constexpr double libor_z(int n) { return double((n * 37 + 11) % 23) / 11.0 - 1.0; }   // in [-1, 1]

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

    static std::array<double, N> flat(double L, double v) {
        std::array<double, N> p{};
        std::size_t n = 0;
        for (int i = 0; i < NL; ++i) p[n++] = L;
        for (int i = 0; i < NV; ++i) p[n++] = v;
        return p;
    }

    static aad::verify::spec<N> make_spec(const char* name) {
        aad::verify::spec<N> s{name, {}, {}, {}};
        std::size_t n = 0;
        for (int i = 0; i < NL; ++i) s.domain[n++] = {0.04, 0.06};   // L0
        for (int i = 0; i < NV; ++i) s.domain[n++] = {0.15, 0.25};   // lam
        s.v1_points = {flat(0.05, 0.2), flat(0.03, 0.2), flat(0.07, 0.2)};
        s.v23_points = {flat(0.05, 0.2), flat(0.03, 0.2), flat(0.07, 0.2)};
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
