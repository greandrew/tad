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

// libor_pathwise<Nmat>(L0[Nmat+40], lam[Nmat+39], Z[Nmat]): the differentiated arguments are the two arrays, flattened
// in the order L0, lam (N = 2 Nmat + 79); Z (the path's normals) is R7 and fixed per case (Box-Muller on a seeded
// generator). Domains: L0 in [0.03, 0.07], lam in [0.1, 0.3] (around the paper's L0 = 0.05, lam = 0.2).
// Kink: the exercise decision V_k > 0 of each of the 15 swaptions. h = eps^(1/3) * D is 4.2e-7 for L0 and 1.8e-6 for
// lam; |dV_k/dx_i| <= ~0.3, so 10h moves V_k by < 2e-6. The smallest |V_k| over the random and V1 points of every case
// was checked to be >= 4e-5 (twenty times that; Nmat = 4, random point 7).
// V1 hand points: the paper point (flat 0.05 / 0.2) and an upward-sloping curve with falling volatilities.
// V2/V3 hand points: the same two plus lam = 0, L0 = 0.05 flat, where the rates never move (exp(0) = 1 exactly), so the
// five strike-0.05 swaptions have V_k = 0 exactly (on the kink, not-taken arm).
// Cases: Nmat = 1 (smallest: one step, one iteration of the discount loop), Nmat = 4, Nmat = 40 (the paper's setting).

template <int Nmat>
struct libor_pathwise_case {
    static constexpr int NL = Nmat + 40;
    static constexpr int NV = Nmat + 39;
    static constexpr std::size_t N = std::size_t(NL + NV);

    static std::array<double, Nmat> normals(std::uint64_t seed) {
        std::mt19937_64 g(seed);
        std::array<double, Nmat> z{};
        for (double& v : z) {
            const double u1 = 1.0 - aad::verify::u01(g), u2 = aad::verify::u01(g);
            v = std::sqrt(-2.0 * std::log(u1)) * std::cos(6.283185307179586 * u2);
        }
        return z;
    }
    static inline const std::array<double, Nmat> z = normals(0x11b0u + std::uint64_t(Nmat));

    // Forward on double / dual<double> / long double: pack the flat arguments into the arrays, call.
    static constexpr auto f = [](auto... a) {
        static_assert(sizeof...(a) == N);
        using S = std::tuple_element_t<0, std::tuple<decltype(a)...>>;
        const std::array<S, N> all{a...};
        S L0[NL], lam[NV], Z[Nmat];
        std::size_t n = 0;
        for (auto& v : L0) v = all[n++];
        for (auto& v : lam) v = all[n++];
        for (int j = 0; j < Nmat; ++j) Z[j] = S(z[std::size_t(j)]);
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
        for (int j = 0; j < Nmat; ++j) Z[j] = z[std::size_t(j)];
        libor_pathwise_adj<Nmat>(L0, lam, Z, *p[N]);
        n = 0;
        for (auto& v : L0) *p[n++] = v;
        for (auto& v : lam) *p[n++] = v;
    };

    static std::array<double, N> flat(double l, double v) {
        std::array<double, N> p{};
        std::size_t n = 0;
        for (int i = 0; i < NL; ++i) p[n++] = l;
        for (int i = 0; i < NV; ++i) p[n++] = v;
        return p;
    }
    static std::array<double, N> sloped() {   // L0 from 0.035 rising by 0.0004 per period; lam from 0.25 falling
        std::array<double, N> p{};
        std::size_t n = 0;
        for (int i = 0; i < NL; ++i) p[n++] = 0.035 + 0.0004 * double(i);
        for (int i = 0; i < NV; ++i) p[n++] = 0.25 - 0.0015 * double(i);
        return p;
    }

    static aad::verify::spec<N> make_spec(const char* name) {
        aad::verify::spec<N> s{name, {}, {}, {}};
        std::size_t n = 0;
        for (int i = 0; i < NL; ++i) s.domain[n++] = {0.03, 0.07};   // L0
        for (int i = 0; i < NV; ++i) s.domain[n++] = {0.1, 0.3};     // lam
        s.v1_points.push_back(flat(0.05, 0.2));
        s.v1_points.push_back(sloped());
        s.v23_points.push_back(flat(0.05, 0.2));
        s.v23_points.push_back(sloped());
        s.v23_points.push_back(flat(0.05, 0.0));
        return s;
    }
};

using case_a = libor_pathwise_case<1>;
using case_b = libor_pathwise_case<4>;
using case_c = libor_pathwise_case<40>;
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
