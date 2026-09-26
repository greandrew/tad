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

// libor_pathwise<Nmat>(L0[Nmat+40], lam[Nmat+39], Z[Nmat]): the differentiated arguments are the two arrays, flattened in
// the order L0, lam (2 Nmat + 79 arguments); Z (the path's normals) is R7 and fixed per case by libor_z. Cases: Nmat = 40
// (the paper's 10-year expiry) and Nmat = 1 (one step, shortest loop).
// Kinks: the 15 exercise decisions V_k > 0 (strikes 0.045 / 0.05 / 0.055). V1 points keep every |V_k| >> 10x its change
// under a +-h step (h ~ 6e-6 * domain magnitude moves any V_k by <~ 1e-7), by these hand bounds:
//  - lam = 0 leaves every rate exactly at L0 (exp(0) = 1), so with flat L0 the V_k signs are those of L0 - K:
//    L0 = 0.0525 (K = 0.045, 0.05 exercised, 0.055 not; |V_k| >= 0.25 * 4 * 0.9 * 0.0025 ~ 2e-3), L0 = 0.03 (none).
//  - Nmat = 1, Z0 = 0.3: the one step multiplies L_i by exp(lam Z0/2 + (lam S_i - lam^2/2)/4), S_i <= 40 * 0.25^2 * 0.07;
//    for lam in [0.15, 0.25] the factor is in [1.019, 1.05]. Random L0 in [0.056, 0.07] gives L_i >= 0.057 > 0.055 (all
//    exercised, |V_k| >= 9e-4); the paper point L0 = 0.05, lam = 0.2 gives L_i in [0.0513, 0.0516] (K = 0.045, 0.05
//    exercised, 0.055 not, |V_k| >= 1.2e-3); L0 = 0.03 gives L_i <= 0.032 (none exercised).
//  - Nmat = 40, Z_n = 0.8 (-1)^n: for the rates in the swaptions (40 steps, paired) the diffusion sum is >= -20 * 0.4 *
//    (0.22 - 0.18) = -0.32 and the drift >= -40 * 0.25 * 0.22^2 / 2 = -0.24, so random L0 in [0.12, 0.15], lam in
//    [0.18, 0.22] gives L_i >= 0.12 * exp(-0.56) = 0.068 > 0.055 (all exercised, |V_k| >= ~5e-4).
// V2/V3 only: the paper point for Nmat = 40 (mixed arms, no hand bound) and L0 = 0.05, lam = 0, exactly on the kink of the
// five K = 0.05 swaptions (V_k == 0, not exercised in either sweep or in f<dual>).

template <int Nmat>
constexpr double libor_z(int n) { return Nmat == 1 ? 0.3 : ((n % 2 == 0) ? 0.8 : -0.8); }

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
        for (auto& v : L0) v = all[n++];
        for (auto& v : lam) v = all[n++];
        for (int i = 0; i < Nmat; ++i) Z[i] = S(libor_z<Nmat>(i));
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
        for (int i = 0; i < Nmat; ++i) Z[i] = libor_z<Nmat>(i);
        libor_pathwise_adj<Nmat>(L0, lam, Z, *p[N]);
        n = 0;
        for (auto& v : L0) *p[n++] = v;
        for (auto& v : lam) *p[n++] = v;
    };

    static std::array<double, N> flat(double l, double v) {
        std::array<double, N> x{};
        for (int i = 0; i < NL; ++i) x[std::size_t(i)] = l;
        for (int i = 0; i < NV; ++i) x[std::size_t(NL + i)] = v;
        return x;
    }

    static aad::verify::spec<N> make_spec(const char* name, aad::verify::range l_dom, aad::verify::range v_dom,
                                          std::vector<std::array<double, N>> v1, std::vector<std::array<double, N>> v23) {
        aad::verify::spec<N> s{name, {}, {}, {}};
        for (int i = 0; i < NL; ++i) s.domain[i] = l_dom;
        for (int i = 0; i < NV; ++i) s.domain[NL + i] = v_dom;
        s.v1_points = v1;
        s.v23_points = v23;
        return s;
    }
};

using case_a = libor_pathwise_case<40>;
using case_b = libor_pathwise_case<1>;
static const auto spec_a = case_a::make_spec(
    "libor_pathwise Nmat40", {0.12, 0.15}, {0.18, 0.22},
    {case_a::flat(0.0525, 0.0), case_a::flat(0.03, 0.0)},
    {case_a::flat(0.0525, 0.0), case_a::flat(0.03, 0.0), case_a::flat(0.05, 0.2), case_a::flat(0.05, 0.0)});
static const auto spec_b = case_b::make_spec(
    "libor_pathwise Nmat1", {0.056, 0.07}, {0.15, 0.25},
    {case_b::flat(0.05, 0.2), case_b::flat(0.03, 0.2), case_b::flat(0.0525, 0.0)},
    {case_b::flat(0.05, 0.2), case_b::flat(0.03, 0.2), case_b::flat(0.0525, 0.0), case_b::flat(0.05, 0.0)});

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
