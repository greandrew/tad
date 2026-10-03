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

// libor_pathwise<Nmat>(L0[N], lam[N-1], Z[Nmat]), N = Nmat + 40: the differentiated arguments L0 and lam are
// flattened in that order (2N - 1 of them); the path's normals Z are data (R7), fixed per case by a seeded
// Box-Muller draw and bound into the wrappers. Domains as the primal test: L0 in [0.02, 0.08], lam in [0.1, 0.3].
// Kinks: the 15 swaption exercise tests V_k > 0. V1 points (random and hand-chosen) were checked clear of them:
// h <= eps^(1/3) * 0.3 ~ 1.8e-6 and |dV_k/dx| <~ 10, so 10 h |dV_k/dx| <~ 1.8e-4; the smallest |V_k| over the V1
// points is 1.2e-3 (Nmat = 4), 5.1e-4 (Nmat = 1), 1.0e-2 (Nmat = 40). The random points take both arms (Nmat = 1:
// 6 to 12 of the 15 swaptions pay).
// Hand-chosen points: the paper's test case (L0 = 5 % flat, lam = 0.2 flat; V1 and V2/V3); on the kink (V2/V3 only):
// L0 = 5 % flat with lam = 0, where the rates never move (exp(0) = 1 exactly) and the five 5 % swaptions are worth
// exactly V_k = 0, the branch not taken; out of the money (L0 = 2 % flat, lam = 0.1: no swaption pays, zero
// gradient) and in the money (L0 = 8 % flat, lam = 0.1: all 15 pay), checked for every case.
// Cases: Nmat = 4 (the primal test's case), Nmat = 1 (one step: the shortest path loop), Nmat = 40 (the paper's
// 10-year expiry, N = 80).

namespace {

template <std::size_t K>
std::array<double, K> normals(std::uint64_t seed) {   // Box-Muller on the verify generator
    std::mt19937_64 g(seed);
    std::array<double, K> z{};
    for (double& v : z) {
        const double u1 = 1.0 - aad::verify::u01(g), u2 = aad::verify::u01(g);
        v = std::sqrt(-2.0 * std::log(u1)) * std::cos(6.283185307179586 * u2);
    }
    return z;
}

template <int Nmat>
struct libor_case {
    static constexpr int N = Nmat + 40;
    static constexpr std::size_t A = std::size_t(2 * N - 1);
    static inline const std::array<double, Nmat> Z = normals<Nmat>(0x11b0 + Nmat);

    // Forward on double / long double / dual: unpack the flat arguments into L0, lam; Z converted to S.
    static constexpr auto f = [](auto... a) {
        static_assert(sizeof...(a) == A);
        using S = std::tuple_element_t<0, std::tuple<decltype(a)...>>;
        const std::array<S, A> all{a...};
        S L0[N], lam[N - 1], z[Nmat];
        for (int i = 0; i < N; ++i) L0[i] = all[std::size_t(i)];
        for (int i = 0; i < N - 1; ++i) lam[i] = all[std::size_t(N + i)];
        for (int n = 0; n < Nmat; ++n) z[n] = S(Z[std::size_t(n)]);
        return libor_pathwise<Nmat>(L0, lam, z);
    };

    // Adjoint: the same packing on ad<double> (struct copies carry .v and .a both ways; test code only).
    static constexpr auto adj = [](auto&... a) {
        static_assert(sizeof...(a) == A + 1);
        aad::ad<double>* p[] = {&a...};
        aad::ad<double> L0[N], lam[N - 1];
        double z[Nmat];
        for (int i = 0; i < N; ++i) L0[i] = *p[i];
        for (int i = 0; i < N - 1; ++i) lam[i] = *p[N + i];
        for (int n = 0; n < Nmat; ++n) z[n] = Z[std::size_t(n)];
        libor_pathwise_adj<Nmat>(L0, lam, z, *p[A]);
        for (int i = 0; i < N; ++i) *p[i] = L0[i];
        for (int i = 0; i < N - 1; ++i) *p[N + i] = lam[i];
    };

    static std::array<double, A> flat(double l, double v) {
        std::array<double, A> x{};
        for (int i = 0; i < N; ++i) x[std::size_t(i)] = l;
        for (int i = 0; i < N - 1; ++i) x[std::size_t(N + i)] = v;
        return x;
    }

    static aad::verify::spec<A> make_spec(const char* name) {
        aad::verify::spec<A> s{name, {}, {}, {}};
        for (int i = 0; i < N; ++i) s.domain[i] = {0.02, 0.08};
        for (int i = 0; i < N - 1; ++i) s.domain[N + i] = {0.1, 0.3};
        s.v1_points = {flat(0.05, 0.2), flat(0.02, 0.1), flat(0.08, 0.1)};
        s.v23_points = {flat(0.05, 0.2), flat(0.05, 0.0), flat(0.02, 0.1), flat(0.08, 0.1)};
        return s;
    }
};

using case4 = libor_case<4>;
using case1 = libor_case<1>;
using case40 = libor_case<40>;
const auto spec4 = case4::make_spec("libor_pathwise Nmat=4");
const auto spec1 = case1::make_spec("libor_pathwise Nmat=1");
const auto spec40 = case40::make_spec("libor_pathwise Nmat=40");

}  // namespace

TEST_CASE("V1 finite difference: libor_pathwise") {
    ::aad::verify::v1(spec4, case4::f, case4::adj);
    ::aad::verify::v1(spec1, case1::f, case1::adj);
    ::aad::verify::v1(spec40, case40::f, case40::adj);
}
TEST_CASE("V2 dot-product: libor_pathwise") {
    ::aad::verify::v2(spec4, case4::f, case4::adj);
    ::aad::verify::v2(spec1, case1::f, case1::adj);
    ::aad::verify::v2(spec40, case40::f, case40::adj);
}
TEST_CASE("V3 contract: libor_pathwise") {
    ::aad::verify::v3(spec4, case4::f, case4::adj);
    ::aad::verify::v3(spec1, case1::f, case1::adj);
    ::aad::verify::v3(spec40, case40::f, case40::adj);
}
