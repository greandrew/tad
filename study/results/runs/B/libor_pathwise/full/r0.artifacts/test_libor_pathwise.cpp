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

// libor_pathwise<Nmat>(L0[Nmat+40], lam[Nmat+39], Z[Nmat]): the differentiated arguments are L0 and lam, flattened
// in that order (N = 2 Nmat + 79); Z (the path's normals) is R7 and fixed: Box-Muller on a fixed seed.
// Kinks: the 15 swaption exercise tests V_k > 0. Random domain: L0 in [0.03, 0.07], lam in [0.15, 0.25] (the paper's
// L0 = 0.05, lam = 0.2 in the middle). Hand-chosen points: the paper's flat case (0.05, 0.2), a high-rate case
// (0.07, 0.2) and a low-rate, low-vol case (0.03, 0.1) in the V1 and V2/V3 lists; on the kink (V2/V3 only):
// L0 = 0.05, lam = 0 flat, where exp(0) = 1 leaves every rate unchanged, so V_k = 0 exactly for the five swaptions
// struck at 0.05 (else arm taken).
// Cases: Nmat = 40 (the paper's test case, 80 rates) and Nmat = 1 (one step, the shortest loop).

namespace {

std::array<double, 40> libor_normals() {
    std::mt19937_64 g(20050515ull);
    std::array<double, 40> z{};
    for (double& v : z) {
        const double u1 = 1.0 - aad::verify::u01(g), u2 = aad::verify::u01(g);
        v = std::sqrt(-2.0 * std::log(u1)) * std::cos(6.283185307179586 * u2);
    }
    return z;
}
const std::array<double, 40> libor_Z = libor_normals();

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
        for (int j = 0; j < Nmat; ++j) Z[j] = S(libor_Z[std::size_t(j)]);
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
        for (int j = 0; j < Nmat; ++j) Z[j] = libor_Z[std::size_t(j)];
        libor_pathwise_adj<Nmat>(L0, lam, Z, *p[N]);
        n = 0;
        for (auto& v : L0) *p[n++] = v;
        for (auto& v : lam) *p[n++] = v;
    };

    static std::array<double, N> flat(double l0, double vol) {
        std::array<double, N> x{};
        for (std::size_t i = 0; i < N; ++i) x[i] = i < std::size_t(NL) ? l0 : vol;
        return x;
    }

    static aad::verify::spec<N> make_spec(const char* name) {
        aad::verify::spec<N> s{name, {}, {}, {}};
        for (std::size_t i = 0; i < N; ++i) s.domain[i] = i < std::size_t(NL) ? aad::verify::range{0.03, 0.07}
                                                                            : aad::verify::range{0.15, 0.25};
        s.v1_points = {flat(0.05, 0.2), flat(0.07, 0.2), flat(0.03, 0.1)};
        s.v23_points = {flat(0.05, 0.2), flat(0.07, 0.2), flat(0.03, 0.1), flat(0.05, 0.0)};
        return s;
    }
};

using case_40 = libor_case<40>;
using case_1 = libor_case<1>;
const auto spec_40 = case_40::make_spec("libor_pathwise Nmat=40");
const auto spec_1 = case_1::make_spec("libor_pathwise Nmat=1");

}  // namespace

TEST_CASE("V1 finite difference: libor_pathwise") {
    ::aad::verify::v1(spec_40, case_40::f, case_40::adj);
    ::aad::verify::v1(spec_1, case_1::f, case_1::adj);
}
TEST_CASE("V2 dot-product: libor_pathwise") {
    ::aad::verify::v2(spec_40, case_40::f, case_40::adj);
    ::aad::verify::v2(spec_1, case_1::f, case_1::adj);
}
TEST_CASE("V3 contract: libor_pathwise") {
    ::aad::verify::v3(spec_40, case_40::f, case_40::adj);
    ::aad::verify::v3(spec_1, case_1::f, case_1::adj);
}
