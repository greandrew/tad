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

// libor_pathwise<Nmat>(L0[Nmat+40], lam[Nmat+39], Z[Nmat]): the differentiated arguments are L0 and lam, flattened in
// that order (N = 2 Nmat + 79 arguments); Z (the path's normals) is R7 and fixed per case: Box-Muller on a seeded
// mt19937_64 (seed 20051), the same 40 values for every case (the first Nmat are used).
// Domain: L0 in [0.03, 0.07] (rates around the strikes 0.045 / 0.05 / 0.055), lam in [0.1, 0.3] (paper: 0.2 flat).
// Kink: the source-level branch V_k > 0 for each of the 15 swaptions. V1 steps: h(L0) = eps^(1/3) * 0.07 ~ 4.3e-7,
// h(lam) = eps^(1/3) * 0.3 ~ 1.8e-6; one step moves V_k by O(delta * h) ~ 1e-7, so 10h is |V_k| >~ 1e-6, while
// random-point V_k are O(1e-2) (0.25 * len * |L - K|).
// Hand points (all flat): "paper" L0 = 0.05, lam = 0.2 (V1, V2/V3); "lam0 up/down" lam = 0, L0 = 0.0502 / 0.0498: with
// lam = 0 the exponent is exactly 0 so L stays L0, and the strike-0.05 swaptions sit at V = +-0.25 * sum B * 2e-4,
// |V| >= 2e-4 >> 10h (V1, V2/V3; taken resp. else arm for strike 0.05, taken for 0.045, else for 0.055); "all OTM"
// L0 = 0.02 and "all ITM" L0 = 0.08, lam = 0.2 (V1, V2/V3; one arm for every k). V2/V3 only: "on kink" lam = 0,
// L0 = 0.05, where V_k == 0 exactly for the five strike-0.05 swaptions (predicate false, else arm).
// Cases: Nmat = 40 (the paper's portfolio, 80 rates), Nmat = 4, and Nmat = 1 (one step, smallest instantiation).

inline std::array<double, 40> libor_normals() {
    std::mt19937_64 g(20051);
    std::array<double, 40> z{};
    for (double& v : z) {
        const double u1 = 1.0 - aad::verify::u01(g), u2 = aad::verify::u01(g);
        v = std::sqrt(-2.0 * std::log(u1)) * std::cos(6.283185307179586 * u2);
    }
    return z;
}
static const std::array<double, 40> libor_Z = libor_normals();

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
        for (int i = 0; i < Nmat; ++i) Z[i] = S(libor_Z[std::size_t(i)]);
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
        for (int i = 0; i < Nmat; ++i) Z[i] = libor_Z[std::size_t(i)];
        libor_pathwise_adj<Nmat>(L0, lam, Z, *p[N]);
        n = 0;
        for (auto& v : L0) *p[n++] = v;
        for (auto& v : lam) *p[n++] = v;
    };

    static std::array<double, N> flat(double l0, double vol) {
        std::array<double, N> p{};
        for (int i = 0; i < NL; ++i) p[std::size_t(i)] = l0;
        for (int i = 0; i < NV; ++i) p[std::size_t(NL + i)] = vol;
        return p;
    }

    static aad::verify::spec<N> make_spec(const char* name) {
        aad::verify::spec<N> s{name, {}, {}, {}};
        for (int i = 0; i < NL; ++i) s.domain[i] = {0.03, 0.07};   // L0
        for (int i = 0; i < NV; ++i) s.domain[NL + i] = {0.1, 0.3};  // lam
        const std::array<double, N> clear[] = {flat(0.05, 0.2), flat(0.0502, 0.0), flat(0.0498, 0.0),
                                               flat(0.02, 0.2), flat(0.08, 0.2)};
        for (const auto& x : clear) {
            s.v1_points.push_back(x);
            s.v23_points.push_back(x);
        }
        s.v23_points.push_back(flat(0.05, 0.0));   // on the kink: V_k == 0 exactly for strike 0.05
        return s;
    }
};

using case_a = libor_pathwise_case<40>;
using case_b = libor_pathwise_case<4>;
using case_c = libor_pathwise_case<1>;
static const auto spec_a = case_a::make_spec("libor_pathwise Nmat40");
static const auto spec_b = case_b::make_spec("libor_pathwise Nmat4");
static const auto spec_c = case_c::make_spec("libor_pathwise Nmat1");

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
