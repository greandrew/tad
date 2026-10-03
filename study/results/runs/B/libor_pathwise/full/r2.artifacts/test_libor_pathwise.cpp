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

// libor_pathwise<Nmat>(L0[Nmat+40], lam[Nmat+39], Z[Nmat]): the differentiated arguments are the two arrays,
// flattened in the order L0, lam (N = 2 Nmat + 79); Z (the path's normals) is R7 and fixed per case.
// Kink: the swaption exercise select V_k > 0, k = 0..14 (strikes 0.045 / 0.05 / 0.055 against rates ~ 0.03..0.07).
// Domains: L0 in [0.03, 0.07], lam in [0.1, 0.3] (10h ~ 4e-6 for L0 with |dV_k/dL0_i| <~ 1, ~ 2e-5 for lam with
// |dV_k/dlam_m| <~ 0.25, so 10h moves V_k by <~ 5e-6). Measured once over all V1 points of the three cases
// (random and hand-chosen): min_k |V_k| >= 7.8e-5, and every point has swaptions on both arms (1..15 in the money).
// V1 hand points: the paper's test case (L0 = 0.05 flat, lam = 0.2 flat) and L0 = 0.06, lam = 0.25.
// V2/V3 kink point: lam = 0 freezes every rate exactly (exp(0) = 1), and L0 = 0.05 then gives V_k = 0 exactly for the
// five strike-0.05 swaptions (the else arm is taken on the tie); plus the V1 hand points.
// Cases: Nmat = 1 (one step, the smallest instantiation), Nmat = 8, Nmat = 40 (the paper's size).

// Fixed normal draws, one per step (R7 input). Signs chosen so the running sum stays in [-1.8, 1.8]: the path's
// log-shift lam sqrt(h) sum Z stays within about +-0.2 up to the paper's 40 steps, so the rates stay near the strikes
// and both exercise arms occur (unbalanced draws drove every Nmat = 40 swaption out of the money, payoff 0).
constexpr double libor_z(int n) {
    constexpr double z[] = {0.4967, -0.1383, -0.6477, 1.5230, -0.2342, -0.2341, -1.5792, 0.7674, 0.4695, -0.5426,
                            0.4634, -0.4657, 0.2420, -1.9133, 1.7249, 0.5623, -1.0128, 0.3142, 0.9080, -1.4123,
                            1.4656, -0.2258, -0.0675, -1.4247, 0.5444, 0.1109, 1.1510, -0.3757, -0.6006, 0.2917,
                            -0.6017, 1.8523, -0.0135, -1.0577, -0.8225, 1.2208, -0.2089, -1.9597, 1.3282, 0.1969};
    return z[n % 40];
}

template <int Nmat>
struct libor_pathwise_case {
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

    static std::array<double, N> flat(double l0, double vol) {
        std::array<double, N> p{};
        std::size_t n = 0;
        for (int i = 0; i < NL; ++i) p[n++] = l0;
        for (int i = 0; i < NV; ++i) p[n++] = vol;
        return p;
    }

    static aad::verify::spec<N> make_spec(const char* name) {
        aad::verify::spec<N> s{name, {}, {}, {}};
        std::size_t n = 0;
        for (int i = 0; i < NL; ++i) s.domain[n++] = {0.03, 0.07};   // L0
        for (int i = 0; i < NV; ++i) s.domain[n++] = {0.1, 0.3};     // lam
        s.v1_points.push_back(flat(0.05, 0.2));
        s.v1_points.push_back(flat(0.06, 0.25));
        s.v23_points.push_back(flat(0.05, 0.2));
        s.v23_points.push_back(flat(0.06, 0.25));
        s.v23_points.push_back(flat(0.05, 0.0));
        return s;
    }
};

using case_a = libor_pathwise_case<1>;
using case_b = libor_pathwise_case<8>;
using case_c = libor_pathwise_case<40>;
static const auto spec_a = case_a::make_spec("libor_pathwise Nmat1");
static const auto spec_b = case_b::make_spec("libor_pathwise Nmat8");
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
