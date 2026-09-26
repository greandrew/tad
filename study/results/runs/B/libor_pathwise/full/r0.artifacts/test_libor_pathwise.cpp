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
// that order (N = 2 Nmat + 79); Z (the path's normals) is R7 and fixed per case.
// Kinks: the 15 source-level branches V_k > 0. Every V1 point keeps each V_k far from 0 (>> 10h * |dV_k/dx_i| ~ 1.5e-5,
// h <= eps^(1/3) * 0.25 ~ 1.5e-6); min |V_k| over the V1 points, computed when the test was written:
//  "paper"  Nmat = 40 (the paper's case), Z mostly positive (mean 0.3): rates at expiry 0.12 - 0.19, every swaption in
//           the money at every point with lam > 0, min |V_k| = 6.4e-2; at the lam = 0 hand point strike 0.055 is out,
//           min |V_k| = 4.8e-4.
//  "mixed"  Nmat = 4, small Z, L0 in [0.0515, 0.0535]: strikes 0.045 / 0.05 in the money, 0.055 out at the random
//           points, min |V_k| = 1.2e-3; the hand points give all out (L0 = 0.04), all in (L0 = 0.06) and only strike
//           0.045 in (L0 = 0.05, lam = 0.2), min |V_k| = 4.8e-4.
// Hand-chosen points. V1: flat L0 = 0.05, lam = 0.2 (the paper's test case); flat L0 = 0.04 and 0.06 with lam = 0.2;
// lam = 0 with flat L0 = 0.0505 (strike 0.05 in the money by 5e-4 in rate). V2/V3 exactly on a kink: lam = 0 makes
// every exp factor exp(0) = 1, so flat L0 = 0.05 (or 0.045) gives V_k == 0 exactly for strike 0.05 (or 0.045), and
// the recorded branch is the else arm.

constexpr double z_paper(int n) { return 0.3 + 0.25 * double((n * 7) % 5 - 2); }   // in [-0.2, 0.8], mean 0.3
constexpr double z_mixed(int n) { return 0.1 * double((n * 3) % 5 - 2); }          // in [-0.2, 0.2]

template <int Nmat, double (*zf)(int)>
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
        for (auto& v : L0) v = all[n++];
        for (auto& v : lam) v = all[n++];
        for (int j = 0; j < Nmat; ++j) Z[j] = S(zf(j));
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
        for (int j = 0; j < Nmat; ++j) Z[j] = zf(j);
        libor_pathwise_adj<Nmat>(L0, lam, Z, *p[N]);
        n = 0;
        for (auto& v : L0) *p[n++] = v;
        for (auto& v : lam) *p[n++] = v;
    };

    static std::array<double, N> flat(double l0, double lam) {
        std::array<double, N> p{};
        std::size_t n = 0;
        for (int i = 0; i < NL; ++i) p[n++] = l0;
        for (int i = 0; i < NV; ++i) p[n++] = lam;
        return p;
    }

    static aad::verify::spec<N> make_spec(const char* name, double l0_lo, double l0_hi) {
        aad::verify::spec<N> s{name, {}, {}, {}};
        std::size_t n = 0;
        for (int i = 0; i < NL; ++i) s.domain[n++] = {l0_lo, l0_hi};   // L0
        for (int i = 0; i < NV; ++i) s.domain[n++] = {0.15, 0.25};     // lam
        s.v1_points.push_back(flat(0.05, 0.2));
        s.v1_points.push_back(flat(0.04, 0.2));
        s.v1_points.push_back(flat(0.06, 0.2));
        s.v1_points.push_back(flat(0.0505, 0.0));
        s.v23_points.push_back(flat(0.05, 0.2));
        s.v23_points.push_back(flat(0.05, 0.0));
        s.v23_points.push_back(flat(0.045, 0.0));
        return s;
    }
};

using case_paper = libor_case<40, z_paper>;
using case_mixed = libor_case<4, z_mixed>;
static const auto spec_paper = case_paper::make_spec("libor_pathwise Nmat40 paper", 0.04, 0.06);
static const auto spec_mixed = case_mixed::make_spec("libor_pathwise Nmat4 mixed", 0.0515, 0.0535);

TEST_CASE("V1 finite difference: libor_pathwise") {
    ::aad::verify::v1(spec_paper, case_paper::f, case_paper::adj);
    ::aad::verify::v1(spec_mixed, case_mixed::f, case_mixed::adj);
}
TEST_CASE("V2 dot-product: libor_pathwise") {
    ::aad::verify::v2(spec_paper, case_paper::f, case_paper::adj);
    ::aad::verify::v2(spec_mixed, case_mixed::f, case_mixed::adj);
}
TEST_CASE("V3 contract: libor_pathwise") {
    ::aad::verify::v3(spec_paper, case_paper::f, case_paper::adj);
    ::aad::verify::v3(spec_mixed, case_mixed::f, case_mixed::adj);
}
