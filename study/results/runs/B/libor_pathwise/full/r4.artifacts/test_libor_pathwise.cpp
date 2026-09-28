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

// libor_pathwise<Nmat>(L0[N], lam[N-1], Z[Nmat]), N = Nmat + 40: the differentiated arguments are L0 and lam,
// flattened (driver arguments 0 .. N-1 are L0, N .. 2N-2 are lam). Z is path data, not differentiated (R7), so it
// is not a driver argument (V1 would difference it): it is a fixed standard-normal path per case (Box-Muller on the
// verify generator, seed = Nmat for Nmat = 1, 4; 41 for Nmat = 40), passed as S(z) / plain T.
// Kinks: the swaption select V_k > 0 (15 of them). Domains L0 in [0.03, 0.07], lam in [0.1, 0.3] (Nmat 1, 4) and the
// paper's neighbourhood L0 in [0.045, 0.055], lam in [0.15, 0.25] (Nmat 40) put strikes 0.045-0.055 among the
// expiry rates, so the random points exercise both arms (checked for these seeds: min |V_k| >= 1e-5 and no V_k
// changes sign at x +- 10 h_i for any component i, h_i = eps^(1/3) * max(|x_i|, D_i)).
// V1 hand points (same check): the paper's flat case L0 = 0.05, lam = 0.2; L0 = 0.08 (all 15 in the money on
// these paths); L0 = 0.03 (none in the money on these paths, payoff 0).
// V2/V3 kink point: lam = 0 makes every exponent exactly 0, so L stays at L0 = 0.05 exactly and the three
// strike-0.05 swaptions sit exactly on V_k = 0 (else arm); strike 0.045 is in the money, 0.055 out.
// Cases: Nmat = 1 (smallest: one step, one discount factor), 4, 40 (the paper's size).

template <int Nmat>
struct libor_case {
    static constexpr int NL = Nmat + 40;                          // rates
    static constexpr std::size_t NA = std::size_t(2 * NL - 1);    // L0 and lam, flattened

    static std::array<double, Nmat> normals(std::uint64_t seed) {
        std::mt19937_64 g(seed);
        std::array<double, Nmat> z{};
        for (double& v : z) {
            const double u1 = 1.0 - aad::verify::u01(g), u2 = aad::verify::u01(g);
            v = std::sqrt(-2.0 * std::log(u1)) * std::cos(6.283185307179586 * u2);
        }
        return z;
    }
    static inline std::array<double, Nmat> Z = normals(Nmat == 40 ? 41 : Nmat);

    // Forward on double / dual / long double: pack the flat arguments into the arrays, Z as S(z), call.
    static constexpr auto f = [](auto... a) {
        static_assert(sizeof...(a) == NA);
        using S = std::tuple_element_t<0, std::tuple<decltype(a)...>>;
        const std::array<S, NA> all{a...};
        S L0[NL];
        S lam[NL - 1];
        S z[Nmat];
        for (int i = 0; i < NL; ++i) L0[i] = all[std::size_t(i)];
        for (int i = 0; i < NL - 1; ++i) lam[i] = all[std::size_t(NL + i)];
        for (int n = 0; n < Nmat; ++n) z[n] = S(Z[std::size_t(n)]);
        return libor_pathwise<Nmat>(L0, lam, z);
    };

    // Adjoint: the same packing on ad<double> (struct copies carry .v and .a both ways; test code only).
    static constexpr auto adj = [](auto&... a) {
        static_assert(sizeof...(a) == NA + 1);
        aad::ad<double>* p[] = {&a...};
        aad::ad<double> L0[NL];
        aad::ad<double> lam[NL - 1];
        double z[Nmat];
        for (int i = 0; i < NL; ++i) L0[i] = *p[i];
        for (int i = 0; i < NL - 1; ++i) lam[i] = *p[NL + i];
        for (int n = 0; n < Nmat; ++n) z[n] = Z[std::size_t(n)];
        libor_pathwise_adj<Nmat>(L0, lam, z, *p[NA]);
        for (int i = 0; i < NL; ++i) *p[i] = L0[i];
        for (int i = 0; i < NL - 1; ++i) *p[NL + i] = lam[i];
    };

    static std::array<double, NA> flat(double l0, double lm) {
        std::array<double, NA> x{};
        for (std::size_t i = 0; i < NA; ++i) x[i] = i < std::size_t(NL) ? l0 : lm;
        return x;
    }

    static aad::verify::spec<NA> make_spec(const char* name, aad::verify::range dL, aad::verify::range dlam) {
        aad::verify::spec<NA> s{name, {}, {}, {}};
        for (std::size_t i = 0; i < NA; ++i) s.domain[i] = i < std::size_t(NL) ? dL : dlam;
        s.v1_points = {flat(0.05, 0.2), flat(0.08, 0.2), flat(0.03, 0.2)};
        s.v23_points = {flat(0.05, 0.2), flat(0.08, 0.2), flat(0.03, 0.2), flat(0.05, 0.0)};
        return s;
    }
};

using case_1 = libor_case<1>;
using case_4 = libor_case<4>;
using case_40 = libor_case<40>;
static const auto spec_1 = case_1::make_spec("libor_pathwise Nmat1", {0.03, 0.07}, {0.1, 0.3});
static const auto spec_4 = case_4::make_spec("libor_pathwise Nmat4", {0.03, 0.07}, {0.1, 0.3});
static const auto spec_40 = case_40::make_spec("libor_pathwise Nmat40", {0.045, 0.055}, {0.15, 0.25});

TEST_CASE("V1 finite difference: libor_pathwise") {
    ::aad::verify::v1(spec_1, case_1::f, case_1::adj);
    ::aad::verify::v1(spec_4, case_4::f, case_4::adj);
    ::aad::verify::v1(spec_40, case_40::f, case_40::adj);
}
TEST_CASE("V2 dot-product: libor_pathwise") {
    ::aad::verify::v2(spec_1, case_1::f, case_1::adj);
    ::aad::verify::v2(spec_4, case_4::f, case_4::adj);
    ::aad::verify::v2(spec_40, case_40::f, case_40::adj);
}
TEST_CASE("V3 contract: libor_pathwise") {
    ::aad::verify::v3(spec_1, case_1::f, case_1::adj);
    ::aad::verify::v3(spec_4, case_4::f, case_4::adj);
    ::aad::verify::v3(spec_40, case_40::f, case_40::adj);
}
