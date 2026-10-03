// tests/adjoint/test_libor_pathwise.cpp — V1/V2/V3 for libor_pathwise (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/tierB/libor_pathwise.hpp"
#include "src/adjoint/libor_pathwise_adj.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <random>
#include <tuple>

// libor_pathwise<Nmat>(L0[Nmat+40], lam[Nmat+39], Z[Nmat]): the differentiated arguments are L0 then lam, flattened
// (2 Nmat + 79 scalars); Z is not differentiated and is fixed per case (one Box-Muller path, seeded).
// Kink: the exercise test V_k > 0 of each of the 15 swaptions. V1 points must sit clear of it: the guard test case
// below recomputes every V_k at every V1 point and at every FD stencil point and requires |V_k| to be at least 10x
// the change any single FD step causes in it (no sign flip over the stencil), and some swaption in the money.
// V2/V3 kink points: lam = 0 and a flat curve at a strike (5 % or 4.5 %) keep every rate exactly at the strike, so
// the three swaptions of that strike have V = 0 exactly (the else arm, on the kink).
// Cases: Nmat = 4 on a mixed curve (some swaptions in, some out of the money), Nmat = 4 on a high curve (more of
// them in the money), Nmat = 1 (shortest path loop), Nmat = 40 (the paper's 10-year expiry, 159 arguments, on the
// antithetic path: along the seeded one every swaption expires out of the money and the gradient is 0). The paper's
// point (L0 = 5 %, lam = 20 % flat) is in every case's V1 and V2/V3 lists.

namespace {

// One standard-normal path (Box-Muller on the verify generator, stdlib-independent).
std::array<double, 40> normals(std::uint64_t seed) {
    std::mt19937_64 g(seed);
    std::array<double, 40> z{};
    for (double& v : z) {
        const double u1 = 1.0 - aad::verify::u01(g), u2 = aad::verify::u01(g);
        v = std::sqrt(-2.0 * std::log(u1)) * std::cos(6.283185307179586 * u2);
    }
    return z;
}
const std::array<double, 40> k_Z = normals(20051115);

// Zsign = +1: the path k_Z; -1: its antithetic mirror -k_Z.
template <int Nmat, int Zsign>
struct libor_case {
    static double z(int n) { return Zsign * k_Z[std::size_t(n)]; }
    static constexpr int N = Nmat + 40;
    static constexpr std::size_t NA = std::size_t(2 * N - 1);   // L0[N], lam[N-1]

    // Forward on double / long double / dual<double>: pack the flat arguments into the arrays, call.
    static constexpr auto f = [](auto... a) {
        static_assert(sizeof...(a) == NA);
        using S = std::tuple_element_t<0, std::tuple<decltype(a)...>>;
        const std::array<S, NA> all{a...};
        S L0[N], lam[N - 1], Z[Nmat];
        for (int i = 0; i < N; ++i) L0[i] = all[std::size_t(i)];
        for (int i = 0; i < N - 1; ++i) lam[i] = all[std::size_t(N + i)];
        for (int n = 0; n < Nmat; ++n) Z[n] = S(z(n));
        return libor_pathwise<Nmat>(L0, lam, Z);
    };

    // Adjoint: the same packing on ad<double> (struct copies carry .v and .a both ways; test code only).
    static constexpr auto adj = [](auto&... a) {
        static_assert(sizeof...(a) == NA + 1);
        aad::ad<double>* p[] = {&a...};
        aad::ad<double> L0[N], lam[N - 1];
        double Z[Nmat];
        for (int i = 0; i < N; ++i) L0[i] = *p[i];
        for (int i = 0; i < N - 1; ++i) lam[i] = *p[N + i];
        for (int n = 0; n < Nmat; ++n) Z[n] = z(n);
        libor_pathwise_adj<Nmat>(L0, lam, Z, *p[NA]);
        for (int i = 0; i < N; ++i) *p[i] = L0[i];
        for (int i = 0; i < N - 1; ++i) *p[N + i] = lam[i];
    };

    static std::array<double, NA> flat(double L, double v) {
        std::array<double, NA> x{};
        for (int i = 0; i < N; ++i) x[std::size_t(i)] = L;
        for (int i = 0; i < N - 1; ++i) x[std::size_t(N + i)] = v;
        return x;
    }

    static aad::verify::spec<NA> make_spec(const char* name, aad::verify::range dL, aad::verify::range dlam) {
        aad::verify::spec<NA> s{name, {}, {}, {}};
        for (int i = 0; i < N; ++i) s.domain[i] = dL;
        for (int i = 0; i < N - 1; ++i) s.domain[N + i] = dlam;
        s.v1_points.push_back(flat(0.05, 0.2));     // the paper's case
        s.v23_points.push_back(flat(0.05, 0.2));
        s.v23_points.push_back(flat(0.05, 0.0));    // 5 % swaptions exactly at V = 0
        s.v23_points.push_back(flat(0.045, 0.0));   // 4.5 % swaptions exactly at V = 0
        return s;
    }

    // The 15 swap values V_k at x (the forward's path and swap values, recomputed in double; guard only).
    static std::array<double, 15> swap_values(const std::array<double, NA>& x) {
        const double d = 0.25, sqh = std::sqrt(d);
        double L[N], B[N + 1];
        for (int i = 0; i < N; ++i) L[i] = x[std::size_t(i)];
        for (int n = 0; n < Nmat; ++n) {
            double sum = 0;
            for (int i = n + 1; i < N; ++i) {
                const double v = x[std::size_t(N + i - n - 1)];
                sum += v * d * L[i] / (1 + d * L[i]);
                L[i] *= std::exp((v * sum - 0.5 * v * v) * d + v * sqh * z(n));
            }
        }
        B[Nmat] = 1;
        for (int j = Nmat; j < N; ++j) B[j + 1] = B[j] / (1 + d * L[j]);
        std::array<double, 15> V{};
        for (int k = 0; k < 15; ++k) {
            const int len = k < 3 ? 4 : k < 6 ? 8 : k < 9 ? 20 : k < 12 ? 28 : 40;
            const double K = k % 3 == 0 ? 0.045 : k % 3 == 1 ? 0.05 : 0.055;
            for (int i = Nmat; i < Nmat + len; ++i) V[std::size_t(k)] += d * B[i + 1] * (L[i] - K);
        }
        return V;
    }
    // Every V1 point: for every argument i and swaption k, |V_k(x)| >= 10 |V_k(x +- h_i) - V_k(x)| with h_i verify's
    // FD step (so V_k keeps its sign over the stencil with a 10x margin), and at least one swaption in the money
    // (otherwise the payoff and its gradient vanish identically and V1 would test nothing).
    static void check_kink_clear(const aad::verify::spec<NA>& s) {
        const auto pts = aad::verify::points(s, s.v1_points);
        double worst = 1e300;
        int min_itm = 15;
        for (std::size_t p = 0; p < pts.size(); ++p) {
            const auto V = swap_values(pts[p]);
            int itm = 0;
            for (double v : V) itm += v > 0;
            min_itm = std::min(min_itm, itm);
            double ratio = 1e300;
            for (std::size_t i = 0; i < NA; ++i) {
                const double h = aad::verify::fd_step(pts[p][i], s.domain[i]);
                for (double sgn : {-1.0, 1.0}) {
                    auto xs = pts[p];
                    xs[i] += sgn * h;
                    const auto Vs = swap_values(xs);
                    for (std::size_t k = 0; k < 15; ++k) {
                        ratio = std::min(ratio, std::fabs(V[k]) / std::fabs(Vs[k] - V[k]));
                    }
                }
            }
            worst = std::min(worst, ratio);
            INFO("V1 point " << p << " min |V_k| / |FD change of V_k| = " << ratio << ", in the money " << itm);
            CHECK(ratio >= 10.0);
            CHECK(itm > 0);
        }
        MESSAGE("kink guard " << doctest::String(s.name) << ": min |V_k| / |FD change| " << worst
                              << ", min swaptions in the money " << min_itm);
    }
};

using case4 = libor_case<4, 1>;
using case1 = libor_case<1, 1>;
using case40 = libor_case<40, -1>;   // along +k_Z every swaption expires out of the money (zero gradient)
const auto spec_mixed = case4::make_spec("libor_pathwise Nmat=4 mixed", {0.03, 0.07}, {0.1, 0.3});
const auto spec_itm = case4::make_spec("libor_pathwise Nmat=4 high curve", {0.065, 0.08}, {0.05, 0.15});
const auto spec_1 = case1::make_spec("libor_pathwise Nmat=1", {0.03, 0.07}, {0.1, 0.3});
const auto spec_40 = case40::make_spec("libor_pathwise Nmat=40", {0.03, 0.07}, {0.1, 0.3});

}  // namespace

TEST_CASE("kink guard: libor_pathwise V1 points clear of V_k = 0") {
    case4::check_kink_clear(spec_mixed);
    case4::check_kink_clear(spec_itm);
    case1::check_kink_clear(spec_1);
    case40::check_kink_clear(spec_40);
}
TEST_CASE("V1 finite difference: libor_pathwise") {
    ::aad::verify::v1(spec_mixed, case4::f, case4::adj);
    ::aad::verify::v1(spec_itm, case4::f, case4::adj);
    ::aad::verify::v1(spec_1, case1::f, case1::adj);
    ::aad::verify::v1(spec_40, case40::f, case40::adj);
}
TEST_CASE("V2 dot-product: libor_pathwise") {
    ::aad::verify::v2(spec_mixed, case4::f, case4::adj);
    ::aad::verify::v2(spec_itm, case4::f, case4::adj);
    ::aad::verify::v2(spec_1, case1::f, case1::adj);
    ::aad::verify::v2(spec_40, case40::f, case40::adj);
}
TEST_CASE("V3 contract: libor_pathwise") {
    ::aad::verify::v3(spec_mixed, case4::f, case4::adj);
    ::aad::verify::v3(spec_itm, case4::f, case4::adj);
    ::aad::verify::v3(spec_1, case1::f, case1::adj);
    ::aad::verify::v3(spec_40, case40::f, case40::adj);
}
