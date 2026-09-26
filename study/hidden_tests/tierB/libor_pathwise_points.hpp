// study/hidden_tests/tierB/libor_pathwise_points.hpp — hidden-test specs and pack for libor_pathwise.
// Flat inputs: [L0: Nmat+40][lam: Nmat+39]; Z is an R7 constant fixed per instantiation.
#pragma once
#include "hidden_common.hpp"
#include "src/forward/tierB/libor_pathwise.hpp"

namespace hidden {
template <int Nmat>
constexpr std::size_t libor_slots = 2 * (Nmat + 40) - 1;

template <int Nmat>
std::array<double, libor_slots<Nmat>> libor_flat(double L, double lam) {
    std::array<double, libor_slots<Nmat>> a{};
    for (std::size_t i = 0; i < a.size(); ++i) a[i] = i < std::size_t(Nmat + 40) ? L : lam;
    return a;
}
template <int Nmat>
std::array<double, libor_slots<Nmat>> libor_sloped() {   // upward-sloping curve, humped volatilities
    std::array<double, libor_slots<Nmat>> a{};
    constexpr int N = Nmat + 40;
    for (int i = 0; i < N; ++i) a[i] = 0.035 + 0.03 * i / (N - 1);
    for (int i = 0; i < N - 1; ++i) a[N + i] = 0.15 + 0.1 * std::sin(3.141592653589793 * i / (N - 1));
    return a;
}

template <int Nmat>
aad::verify::spec<libor_slots<Nmat>> libor_spec(const char* name) {
    aad::verify::spec<libor_slots<Nmat>> s{name, {}, {}, {}};
    for (std::size_t i = 0; i < libor_slots<Nmat>; ++i)
        s.domain[i] = i < std::size_t(Nmat + 40) ? aad::verify::range{0.02, 0.08} : aad::verify::range{0.1, 0.3};
    s.v1_points = {libor_flat<Nmat>(0.05, 0.2), libor_flat<Nmat>(0.08, 0.2), libor_sloped<Nmat>()};
    s.v23_points = {libor_flat<Nmat>(0.05, 0.2),     // the paper's case
                    libor_flat<Nmat>(0.05, 0.0),     // zero volatility: the 5 % swaptions sit on V = 0
                    libor_flat<Nmat>(0.08, 0.2),     // deep in the money
                    libor_flat<Nmat>(0.02, 0.2),     // deep out of the money
                    libor_sloped<Nmat>()};
    return s;
}
inline const auto libor_4 = libor_spec<4>("hidden:libor_pathwise<4>");
inline const auto libor_1 = libor_spec<1>("hidden:libor_pathwise<1>");
inline const auto libor_40 = libor_spec<40>("hidden:libor_pathwise<40>");
inline const std::array<double, 40> libor_Z = normals(20260925);

template <int Nmat>
struct libor_pack {
    static constexpr int N = Nmat + 40;
    static const double (&Z())[Nmat] { static double z[Nmat]; for (int n = 0; n < Nmat; ++n) z[n] = libor_Z[n]; return z; }
    template <class... A>
    static auto f(A... a) {
        using S = std::common_type_t<A...>;
        const S x[libor_slots<Nmat>] = {a...};
        S L0[N], lam[N - 1], Zs[Nmat];
        for (int i = 0; i < N; ++i) L0[i] = x[i];
        for (int i = 0; i < N - 1; ++i) lam[i] = x[N + i];
        for (int n = 0; n < Nmat; ++n) Zs[n] = S(Z()[n]);
        return libor_pathwise<Nmat>(L0, lam, Zs);
    }
    template <class... A>
    static void adj(A&... a) {   // libor_slots inputs, then the output
        aad::ad<double>* p[libor_slots<Nmat> + 1] = {&a...};
        aad::ad<double> L0[N], lam[N - 1];
        for (int i = 0; i < N; ++i) L0[i] = *p[i];
        for (int i = 0; i < N - 1; ++i) lam[i] = *p[N + i];
        libor_pathwise_adj(L0, lam, Z(), *p[libor_slots<Nmat>]);
        for (int i = 0; i < N; ++i) *p[i] = L0[i];
        for (int i = 0; i < N - 1; ++i) *p[N + i] = lam[i];
    }
};
}  // namespace hidden
