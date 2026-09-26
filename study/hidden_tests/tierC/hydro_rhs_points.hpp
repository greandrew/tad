// study/hidden_tests/tierC/hydro_rhs_points.hpp — hidden-test specs and pack for hydro_rhs.
// Flat slots: 0 x (1e27 g), 1-3 y (1e8 cm, 1e10 microbar, 1e3 K), 4 Mtot (1e27 g), 5 rho_guess (g/cm^3) |
// 6-8 dydx (1e-19 cm/g, 1e-17 microbar/g, 1e-20 K/g: see eos_dTdm_points.hpp), 9 density (output slots,
// pre-state ignored).
// dir and phase are R7 ints fixed per instantiation. States from a MAGRATHEA Earth-like model (1 M_earth,
// core mass fraction 0.325).
#pragma once
#include "hidden_common.hpp"
#include "src/forward/tierC/hydro_rhs.hpp"

namespace hidden {
template <int DIR, int PH>
struct hydro_rhs_call {
    static constexpr std::size_t NI = 6, NO = 4;
    static constexpr std::array<double, 10> sc = {1e27, 1e8, 1e10, 1e3, 1e27, 1, 1e-19, 1e-17, 1e-20, 1};
    template <class A>
    static void call(std::array<A, 6>& in, std::array<A, 4>& out) {
        A y[3] = {in[1], in[2], in[3]}, d[3] = {out[0], out[1], out[2]};
        if constexpr (is_ad<A>) hydro_rhs_adj(in[0], y, in[4], in[5], DIR, PH, d, out[3]);
        else out[3] = hydro_rhs(in[0], y, in[4], in[5], DIR, PH, d);
        for (int i = 0; i < 3; ++i) { in[1 + i] = y[i]; out[i] = d[i]; }
    }
};
template <int DIR, int PH>
using hydro_rhs_pack = io_pack<hydro_rhs_call<DIR, PH>>;

using st10 = std::array<double, 10>;
inline aad::verify::io_spec<10> hydro_rhs_spec(const char* name, const st10& s, std::vector<st10> v1, std::vector<st10> v23) {
    aad::verify::io_spec<10> sp{name, {false, false, false, false, false, false, true, true, true, true}, {}, {}, {}};
    const double rel[6] = {1e-3, 1e-3, 1e-2, 1e-2, 1e-4, 2e-2};
    for (int i = 0; i < 6; ++i) sp.domain[i] = {s[i] * (1 - rel[i]), s[i] * (1 + rel[i])};
    for (int i = 6; i < 10; ++i) sp.domain[i] = {-hydro_rhs_call<1, 0>::sc[i], hydro_rhs_call<1, 0>::sc[i]};
    v1.insert(v1.begin(), s);
    sp.v1_points = v1;
    v23.insert(v23.begin(), s);
    sp.v23_points = v23;
    return in_slots(sp, hydro_rhs_call<1, 0>::sc);
}
// outside-in, Brg (phase 5); V2/V3 also next to the Brg/PPv boundary (P = 112.5 + 7e-3 T GPa)
inline const auto hydro_rhs_out5 = hydro_rhs_spec("hidden:hydro_rhs/out/5",
    {3.45e27, 392577939.02909106, 1123688676190.1467, 424.12947257294832, 5.9722e27, 5.3553644192913179, 0, 0, 0, 0},
    {{2.5e27, 450000000, 6.0e11, 390, 5.9722e27, 4.9, 0, 0, 0, 0}},
    {{3.49e27, 389000000, 1.1546e12, 425.5, 5.9722e27, 5.37, 0, 0, 0, 0},    // 0.02 GPa below the PPv curve
     {3.45e27, 392577939.02909106, 1123688676190.1467, 424.12947257294832, 5.9722e27, -1.0, 0, 0, 0, 0}});   // guess reset
// outside-in, Fo (phase 2), 0.6 GPa below the Fo/Wds curve
inline const auto hydro_rhs_out2 = hydro_rhs_spec("hidden:hydro_rhs/out/2",
    {4.4999999999999998e+26, 599226680.18992662, 96970953381.168259, 320.20779700462549, 5.9722e27, 3.440582430532745, 0, 0, 0, 0},
    {{1e26, 620000000, 2e10, 305, 5.9722e27, 3.3, 0, 0, 0, 0}},
    {{0, 627777825.43872023, 1e5, 300, 5.9722e27, 3.2216970699172753, 0, 0, 0, 0}});   // the surface: x = 0
// inside-out, Fe hcp (phase 0)
inline const auto hydro_rhs_in0 = hydro_rhs_spec("hidden:hydro_rhs/in/0",
    {3e26, 170489731.48810592, 3628549463375.0361, 579.94060053255907, 5.9722e27, 14.159045384584212, 0, 0, 0, 0},
    {{8e26, 240000000, 2.9e12, 560, 5.9722e27, 13.3, 0, 0, 0, 0}},
    {{1e14, 11736.844847359436, 4.3437e12, 610, 5.9722e27, 14.765810823007181, 0, 0, 0, 0}});   // the central ball
}  // namespace hidden
