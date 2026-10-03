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
// Stage B (C4): the ice phases, states from Rice's median planet (1.039 M_earth, M_tot 6.2051158e27 g, 218 K
// surface; x = M_tot - m outside-in) and from its wetter neighbour (Ice VII above 300 K).
inline constexpr double rhs_Mtot_B = 6.2051158e27;
// outside-in Ice Ih; V2/V3 also 2e-3 GPa below the Ih/Dummy line (P = 0.208566 GPa)
inline const auto hydro_rhs_out7 = hydro_rhs_spec("hidden:hydro_rhs/out/7",
    {3.7930476740339429e+24, 664180182.9308877, 640810435.52756405, 218, rhs_Mtot_B, 0.92715135454688136, 0, 0, 0, 0},
    {{1e24, 664700000, 2e8, 218, rhs_Mtot_B, 0.923, 0, 0, 0, 0}},
    {{1.2e25, 663000000, 2.06566e9, 218, rhs_Mtot_B, 0.95, 0, 0, 0, 0},
     {0, 664919796.34522021, 1e5, 218, rhs_Mtot_B, 0.92102755436654993, 0, 0, 0, 0}});   // the surface
// outside-in Ice VI (thermal expansion below T0) and Ice VII below and above T0 = 300 K
inline const auto hydro_rhs_out9 = hydro_rhs_spec("hidden:hydro_rhs/out/9",
    {3.6915e25, 659102822.75361466, 6324001487.7953959, 218.00000137378885, rhs_Mtot_B, 1.3251469302414867, 0, 0, 0, 0},
    {{5e25, 657000000, 9e9, 221, rhs_Mtot_B, 1.35, 0, 0, 0, 0}},
    {{8.4625e25, 652598457.51496613, 14739620023.201445, 225.72464160473245, rhs_Mtot_B, -1.0, 0, 0, 0, 0}});   // guess reset
inline const auto hydro_rhs_out10 = hydro_rhs_spec("hidden:hydro_rhs/out/10",
    {2.2699169999084657e+26, 635199528.60619032, 41391960505.754204, 246.42811694264458, rhs_Mtot_B, 1.678521030960207, 0, 0, 0, 0},
    {{8.2012300290500403e+26, 568765710.83709204, 177545542034.1474, 352.04151508176079, rhs_Mtot_B, 2.1304644488814173, 0, 0, 0, 0}},
    {{8.2012300290500403e+26, 568765710.83709204, 177545542034.1474, 300, rhs_Mtot_B, 2.13, 0, 0, 0, 0},   // T = T0
     {9.8716237976731249e+26, 549322063.85438824, 225715775161.99948, 393.30367928979871, rhs_Mtot_B, 2.2399080522169426, 0, 0, 0, 0}});
// outside-in Ice X (isothermal)
inline const auto hydro_rhs_out11 = hydro_rhs_spec("hidden:hydro_rhs/out/11",
    {2.3647749818036852e+27, 568783997.26800537, 309000000055.08331, 471.09620295257292, rhs_Mtot_B, 2.4143724816752967, 0, 0, 0, 0},
    {}, {});
// inside-out Ice VII
inline const auto hydro_rhs_in10 = hydro_rhs_spec("hidden:hydro_rhs/in/10",
    {5.9781241000091534e+27, 635199528.60619032, 41391960505.754204, 246.42811694264458, rhs_Mtot_B, 1.678521030960207, 0, 0, 0, 0},
    {}, {});
}  // namespace hidden
