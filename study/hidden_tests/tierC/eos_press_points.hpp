// study/hidden_tests/tierC/eos_press_points.hpp — hidden-test specs for eos_press, one per phase (Stage B, C4:
// the ice phases 7-11 added; their pressure does not depend on T, so the T derivative is an exact 0).
// Slots: rho (g/cm^3), T (1e3 K) | P (GPa). The phase id is an R7 int fixed per instantiation.
#pragma once
#include "hidden_common.hpp"
#include "src/forward/tierC/eos_press.hpp"

namespace hidden {
// m_mol / V0 (eta = 1) and T0 of phases 0-11, as in the forward's parameter rows (7-11: Ice Ih, Ice Dummy,
// Ice VI, Ice VII, Ice X; T0 = 300 K is the Bezacier reference of VI and VII)
inline constexpr double eos_rho0[12] = {8.43, 55.845 / 7.957, (2 * 24.305 + 28.0855 + 4 * 15.999) / 43.67,
                                        (2 * 24.305 + 28.0855 + 4 * 15.999) / 40.54, (2 * 24.305 + 28.0855 + 4 * 15.999) / 39.5,
                                        (24.305 + 28.0855 + 3 * 15.999) / 25.206, (24.305 + 28.0855 + 3 * 15.999) / 24.73,
                                        18.01528 / 19.56, 18.01528 / 14.17, 18.01528 / 14.17, 18.01528 / 12.49, 18.01528 / 10.18};
inline constexpr double eos_T0[12] = {300, 1811, 300, 300, 300, 300, 300, 300, 300, 300, 300, 300};

template <int PH>
struct eos_press_call {
    static constexpr std::size_t NI = 2;
    static constexpr std::array<double, 3> sc = {1, 1e3, 1};
    template <class A>
    static void call(std::array<A, 2>& in, std::array<A, 1>& out) {
        if constexpr (is_ad<A>) eos_press_adj(in[0], in[1], PH, out[0]);
        else out[0] = eos_press(in[0], in[1], PH);
    }
};
template <int PH>
using eos_press_pack = scalar_pack<eos_press_call<PH>>;

inline aad::verify::spec<2> eos_press_spec(const char* name, int ph) {
    const double r = eos_rho0[ph], t0 = eos_T0[ph];
    aad::verify::spec<2> s{name, {{r, 1.8 * r}, {300, 4000}}, {}, {}};
    s.v1_points = {{1.1 * r, 500}, {1.4 * r, 1500}, {1.7 * r, 3500}};
    s.v23_points = {{1.3 * r, t0},     // T at the Debye reference: E_th(T) - E_th(T0) = 0
                    {r, 700},          // eta = 1: the cold curve at its reference volume
                    {r, t0},
                    {1.5 * r, 2500}};
    return in_slots(s, eos_press_call<0>::sc);
}
inline const auto eos_press_0 = eos_press_spec("hidden:eos_press/0", 0);
inline const auto eos_press_1 = eos_press_spec("hidden:eos_press/1", 1);
inline const auto eos_press_2 = eos_press_spec("hidden:eos_press/2", 2);
inline const auto eos_press_3 = eos_press_spec("hidden:eos_press/3", 3);
inline const auto eos_press_4 = eos_press_spec("hidden:eos_press/4", 4);
inline const auto eos_press_5 = eos_press_spec("hidden:eos_press/5", 5);
inline const auto eos_press_6 = eos_press_spec("hidden:eos_press/6", 6);
// Stage B: the ice phases (BM3 7-10, Vinet 11), no thermal pressure
inline const auto eos_press_7 = eos_press_spec("hidden:eos_press/7", 7);
inline const auto eos_press_8 = eos_press_spec("hidden:eos_press/8", 8);
inline const auto eos_press_9 = eos_press_spec("hidden:eos_press/9", 9);
inline const auto eos_press_10 = eos_press_spec("hidden:eos_press/10", 10);
inline const auto eos_press_11 = eos_press_spec("hidden:eos_press/11", 11);
}  // namespace hidden
