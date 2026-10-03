// study/hidden_tests/tierC/eos_dP_points.hpp — hidden-test specs for eos_dP (Session C2; eos_dP replaces
// MAGRATHEA's central differences, eos_dP_fd).
// Slots: rho (g/cm^3), T (1e3 K) | dP/drho (GPa cm^3/g) or dP/dT (1e-3 GPa/K). phase and wrt are R7 ints
// fixed per instantiation. The closed form has no difference noise, so the units only keep the slot
// derivatives of order 1-100 (V1's relative branch). One instantiation per cold-curve arm and wrt:
// Vinet (Fe hcp), Vinet with the electronic term (Fe liquid, T0 = 1811 K), BM3 (Fo), Vinet with
// gamma_inf > 0 (Brg), Keane (PPv). debye3 switches arm at argument 4 (Chebyshev -> exponential sum):
// Theta/T0 crosses it for Brg (rho ~ 4.55) and PPv (rho ~ 5.28), so their domains contain the switch;
// both arms agree to ~1e-16 in value, and the V1 points sit on both sides of it.
#pragma once
#include "hidden_common.hpp"
#include "src/forward/tierC/eos_dP.hpp"
#include "eos_press_points.hpp"

namespace hidden {
template <int PH, int WRT>
struct eos_dP_call {
    static constexpr std::size_t NI = 2;
    static constexpr std::array<double, 3> sc = {1, 1e3, WRT == 0 ? 1.0 : 1e-3};
    template <class A>
    static void call(std::array<A, 2>& in, std::array<A, 1>& out) {
        if constexpr (is_ad<A>) eos_dP_adj(in[0], in[1], PH, WRT, out[0]);
        else out[0] = eos_dP(in[0], in[1], PH, WRT);
    }
};
template <int PH, int WRT>
using eos_dP_pack = scalar_pack<eos_dP_call<PH, WRT>>;

inline aad::verify::spec<2> eos_dP_spec(const char* name, int ph, int wrt, std::vector<std::array<double, 2>> v1_extra) {
    const double r = eos_rho0[ph], t0 = eos_T0[ph];
    aad::verify::spec<2> s{name, {{r, 1.8 * r}, {300, 4000}}, {}, {}};
    s.v1_points = {{1.1 * r, 500}, {1.4 * r, 1500}, {1.7 * r, 3500}};
    s.v1_points.insert(s.v1_points.end(), v1_extra.begin(), v1_extra.end());
    s.v23_points = {{1.3 * r, t0},     // T at the Debye reference: E_th(T) - E_th(T0) = 0
                    {r, 700},          // eta = 1: the cold curve at its reference volume
                    {r, t0},
                    {1.5 * r, 2500}};
    return in_slots(s, wrt == 0 ? eos_dP_call<0, 0>::sc : eos_dP_call<0, 1>::sc);
}
inline const auto eos_dP_0_0 = eos_dP_spec("hidden:eos_dP/0/rho", 0, 0, {});
inline const auto eos_dP_0_1 = eos_dP_spec("hidden:eos_dP/0/T", 0, 1, {});
inline const auto eos_dP_1_0 = eos_dP_spec("hidden:eos_dP/1/rho", 1, 0, {{9.0, 2000}});
inline const auto eos_dP_1_1 = eos_dP_spec("hidden:eos_dP/1/T", 1, 1, {{9.0, 2000}});
inline const auto eos_dP_2_0 = eos_dP_spec("hidden:eos_dP/2/rho", 2, 0, {});
inline const auto eos_dP_2_1 = eos_dP_spec("hidden:eos_dP/2/T", 2, 1, {});
// Brg / PPv: Theta/T0 below and above the debye3 arm switch at 4 (rho 4.2 / 5.5 Brg, 5.0 / 6.0 PPv)
inline const auto eos_dP_5_0 = eos_dP_spec("hidden:eos_dP/5/rho", 5, 0, {{4.2, 300}, {5.5, 300}, {5.5, 1000}});
inline const auto eos_dP_5_1 = eos_dP_spec("hidden:eos_dP/5/T", 5, 1, {{4.2, 300}, {5.5, 300}, {5.5, 1000}});
inline const auto eos_dP_6_0 = eos_dP_spec("hidden:eos_dP/6/rho", 6, 0, {{5.0, 300}, {6.0, 300}, {6.0, 2000}});
inline const auto eos_dP_6_1 = eos_dP_spec("hidden:eos_dP/6/T", 6, 1, {{5.0, 300}, {6.0, 300}, {6.0, 2000}});
// Stage B (C4): the ice phases, cold curve only; dP/dT is an exact 0 (V1's absolute branch, V2 exact)
inline const auto eos_dP_7_0 = eos_dP_spec("hidden:eos_dP/7/rho", 7, 0, {});
inline const auto eos_dP_7_1 = eos_dP_spec("hidden:eos_dP/7/T", 7, 1, {});
inline const auto eos_dP_8_0 = eos_dP_spec("hidden:eos_dP/8/rho", 8, 0, {});
inline const auto eos_dP_8_1 = eos_dP_spec("hidden:eos_dP/8/T", 8, 1, {});
inline const auto eos_dP_9_0 = eos_dP_spec("hidden:eos_dP/9/rho", 9, 0, {});
inline const auto eos_dP_9_1 = eos_dP_spec("hidden:eos_dP/9/T", 9, 1, {});
inline const auto eos_dP_10_0 = eos_dP_spec("hidden:eos_dP/10/rho", 10, 0, {});
inline const auto eos_dP_10_1 = eos_dP_spec("hidden:eos_dP/10/T", 10, 1, {});
inline const auto eos_dP_11_0 = eos_dP_spec("hidden:eos_dP/11/rho", 11, 0, {});
inline const auto eos_dP_11_1 = eos_dP_spec("hidden:eos_dP/11/T", 11, 1, {});
}  // namespace hidden
