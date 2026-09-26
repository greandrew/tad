// study/hidden_tests/tierC/eos_dTdm_points.hpp — hidden-test specs for eos_dTdm.
// Slots: m (1e27 g), r (1e8 cm), rho (g/cm^3), T (1e3 K) | dT/dm (1e-20 K/g); the phase id is an R7 int.
// dT/dm contains two central differences (eos_dP_fd) whose rounding noise, differenced again by V1, is
// ~1e-6 relative, and its tangent cancels to ~1e-12 of V2's scale in finer units: the output unit
// 1e-20 K/g (values ~1e-5) puts V1 on its absolute branch and keeps V2 robust, so V1 bounds
// the adjoint to that resolution; V2/V3 are exact.
#pragma once
#include "hidden_common.hpp"
#include "src/forward/tierC/eos_dTdm.hpp"

namespace hidden {
template <int PH>
struct eos_dTdm_call {
    static constexpr std::size_t NI = 4;
    static constexpr std::array<double, 5> sc = {1e27, 1e8, 1, 1e3, 1e-20};
    template <class A>
    static void call(std::array<A, 4>& in, std::array<A, 1>& out) {
        if constexpr (is_ad<A>) eos_dTdm_adj(in[0], in[1], in[2], in[3], PH, out[0]);
        else out[0] = eos_dTdm(in[0], in[1], in[2], in[3], PH);
    }
};
template <int PH>
using eos_dTdm_pack = scalar_pack<eos_dTdm_call<PH>>;

inline aad::verify::spec<4> eos_dTdm_spec(const char* name, double rho, std::array<double, 4> state) {
    aad::verify::spec<4> s{name, {{1e26, 5e27}, {1e8, 6e8}, {rho, 1.8 * rho}, {300, 3000}}, {}, {}};
    s.v1_points = {state, {2e27, 3e8, 1.4 * rho, 1500}, {4e26, 1.5e8, 1.1 * rho, 2800}};
    s.v23_points = {state,
                    {1e14, 0.5, 1.5 * rho, 600},    // r < 1 cm: the centre branch returns 0
                    {1e14, 1.0, 1.5 * rho, 600},    // r = 1 exactly: the regular branch
                    {3e27, 4e8, 1.2 * rho, 300}};
    return in_slots(s, eos_dTdm_call<0>::sc);
}
inline const auto eos_dTdm_0 = eos_dTdm_spec("hidden:eos_dTdm/0", 8.43, {3e26, 170489731.48810592, 14.159045384584212, 579.94060053255907});
inline const auto eos_dTdm_5 = eos_dTdm_spec("hidden:eos_dTdm/5", 3.983, {2.5222e27, 392577939.02909106, 5.3553644192913179, 424.12947257294832});
inline const auto eos_dTdm_6 = eos_dTdm_spec("hidden:eos_dTdm/6", 4.059, {1.9409e27, 328488786.38213545, 5.7133869804625332, 453.8486892013189});
}  // namespace hidden
