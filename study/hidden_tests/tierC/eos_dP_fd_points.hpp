// study/hidden_tests/tierC/eos_dP_fd_points.hpp — hidden-test specs for eos_dP_fd.
// Slots: rho (g/cm^3), T (1e3 K), P (GPa, subtracted) | dP/drho (1e5 GPa cm^3/g) or dP/dT (1e2 GPa/K).
// phase and wrt are R7 ints fixed per instantiation. The value is itself a central difference with
// rounding noise ≈ eps·|P - P_shift| / h_inner; differencing it again (V1) amplifies that by 1/h_V1, and
// its second derivatives are small, so V1 cannot resolve 1e-6 relative in natural units: the output
// units are chosen so that the derivatives are below 1 (V1's absolute branch) and the difference noise
// stays inside it (check.sh). The tangent of a difference quotient cancels too: in finer units a
// correct adjoint and the dual<double> tangent differ by ~1e-12 of V2's scale, so the same coarse units
// keep V2 robust. V1 here bounds the adjoint to the resolution of a difference of a difference. The d/drho instantiations sit at low compression and a
// small subtracted pressure (smaller noise). The branch to the second (optimised-step)
// pass is data-dependent: V2/V3 points include both arms (noted "2" second pass, "1" one pass).
#pragma once
#include "hidden_common.hpp"
#include "src/forward/tierC/eos_dP_fd.hpp"
#include "eos_press_points.hpp"

namespace hidden {
template <int PH, int WRT>
struct eos_dP_fd_call {
    static constexpr std::size_t NI = 3;
    static constexpr std::array<double, 4> sc = {1, 1e3, 1, WRT == 0 ? 1e5 : 1e2};
    template <class A>
    static void call(std::array<A, 3>& in, std::array<A, 1>& out) {
        if constexpr (is_ad<A>) eos_dP_fd_adj(in[0], in[1], in[2], PH, WRT, out[0]);
        else out[0] = eos_dP_fd(in[0], in[1], in[2], PH, WRT);
    }
};
template <int PH, int WRT>
using eos_dP_fd_pack = scalar_pack<eos_dP_fd_call<PH, WRT>>;

inline aad::verify::spec<3> eos_dP_fd_spec(const char* name, int ph, int wrt, std::vector<std::array<double, 3>> v23) {
    const double r = eos_rho0[ph];
    aad::verify::spec<3> s{name, {}, {}, {}};
    if (wrt == 0) {
        s.domain[0] = {r, 1.15 * r};
        s.domain[1] = {300, 3000};
        s.domain[2] = {0, 20};
        s.v1_points = {{1.05 * r, 700, 0}, {1.12 * r, 2500, 10}};
    } else {
        s.domain[0] = {r, 1.8 * r};
        s.domain[1] = {300, 3000};
        s.domain[2] = {0, 400};
        s.v1_points = {{1.2 * r, 700, 0}, {1.5 * r, 1800, 150}, {1.05 * r, 2500, 20}};
    }
    s.v23_points = v23;
    return in_slots(s, eos_dP_fd_call<0, 0>::sc);
}
inline const auto eos_dP_fd_0_0 = eos_dP_fd_spec("hidden:eos_dP_fd/0/rho", 0, 0,
    {{8.43, 3000, 0} /*2*/, {10.116, 1500, 100} /*2*/, {11.802, 1500, 0} /*1*/, {15.174, 700, 0} /*1*/});
inline const auto eos_dP_fd_0_1 = eos_dP_fd_spec("hidden:eos_dP_fd/0/T", 0, 1,
    {{8.43, 3000, 0} /*1*/, {11.802, 1500, 0} /*1*/, {13.488, 700, 100} /*1*/, {8.43, 300, 0} /*2*/, {10.5375, 3000, 100} /*2*/});
inline const auto eos_dP_fd_2_0 = eos_dP_fd_spec("hidden:eos_dP_fd/2/rho", 2, 0,
    {{3.222, 3000, 0} /*2*/, {4.5108, 1500, 0} /*2*/, {5.7996, 700, 0} /*2*/});
inline const auto eos_dP_fd_2_1 = eos_dP_fd_spec("hidden:eos_dP_fd/2/T", 2, 1,
    {{3.222, 3000, 0} /*1*/, {3.8664, 1500, 100} /*1*/, {5.1552, 700, 100} /*1*/, {3.222, 300, 0} /*2*/, {3.222, 500, 0} /*2*/});
inline const auto eos_dP_fd_5_0 = eos_dP_fd_spec("hidden:eos_dP_fd/5/rho", 5, 0,
    {{3.983, 3000, 0} /*2*/, {4.7796, 1500, 100} /*2*/, {5.5762, 1500, 0} /*1*/, {7.1694, 700, 0} /*1*/});
inline const auto eos_dP_fd_6_1 = eos_dP_fd_spec("hidden:eos_dP_fd/6/T", 6, 1,
    {{4.059, 3000, 0} /*1*/, {5.6826, 1500, 0} /*1*/, {7.3062, 700, 0} /*1*/, {4.059, 300, 0} /*2*/, {4.059, 400, 0} /*2*/});
}  // namespace hidden
