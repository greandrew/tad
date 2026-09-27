// study/hidden_tests/tierC/shot_residual_points.hpp — hidden-test spec and pack for shot_residual.
// Flat slots: 0 Rp (1e8 cm), 1 Pc (1e10 microbar = GPa), 2 Tc (1e3 K), 3 M (M_earth), 4 fc | 5-7 F / 1e3
// (output slots). The tangent of a whole shot (~1400 steps) is linear in the seed only to ~1e-11
// relative (C1: the units 1e3 kept |<ybar, ydot>| << 1 under V2's then fixed 1e-12; V2 is condition-aware
// since C2). The extrapolation branches (a trial point whose branch stops short of M_fit as P -> P0 or
// r -> 0) are not V2/V3 points: they are taken only far from the root, and they interpolate with the
// previous grid point, a non-differentiated output of integrate_layer (C2); the primal regression covers
// them. Tsurf = 300 K, P0 = 1e5 microbar, ode_tol = 1e-12 are R7 constants (double).
// x* = converged (Rp, Pc, Tc) of the Earth-like (1, 0.325) and TRAPPIST-1 f-like (1.039, 0.30) planets.
#pragma once
#include "hidden_common.hpp"
#include "src/forward/tierC/shot_residual.hpp"

namespace hidden {
struct shot_residual_call {
    static constexpr std::size_t NI = 5, NO = 3;
    static constexpr std::array<double, 8> sc = {1e8, 1e10, 1e3, 1, 1, 1e3, 1e3, 1e3};
    static constexpr double Tsurf = 300, P0 = 1e5, tol = 1e-12;
    template <class A>
    static void call(std::array<A, 5>& in, std::array<A, 3>& out) {
        A F[3] = {out[0], out[1], out[2]};
        if constexpr (is_ad<A>) shot_residual_adj(in[0], in[1], in[2], in[3], in[4], Tsurf, P0, tol, F);
        else shot_residual(in[0], in[1], in[2], in[3], in[4], A(Tsurf), A(P0), A(tol), F);
        for (int i = 0; i < 3; ++i) out[i] = F[i];
    }
};
using shot_residual_pack = io_pack<shot_residual_call>;

using st8 = std::array<double, 8>;
inline constexpr st8 shot_earth = {627777825.43872023, 4343730776337.6748, 610.03110387903405, 1.0, 0.325, 0, 0, 0};
inline constexpr st8 shot_t1f = {638754829.95621336, 4363852816725.9941, 609.48044794936925, 1.039, 0.30, 0, 0, 0};
inline const auto shot_residual_spec = in_slots(aad::verify::io_spec<8>{
    "hidden:shot_residual",
    {false, false, false, false, false, true, true, true},
    {{6.2e8, 6.4e8}, {4.2e12, 4.5e12}, {590, 630}, {0.97, 1.06}, {0.29, 0.34}, {-1, 1}, {-1, 1}, {-1, 1}},
    {   // V1: at the roots (four mantle switches located on the boundaries) and at a perturbed trial point
        shot_earth,
        shot_t1f,
        {627777825.43872023 * 1.005, 4343730776337.6748 * 0.98, 610.03110387903405 * 1.03, 1.0, 0.325, 0, 0, 0},
    },
    {   // V2/V3
        shot_earth,
        {627777825.43872023, 4343730776337.6748, 610.03110387903405, 1.0, 0.2, 0, 0, 0},   // M_fit moved off the core-mantle boundary: inside-out mantle layer
        shot_t1f,
    },
}, shot_residual_call::sc);
}  // namespace hidden
