// study/hidden_tests/tierC/shot_residual_points.hpp — hidden-test specs and packs for shot_residual.
// Stage B (C4): shot_residual(Rp, Pc, Tc, M, fc, fm, Tsurf, P0, ode_tol, F[3]) — a hydrosphere layer, water
// fraction 1 - fc - fm, MAGRATHEA's massless-layer skip for mantle and water.
// Flat slots: 0 Rp (1e8 cm), 1 Pc (1e10 microbar = GPa), 2 Tc (1e3 K), 3 M (M_earth), 4 fc, 5 fm | 6-8 F / 1e3
// (output slots). The tangent of a whole shot (~1400-1600 steps) is linear in the seed only to ~1e-11
// relative (C1: the units 1e3 kept |<ybar, ydot>| << 1 under V2's then fixed 1e-12; V2 is condition-aware
// since C2). The extrapolation branches (a trial point whose branch stops short of M_fit as P -> P0 or
// r -> 0) are not V2/V3 points: they are taken only far from the root, and they interpolate with the
// previous grid point, a non-differentiated output of integrate_layer (C2); the primal regression covers
// them. P0 = 1e5 microbar and ode_tol = 1e-12 are R7 constants (double); Tsurf 300 K (the Stage A points) or
// 218 K (Stage B).
// Stage A's points (the two-layer planet, C1) keep their slots: the pack shot_residual_2l_call passes
// fm = 1 - fc, so the water layer is exactly massless (skipped) at every point and every V1 perturbation,
// and the adjoint's fm adjoint flows back into fc (the chain rule of fm = 1 - fc).
// x* = converged (Rp, Pc, Tc) of the extracted solve (fit 1e-9, ODE 1e-12).
#pragma once
#include "hidden_common.hpp"
#include "src/forward/tierC/shot_residual.hpp"

namespace hidden {
template <int TS>
struct shot_residual_call {
    static constexpr std::size_t NI = 6, NO = 3;
    static constexpr std::array<double, 9> sc = {1e8, 1e10, 1e3, 1, 1, 1, 1e3, 1e3, 1e3};
    static constexpr double Tsurf = TS, P0 = 1e5, tol = 1e-12;
    template <class A>
    static void call(std::array<A, 6>& in, std::array<A, 3>& out) {
        A F[3] = {out[0], out[1], out[2]};
        if constexpr (is_ad<A>) shot_residual_adj(in[0], in[1], in[2], in[3], in[4], in[5], Tsurf, P0, tol, F);
        else shot_residual(in[0], in[1], in[2], in[3], in[4], in[5], A(Tsurf), A(P0), A(tol), F);
        for (int i = 0; i < 3; ++i) out[i] = F[i];
    }
};
template <int TS>
using shot_residual_pack = io_pack<shot_residual_call<TS>>;

// the two-layer planet (Stage A's slots): fm = 1 - fc inside the pack, Tsurf 300 K
struct shot_residual_2l_call {
    static constexpr std::size_t NI = 5, NO = 3;
    static constexpr std::array<double, 8> sc = {1e8, 1e10, 1e3, 1, 1, 1e3, 1e3, 1e3};
    static constexpr double Tsurf = 300, P0 = 1e5, tol = 1e-12;
    template <class A>
    static void call(std::array<A, 5>& in, std::array<A, 3>& out) {
        A F[3] = {out[0], out[1], out[2]};
        if constexpr (is_ad<A>) {
            aad::ad<double> fm(1.0 - in[4].v);
            shot_residual_adj(in[0], in[1], in[2], in[3], in[4], fm, Tsurf, P0, tol, F);
            in[4].a -= fm.a;
        } else {
            shot_residual(in[0], in[1], in[2], in[3], in[4], A(1) - in[4], A(Tsurf), A(P0), A(tol), F);
        }
        for (int i = 0; i < 3; ++i) out[i] = F[i];
    }
};
using shot_residual_2l_pack = io_pack<shot_residual_2l_call>;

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
}, shot_residual_2l_call::sc);

// ---- Stage B: three layers, 218 K surface ----
using st9 = std::array<double, 9>;
// B1 Rice's median planet (Ih, Dummy, VI, VII below 300 K), B2 on the R = 1.045 R_earth ridge (Ice VII above
// 300 K), B3 Ice X
inline constexpr st9 shot_b1 = {664919796.34522021, 4393545561936.3188, 533.05205975497233, 1.039, 0.307, 0.624, 0, 0, 0};
inline constexpr st9 shot_b2 = {666399002.53287649, 5113784017205.1895, 755.62920996122784, 1.039, 0.47, 0.368, 0, 0, 0};
inline constexpr st9 shot_b3 = {784158612.84736609, 2751951272503.7173, 701.60615862476152, 1.039, 0.10, 0.45, 0, 0, 0};
inline const auto shot_residual_b = in_slots(aad::verify::io_spec<9>{
    "hidden:shot_residual/three-layer",
    {false, false, false, false, false, false, true, true, true},
    {{6.63e8, 6.67e8}, {4.35e12, 4.44e12}, {525, 540}, {1.03, 1.05}, {0.302, 0.312}, {0.619, 0.629}, {-1, 1}, {-1, 1}, {-1, 1}},
    {   // V1: B1's root and a perturbed trial point (the hydrosphere stays below Ice VII's 300 K reference)
        shot_b1,
        {664919796.34522021 * 1.001, 4393545561936.3188 * 0.99, 533.05205975497233 * 1.02, 1.039, 0.307, 0.624, 0, 0, 0},
    },
    {   // V2/V3
        shot_b1,
        shot_b2,
        shot_b3,
        {664919796.34522021, 4393545561936.3188, 533.05205975497233, 1.039, 0.2, 0.624, 0, 0, 0},   // M_fit shifted off the core-mantle boundary, with water
        {862274021.34724164, 1726738729711.9146, 585.35630064966654, 1.039, 0.05, 0.10, 0, 0, 0},  // M_fit in the water (fw 0.85): inside-out core, mantle, water
        {552237222.32900584, 6357698395165.8926, 730.08796528947164, 1.039, 0.9, 0.05, 0, 0, 0},   // iron-rich, thin mantle
    },
}, shot_residual_call<218>::sc);
// no mantle: the water lies on the core (the massless mantle is skipped); a V1 perturbation of fm would cross the
// skip (V2/V3 only); random points take a thin mantle
inline const auto shot_residual_fm0 = in_slots(aad::verify::io_spec<9>{
    "hidden:shot_residual/no-mantle",
    {false, false, false, false, false, false, true, true, true},
    {{7.39e8, 7.41e8}, {4.60e12, 4.62e12}, {758, 764}, {1.035, 1.043}, {0.498, 0.502}, {0, 0.002}, {-1, 1}, {-1, 1}, {-1, 1}},
    {{740063395.22645092, 4611841353100.0088, 760.97673399120652, 1.039, 0.5, 0.0, 0, 0, 0}},
    {{740063395.22645092, 4611841353100.0088, 760.97673399120652, 1.039, 0.5, 0.0, 0, 0, 0}},
}, shot_residual_call<218>::sc);
}  // namespace hidden
