// study/hidden_tests/tierC/integrate_layer_points.hpp — hidden-test specs and pack for integrate_layer.
// Flat slots: 0 m0 (1e27 g; g for a surface start), 1-3 y0 (1e8 cm, 1e10 microbar, 1e3 K), 4 h0 (g),
// 5 rho0 (1e-12 g/cm^3), 6 m_end (1e27 g), 7 Mtot (1e27 g) | 8-11 out: m, r, P, T in the same units
// (output slots). The suggested next step and the previous grid point are non-differentiated outputs
// (ctl, DESIGN.md §4, R7; C2): not slots; test_integrate_layer.cpp checks the adjoint's values of them
// against the forward's. The end state (r, P, T) is V1-resolved to the ODE tolerance: the derivative is
// taken at the executed step sequence and agrees with finite differences to about 300·ode_tol. V1's error on the end state is about
// (jumps at the ODE tolerance where a step count changes) / (6e-6 × elasticity of the output in that
// input): the first step h0 and the start density rho0 (a Newton start) act only at the tolerance level,
// as do m0, P0 and T0 of a surface start (elasticities ~1e-8-1e-2: the first steps are limited by the
// tiny surface pressure), so those slots are in units where V1 cannot see them; V2/V3 check those
// adjoints.
// P_stop and ode_tol (double) and dir, layer, phase0 (int) are R7 and fixed per instantiation.
// Start states from a MAGRATHEA Earth-like model (1 M_earth, core fraction 0.325, converged radius
// 0.98427 R_earth). Mantle boundaries in the outside-in mass coordinate: Fo/Wds 4.79e26, Wds/Rwd 4.89e26,
// Rwd/Brg 1.04e27, Brg/PPv 3.50e27 g. Each switch is located on the boundary (chord + bounded Newton), so
// layers that cross boundaries are valid V1 points; the random points of each spec stay in a box whose
// segment crosses the same boundaries.
#pragma once
#include "hidden_common.hpp"
#include "src/forward/tierC/integrate_layer.hpp"

namespace hidden {
// SURF: the start is the surface (m0 = 0, slot in g). OUT multiplies the units of m, r, P, T at the end:
// 1e5 for the whole mantle and 1e4 for Fo->Wds->Rwd (two switches 1e25 g apart), chosen in C1 when the
// tangents of these long integrations (190 steps, located switches, a Newton solve) had to fit V2's fixed
// 1e-12 (V2 is condition-aware since C2); 1e12 for the ode_tol 1e-6 instantiation, which is V2/V3 only
// (test_integrate_layer.cpp: at that tolerance V1 would measure the 300·ode_tol difference between the
// derivative at the executed step sequence and finite differences, not the adjoint).
template <int DIR, int LAYER, int PH, double PSTOP, double TOL, bool SURF = false, double OUT = 1.0>
struct integrate_layer_call {
    static constexpr std::size_t NI = 8, NO = 4;
    static constexpr double v = OUT;
    static constexpr std::array<double, 12> sc = {SURF ? 1 : 1e27, 1e8, SURF ? 1 : 1e10, SURF ? 1e-6 : 1e3, 1, 1e-12, 1e27, 1e27,
                                                  1e27 * v, 1e8 * v, 1e10 * v, 1e3 * v};
    template <class A>
    static void call(std::array<A, 8>& in, std::array<A, 4>& out) {
        std::array<double, 4> c{};
        run(in, out, c);
    }
    // c = (h_next, previous grid point M, P, T): the non-differentiated outputs, MAGRATHEA's units
    template <class A>
    static void run(std::array<A, 8>& in, std::array<A, 4>& out, std::array<double, 4>& c) {
        A y0[3] = {in[1], in[2], in[3]}, o[4];
        ctl_t<A> k[4] = {};
        for (int i = 0; i < 4; ++i) o[i] = out[i];
        if constexpr (is_ad<A>) integrate_layer_adj(in[0], y0, in[4], in[5], in[6], in[7], PSTOP, TOL, DIR, LAYER, PH, o, k);
        else integrate_layer(in[0], y0, in[4], in[5], in[6], in[7], A(PSTOP), A(TOL), DIR, LAYER, PH, o, k);
        for (int i = 0; i < 3; ++i) in[1 + i] = y0[i];
        for (int i = 0; i < 4; ++i) {
            out[i] = o[i];
            c[i] = double(k[i]);
        }
    }
};
template <int DIR, int LAYER, int PH, double PSTOP, double TOL, bool SURF = false, double OUT = 1.0>
using integrate_layer_pack = io_pack<integrate_layer_call<DIR, LAYER, PH, PSTOP, TOL, SURF, OUT>>;

using st16 = std::array<double, 12>;
inline st16 layer_state(std::array<double, 8> in) {
    st16 s{};
    for (int i = 0; i < 8; ++i) s[i] = in[i];
    return s;
}
template <class Call>
inline aad::verify::io_spec<12> integrate_layer_spec(const char* name, const st16& s, std::vector<st16> v1, std::vector<st16> v23) {
    aad::verify::io_spec<12> sp{name, {}, {}, {}, {}};
    const double rel[8] = {1e-3, 1e-4, 1e-3, 1e-3, 0.1, 1e-2, 1e-4, 1e-5};
    const auto& sc = Call::sc;
    for (int i = 0; i < 12; ++i) sp.io[i] = i >= 8;
    for (int i = 0; i < 8; ++i) sp.domain[i] = {s[i] * (1 - rel[i]), s[i] * (1 + rel[i])};
    if (s[0] == 0) sp.domain[0] = {0, 1e20};   // a start at the surface: m0 in [0, 1e20] g
    for (int i = 8; i < 12; ++i) sp.domain[i] = {-sc[i], sc[i]};
    v1.insert(v1.begin(), s);
    sp.v1_points = v1;
    v23.insert(v23.begin(), s);
    sp.v23_points = v23;
    return in_slots(sp, sc);
}
inline constexpr double layer_Mtot = 5.9722e27;
// m0, r, P, T, h0, rho0, m_end, Mtot
inline const st16 layer_surface = layer_state({0, 627777825.43872023, 1e5, 300, 38968505624521000, 3.2216970699172753, 4.0312350000000001e+27, layer_Mtot});
inline const st16 layer_fo = layer_state({4.4999999999999998e+26, 599226680.18992662, 96970953381.168259, 320.20779700462549, 3.2106947856296093e+25, 3.440582430532745, 5.2e+26, layer_Mtot});

using il_mantle = integrate_layer_call<-1, 1, 2, 1e15, 1e-12, true, 1e5>;
using il_fo = integrate_layer_call<-1, 1, 2, 1e15, 1e-12, false, 1e4>;
using il_rwd = integrate_layer_call<-1, 1, 4, 1e15, 1e-12>;
using il_brg = integrate_layer_call<-1, 1, 5, 1e15, 1e-12>;
using il_brg_loose = integrate_layer_call<-1, 1, 5, 1e15, 1e-6, false, 1e12>;
using il_core_out = integrate_layer_call<-1, 0, 0, 1e15, 1e-14>;
using il_core_in = integrate_layer_call<1, 0, 0, 1e5, 1e-12>;
// outside-in mantle from the surface: the whole mantle (4 switches, rejected steps, halvings with
// restores and pushes, the final-step clip at the core-mantle boundary), Fo alone, and one final step
inline const auto integrate_layer_mantle = integrate_layer_spec<il_mantle>("hidden:integrate_layer/mantle", layer_surface,
    {layer_state({0, 627777825.43872023, 1e5, 300, 38968505624521000, 3.2216970699172753, 2.0e26, layer_Mtot})},   // Fo only
    {layer_state({0, 627777825.43872023, 1e5, 300, 38968505624521000, 3.2216970699172753, 1.9e16, layer_Mtot})});  // m_end < h0: one step
// Fo -> Wds -> Rwd (two switches 1e25 g apart)
inline const auto integrate_layer_fo = integrate_layer_spec<il_fo>("hidden:integrate_layer/fo", layer_fo, {}, {});
// Rwd -> Brg
inline const auto integrate_layer_rwd = integrate_layer_spec<il_rwd>("hidden:integrate_layer/rwd",
    layer_state({1e+27, 565405540.5648973, 230277699883.31009, 339.56745911086801, 4.1635606458387359e+25, 3.9368594219011772, 1.09e+27, layer_Mtot}), {}, {});
// Brg -> PPv
inline const st16 layer_brg = layer_state({3.4500000000000001e+27, 392577939.02909106, 1123688676190.1467, 424.12947257294832, 2.7835562276572896e+25, 5.3553644192913179, 3.5499999999999997e+27, layer_Mtot});
inline const auto integrate_layer_brg = integrate_layer_spec<il_brg>("hidden:integrate_layer/brg", layer_brg, {}, {});
// Brg -> PPv at ode_tol 1e-6: the switch step is long, the chord misses, one Newton iteration runs
// (V2/V3; in its units, OUT = 1e12, V1 does not resolve an integration this coarse)
inline const auto integrate_layer_brg_loose = integrate_layer_spec<il_brg_loose>("hidden:integrate_layer/brg/1e-6",
    layer_state({3.4500000000000001e+27, 392577927.21457702, 1123688848830.7913, 424.1295911739407, 5.3158683280156526e+26, 5.3553645564836154, 3.5499999999999997e+27, layer_Mtot}),
    {}, {layer_brg});
// outside-in core from the core-mantle boundary to the fitting mass (one phase)
inline const auto integrate_layer_core_out = integrate_layer_spec<il_core_out>("hidden:integrate_layer/core/out",
    layer_state({4.0312350000000001e+27, 328488786.38213545, 1528717715597.9739, 453.8486892013189, 1.3740925921172573e+23, 11.854386370046567, 4.7777599999999999e+27, layer_Mtot}),
    {layer_state({4.3e27, 311095235.94356924, 1774859952816.498, 472.83635345026318, 3.2379523599452289e+25, 12.188245359692344, 4.4e27, layer_Mtot})}, {});
// inside-out core: a segment (V1), and the whole core from the central ball (V2/V3; 1200 steps)
inline const auto integrate_layer_core_in = integrate_layer_spec<il_core_in>("hidden:integrate_layer/core/in",
    layer_state({3e+26, 170489731.48810592, 3628549463375.0361, 579.94060053255907, 7.2531501695573342e+24, 14.159045384584212, 4.0e+26, layer_Mtot}),
    {},
    {layer_state({1e14, 11705.053506211831, 4494394793979.0498, 616.74608539221947, 2.5e13, 14.886451291215568, 1.1944400000000001e+27, layer_Mtot})});
}  // namespace hidden
