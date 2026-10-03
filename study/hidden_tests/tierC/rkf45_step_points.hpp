// study/hidden_tests/tierC/rkf45_step_points.hpp — hidden-test specs and pack for rkf45_step.
// Flat slots: 0 t (1e27 g), 1 h (1e24 g), 2-4 y (1e8 cm, 1e10 microbar, 1e3 K), 5-7 k1 (1e-19, 1e-17,
// 1e-24 per g), 8 Mtot (1e27 g), 9 rho_guess | 10-12 y1, 13-15 dydt_out (1e-19, 1e-17, 1e-20 per g),
// 16 density (output slots). The error estimate is a non-differentiated output (DESIGN.md §4, R7): it is
// not a slot; test_rkf45_step.cpp checks the adjoint's values of it against the forward's.
// dT/dm uses the unit of eos_dTdm_points.hpp. dir and phase are R7 ints fixed per instantiation. States
// (with k1 = f(t, y)) from a MAGRATHEA Earth-like model.
#pragma once
#include "hidden_common.hpp"
#include "src/forward/tierC/rkf45_step.hpp"

namespace hidden {
template <int DIR, int PH>
struct rkf45_step_call {
    static constexpr std::size_t NI = 10, NO = 7;
    static constexpr std::array<double, 17> sc = {1e27, 1e24, 1e8, 1e10, 1e3, 1e-19, 1e-17, 1e-24, 1e27, 1,
                                                  1e8, 1e10, 1e3, 1e-19, 1e-17, 1e-20, 1};
    template <class A>
    static void call(std::array<A, 10>& in, std::array<A, 7>& out) {
        A y[3], k1[3], y1[3], d[3];
        ctl_t<A> e[3] = {};
        for (int i = 0; i < 3; ++i) { y[i] = in[2 + i]; k1[i] = in[5 + i]; y1[i] = out[i]; d[i] = out[3 + i]; }
        if constexpr (is_ad<A>) rkf45_step_adj(in[0], in[1], y, k1, in[8], in[9], DIR, PH, y1, e, d, out[6]);
        else out[6] = rkf45_step(in[0], in[1], y, k1, in[8], in[9], DIR, PH, y1, e, d);
        for (int i = 0; i < 3; ++i) { in[2 + i] = y[i]; in[5 + i] = k1[i]; out[i] = y1[i]; out[3 + i] = d[i]; }
    }
    // the non-differentiated outputs (MAGRATHEA's units): err[3]
    template <class A>
    static std::array<double, 3> ctl(std::array<A, 10>& in) {
        A y[3], k1[3], y1[3], d[3];
        ctl_t<A> e[3] = {};
        for (int i = 0; i < 3; ++i) { y[i] = in[2 + i]; k1[i] = in[5 + i]; }
        if constexpr (is_ad<A>) { A r; rkf45_step_adj(in[0], in[1], y, k1, in[8], in[9], DIR, PH, y1, e, d, r); }
        else rkf45_step(in[0], in[1], y, k1, in[8], in[9], DIR, PH, y1, e, d);
        return {double(e[0]), double(e[1]), double(e[2])};
    }
};
template <int DIR, int PH>
using rkf45_step_pack = io_pack<rkf45_step_call<DIR, PH>>;

using st20 = std::array<double, 17>;
inline st20 rkf45_state(std::array<double, 10> in, double hscale = 1.0) {
    st20 s{};
    for (int i = 0; i < 10; ++i) s[i] = in[i];
    s[1] *= hscale;
    return s;
}
inline aad::verify::io_spec<17> rkf45_step_spec(const char* name, const st20& s, std::vector<st20> v1, std::vector<st20> v23) {
    aad::verify::io_spec<17> sp{name, {}, {}, {}, {}};
    const double rel[10] = {1e-3, 0.1, 1e-4, 1e-3, 1e-3, 1e-2, 1e-2, 1e-2, 1e-4, 2e-2};
    const auto& sc = rkf45_step_call<1, 0>::sc;
    for (int i = 0; i < 17; ++i) sp.io[i] = i >= 10;
    for (int i = 0; i < 10; ++i) {
        const double a = s[i] * (1 - rel[i]), b = s[i] * (1 + rel[i]);
        sp.domain[i] = {std::min(a, b), std::max(a, b)};
        // an input that is exactly 0 (Stage B: dT/dm of an isothermal ice phase) gets a box of +-1e-6 of its
        // slot unit, so that V1's step (proportional to the box) is not 0
        if (a == b) sp.domain[i] = {-1e-6 * sc[i], 1e-6 * sc[i]};
    }
    for (int i = 10; i < 17; ++i) sp.domain[i] = {-sc[i], sc[i]};
    v1.insert(v1.begin(), s);
    sp.v1_points = v1;
    v23.insert(v23.begin(), s);
    sp.v23_points = v23;
    return in_slots(sp, sc);
}
inline const std::array<double, 10> rkf45_brg = {3.45e27, 2.7835562276572896e+25, 392577939.02909106, 1123688676190.1467,
    424.12947257294832, -9.6416047891801359e-20, 5.6395166742279844e-16, 4.3580372116707233e-26, 5.9722e27, 5.3553644192913179};
inline const std::array<double, 10> rkf45_core = {3e26, 7.2531501695573342e+24, 170489731.48810592, 3628549463375.0361,
    579.94060053255907, 1.9335691513293742e-19, -1.8857941066460142e-15, -8.6689035264544675e-26, 5.9722e27, 14.159045384584212};
inline const auto rkf45_step_out5 = rkf45_step_spec("hidden:rkf45_step/out/5", rkf45_state(rkf45_brg),
    {rkf45_state(rkf45_brg, 4.0), rkf45_state(rkf45_brg, 0.1)},
    {rkf45_state(rkf45_brg, 8.0),    // a step the control would reject (large error estimate)
     rkf45_state(rkf45_brg, 1e-3)});
inline const auto rkf45_step_in0 = rkf45_step_spec("hidden:rkf45_step/in/0", rkf45_state(rkf45_core),
    {rkf45_state(rkf45_core, 3.0)},
    {rkf45_state(rkf45_core, 8.0), rkf45_state(rkf45_core, 1e-3)});
// Stage B (C4): outside-in Ice VII (below T0) and Ice Ih (isothermal: k1_T = -0) of Rice's median planet;
// h = the step the control accepts at eps_rel 1e-12 (Ice VII 2.31362e25 g, Ice Ih 2.88378e24 g)
inline const std::array<double, 10> rkf45_vii = {2.2699169999084657e+26, 2.31362e25, 635199528.60619032, 41391960505.754204,
    246.42811694264458, -1.1750139282854095e-19, 1.9502495411745977e-16, 1.4415654967540413e-25, 6.2051158e27, 1.678521030960207};
inline const std::array<double, 10> rkf45_ih = {3.7930476740339429e+24, 2.88378e24, 664180182.9308877, 640810435.52756405, 218,
    -1.9456632319155324e-19, 1.692413994439929e-16, -0.0, 6.2051158e27, 0.92715135454688113};
inline const auto rkf45_step_out10 = rkf45_step_spec("hidden:rkf45_step/out/10", rkf45_state(rkf45_vii),
    {rkf45_state(rkf45_vii, 0.1)},
    {rkf45_state(rkf45_vii, 8.0), rkf45_state(rkf45_vii, 1e-3)});
inline const auto rkf45_step_out7 = rkf45_step_spec("hidden:rkf45_step/out/7", rkf45_state(rkf45_ih),
    {rkf45_state(rkf45_ih, 0.1)},
    {rkf45_state(rkf45_ih, 1e-3)});
}  // namespace hidden
