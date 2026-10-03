// study/hidden_tests/tierC/evolve_step_points.hpp — hidden-test specs and pack for evolve_step.
// Flat slots: 0 t0 (1e27 g), 1-3 y0 (1e8 cm, 1e10 microbar, 1e3 K), 4 h (1e24 g), 5 t1 (1e27 g), 6-8 dydt_in
// (1e-19, 1e-17, 1e-24 per g), 9 rho_guess, 10 Mtot (1e27 g) | 11-13 y, 14-16 dydt_out (dT/dm in 1e-20 K/g,
// see eos_dTdm_points.hpp), 17 t (1e27 g), 18 density (output slots).
// The suggested next step h_next and status are non-differentiated outputs (DESIGN.md §4, R7): not slots;
// test_evolve_step.cpp checks the adjoint's values of them against the forward's. The step-size control
// is not differentiated (C2): a retried step length is a value, so a rejected attempt leaves no noisy
// tangent, and V2/V3 points include an 8x step with rejections and retries ("retry"). V1 points avoid
// them: the retried length jumps where the control's rounding-dominated decision changes. V1 points
// (and the random box, h in [0.85, 1] of the
// point's h) take steps short enough that the first attempt is accepted at x ± h. With a reused start
// derivative the V1 perturbation of dydt_in (6e-6 relative) is itself a first-order error of the step
// (~0.02·6e-6·Δy): those instantiations use eps_rel = 1e-8 and steps with Δy/y ≈ 1e-3, where that error
// stays far below the tolerance and rounding stays far below the differences. reuse, eps_rel, dir, phase are R7 and fixed per
// instantiation; status is an int output kept in place (DESIGN §4), 0 (accepted) at every point here.
// States (dydt_in = f(t0, y0)) from a MAGRATHEA Earth-like model. GSL_FAILURE and GSL_EBADFUNC are not
// V2/V3 points of this pack: the latter's dydt_out is not finite, the former is not reached at physical states.
// Stage B (C4): Ice VII and Ice Ih of Rice's median planet, and GSL_EBADFUNC through a separate pack
// (evolve_step_bad_call) whose output slots leave out dydt_out, so its seed stays 0 while the discarded
// attempt carries NaN (a stage past the surface, P < 0, density NaN): the non-finite path C2's hidden tests
// never reached.
#pragma once
#include "hidden_common.hpp"
#include "src/forward/tierC/evolve_step.hpp"

namespace hidden {
template <int REUSE, double EPS, int DIR, int PH>
struct evolve_step_call {
    static constexpr std::size_t NI = 11, NO = 8;
    static constexpr std::array<double, 19> sc = {1e27, 1e8, 1e10, 1e3, 1e24, 1e27, 1e-19, 1e-17, 1e-24, 1, 1e27,
                                                  1e8, 1e10, 1e3, 1e-19, 1e-17, 1e-20, 1e27, 1};
    template <class A>
    static void call(std::array<A, 11>& in, std::array<A, 8>& out) {
        std::array<double, 2> c{};
        run(in, out, c);
    }
    // c = (h_next, status): the non-differentiated outputs, MAGRATHEA's units
    template <class A>
    static void run(std::array<A, 11>& in, std::array<A, 8>& out, std::array<double, 2>& c) {
        A y0[3], din[3], y[3], dout[3];
        for (int i = 0; i < 3; ++i) { y0[i] = in[1 + i]; din[i] = in[6 + i]; y[i] = out[i]; dout[i] = out[3 + i]; }
        ctl_t<A> hn{};
        int status = -1;
        if constexpr (is_ad<A>) evolve_step_adj(in[0], y0, in[4], in[5], din, REUSE, in[9], in[10], EPS, DIR, PH, y, dout, out[6], hn, status, out[7]);
        else out[7] = evolve_step(in[0], y0, in[4], in[5], din, REUSE, in[9], in[10], A(EPS), DIR, PH, y, dout, out[6], hn, status);
        CHECK(status == 0);
        for (int i = 0; i < 3; ++i) { in[1 + i] = y0[i]; in[6 + i] = din[i]; out[i] = y[i]; out[3 + i] = dout[i]; }
        c = {double(hn), double(status)};
    }
};
template <int REUSE, double EPS, int DIR, int PH>
using evolve_step_pack = io_pack<evolve_step_call<REUSE, EPS, DIR, PH>>;

using st20e = std::array<double, 19>;
// state: t0, r, P, T, h, k1[3], rho, Mtot; the interval end t1 = t0 + span·h
inline st20e evolve_state(const std::array<double, 10>& s, double hscale, double span) {
    st20e x{};
    x[0] = s[0];
    for (int i = 0; i < 3; ++i) { x[1 + i] = s[1 + i]; x[6 + i] = s[5 + i]; }
    x[4] = s[4] * hscale;
    x[5] = s[0] + span * s[4];
    x[9] = s[8];
    x[10] = s[9];
    return x;
}
inline aad::verify::io_spec<19> evolve_step_spec(const char* name, const st20e& s, std::vector<st20e> v1, std::vector<st20e> v23) {
    aad::verify::io_spec<19> sp{name, {}, {}, {}, {}};
    const double rel[11] = {1e-3, 1e-4, 1e-3, 1e-3, 0, 1e-3, 1e-6, 1e-6, 1e-6, 2e-2, 1e-4};   // dydt_in: see above
    const auto& sc = evolve_step_call<0, 1e-12, 1, 0>::sc;
    for (int i = 0; i < 19; ++i) sp.io[i] = i >= 11;
    for (int i = 0; i < 11; ++i) {
        const double a = s[i] * (1 - rel[i]), b = s[i] * (1 + rel[i]);
        sp.domain[i] = {std::min(a, b), std::max(a, b)};
        // an input that is exactly 0 (Stage B: dT/dm of an isothermal ice phase): a box of +-1e-6 slot units
        if (a == b && i != 4) sp.domain[i] = {-1e-6 * sc[i], 1e-6 * sc[i]};
    }
    sp.domain[4] = {0.85 * s[4], s[4]};
    for (int i = 11; i < 19; ++i) sp.domain[i] = {-sc[i], sc[i]};
    v1.insert(v1.begin(), s);
    sp.v1_points = v1;
    v23.insert(v23.begin(), s);
    sp.v23_points = v23;
    return in_slots(sp, sc);
}
// t0, r, P, T, h, k1[3], rho, Mtot
inline const std::array<double, 10> evolve_brg = {3.45e27, 392577939.02909106, 1123688676190.1467, 424.12947257294832,
    2.7835562276572896e+25, -9.6416047891801359e-20, 5.6395166742279844e-16, 4.3580372116707233e-26, 5.3553644192913179, 5.9722e27};
inline const std::array<double, 10> evolve_core = {3e26, 170489731.48810592, 3628549463375.0361, 579.94060053255907,
    7.2531501695573342e+24, 1.9335691513293742e-19, -1.8857941066460142e-15, -8.6689035264544675e-26, 14.159045384584212, 5.9722e27};
inline const std::array<double, 10> evolve_fo = {4.4999999999999998e+26, 599226680.18992662, 96970953381.168259, 320.20779700462549,
    3.2106947856296093e+25, -6.4413349795898967e-20, 2.2746442890982943e-16, 3.9873302047779969e-26, 3.440582430532745, 5.9722e27};
// start derivative computed (reuse = 0), eps_rel 1e-12, outside-in, Brg
inline const auto evolve_step_r0 = evolve_step_spec("hidden:evolve_step/reuse0", evolve_state(evolve_brg, 0.55, 20),
    {evolve_state(evolve_brg, 0.55, 0.3),     // final step clipped to t1, 45 % clear of the clip
     evolve_state(evolve_brg, 0.2, 20)},
    {evolve_state(evolve_brg, 1, 1.0),        // t1 = t0 + h: on the clip test (h > t1 - t0 is decided by rounding)
     evolve_state(evolve_brg, 1, 20),         // the suggested step
     evolve_state(evolve_brg, 1, 0.6),        // final step
     evolve_state(evolve_brg, 8, 20)});       // retry: 8x the suggested step
// start derivative reused (reuse = 1), eps_rel 1e-8, inside-out, Fe hcp
inline const auto evolve_step_r1 = evolve_step_spec("hidden:evolve_step/reuse1", evolve_state(evolve_core, 0.3, 20),
    {evolve_state(evolve_core, 0.3, 0.18)},      // final step clipped, 40 % clear of the clip
    {evolve_state(evolve_core, 1, 20),           // the suggested step (for 1e-12)
     evolve_state(evolve_core, 0.3, 0.3)});      // on the clip test
// reused, eps_rel 1e-8, outside-in, Fo
inline const auto evolve_step_fo = evolve_step_spec("hidden:evolve_step/fo", evolve_state(evolve_fo, 0.013, 20),
    {evolve_state(evolve_fo, 0.013, 0.008)},
    {evolve_state(evolve_fo, 1, 20), evolve_state(evolve_fo, 0.013, 0.013), evolve_state(evolve_fo, 0.2, 20),
     evolve_state(evolve_fo, 8, 20)});       // retry: 8x the suggested step (for 1e-12)
// Stage B (C4): outside-in Ice VII (below T0) and Ice Ih of Rice's median planet (M_tot 6.2051158e27 g);
// h = the step the control accepts at eps_rel 1e-12 (Ice VII 2.31362e25 g, Ice Ih 2.88378e24 g)
inline const std::array<double, 10> evolve_vii = {2.2699169999084657e+26, 635199528.60619032, 41391960505.754204, 246.42811694264458,
    2.31362e25, -1.1750139282854095e-19, 1.9502495411745977e-16, 1.4415654967540413e-25, 1.678521030960207, 6.2051158e27};
inline const std::array<double, 10> evolve_ih = {3.7930476740339429e+24, 664180182.9308877, 640810435.52756405, 218,
    2.88378e24, -1.9456632319155324e-19, 1.692413994439929e-16, -0.0, 0.92715135454688113, 6.2051158e27};
// computed start derivative, eps_rel 1e-12, outside-in, Ice VII
inline const auto evolve_step_vii = evolve_step_spec("hidden:evolve_step/vii", evolve_state(evolve_vii, 0.5, 20),
    {evolve_state(evolve_vii, 0.5, 0.3)},     // final step clipped, 40 % clear of the clip
    {evolve_state(evolve_vii, 1, 20),         // the suggested step
     evolve_state(evolve_vii, 1, 1.0),        // on the clip test
     evolve_state(evolve_vii, 8, 20)});       // retry: 8x the accepted step
// reused start derivative, eps_rel 1e-8, outside-in, Ice Ih (Delta y / y ~ 1e-3)
inline const auto evolve_step_ih = evolve_step_spec("hidden:evolve_step/ih", evolve_state(evolve_ih, 0.0013, 20),
    {evolve_state(evolve_ih, 0.0013, 0.6)},
    {evolve_state(evolve_ih, 0.0013, 0.0013), evolve_state(evolve_ih, 0.01, 20)});

// GSL_EBADFUNC: flat slots 0-10 as above | 11-13 y (= y0), 14 t (= t0), 15 density (the last finite guess).
template <int REUSE, double EPS, int DIR, int PH>
struct evolve_step_bad_call {
    static constexpr std::size_t NI = 11, NO = 5;
    static constexpr std::array<double, 16> sc = {1e27, 1e8, 1e10, 1e3, 1e24, 1e27, 1e-19, 1e-17, 1e-24, 1, 1e27,
                                                  1e8, 1e10, 1e3, 1e27, 1};
    template <class A>
    static void call(std::array<A, 11>& in, std::array<A, 5>& out) {
        A y0[3], din[3], y[3], dout[3] = {};   // dout: not a slot (NaN on this path), seed 0
        for (int i = 0; i < 3; ++i) { y0[i] = in[1 + i]; din[i] = in[6 + i]; y[i] = out[i]; }
        ctl_t<A> hn{};
        int status = -1;
        if constexpr (is_ad<A>) evolve_step_adj(in[0], y0, in[4], in[5], din, REUSE, in[9], in[10], EPS, DIR, PH, y, dout, out[3], hn, status, out[4]);
        else out[4] = evolve_step(in[0], y0, in[4], in[5], din, REUSE, in[9], in[10], A(EPS), DIR, PH, y, dout, out[3], hn, status);
        CHECK(status == 2);   // the path under test was taken
        for (int i = 0; i < 3; ++i) { in[1 + i] = y0[i]; in[6 + i] = din[i]; out[i] = y[i]; }
    }
};
template <int REUSE, double EPS, int DIR, int PH>
using evolve_step_bad_pack = io_pack<evolve_step_bad_call<REUSE, EPS, DIR, PH>>;
// inside-out Ice Ih at 0.064 GPa, reused start derivative, a step of 6.8e24-8e24 g toward an interval end 6.4e25 g
// past the step start (beyond the surface at 3.79e24 g): a stage reaches P < 0
inline const auto evolve_step_bad = [] {
    const std::array<double, 10> s = {6.201322752325966e+27, 664180182.9308877, 640810435.52756405, 218, 8e24,
                                      1.9456632319155324e-19, -1.692413994439929e-16, 0.0, 0.92715135454688113, 6.2051158e27};
    const st20e x = evolve_state(s, 1, 8);
    aad::verify::io_spec<16> sp{"hidden:evolve_step/ebadfunc", {}, {}, {}, {}};
    const double rel[11] = {1e-3, 1e-4, 1e-3, 1e-3, 0, 1e-3, 1e-6, 1e-6, 1e-6, 2e-2, 1e-4};
    const auto& sc = evolve_step_bad_call<1, 1e-12, 1, 7>::sc;
    std::array<double, 16> b{};
    for (int i = 0; i < 11; ++i) b[i] = x[i];
    for (int i = 0; i < 16; ++i) sp.io[i] = i >= 11;
    for (int i = 0; i < 11; ++i) {
        const double lo = b[i] * (1 - rel[i]), hi = b[i] * (1 + rel[i]);
        sp.domain[i] = {std::min(lo, hi), std::max(lo, hi)};
        if (lo == hi && i != 4) sp.domain[i] = {-1e-6 * sc[i], 1e-6 * sc[i]};
    }
    sp.domain[4] = {0.85 * b[4], b[4]};
    for (int i = 11; i < 16; ++i) sp.domain[i] = {-sc[i], sc[i]};
    sp.v1_points = {b};
    auto b2 = b;
    b2[4] = 4e24;   // the shortest step on this path (two stages NaN)
    sp.v23_points = {b, b2};
    return in_slots(sp, sc);
}();
}  // namespace hidden
