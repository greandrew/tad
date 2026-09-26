// study/hidden_tests/tierC/eos_density_points.hpp — hidden-test specs for eos_density, one per phase.
// Slots: P (GPa), T (1e3 K), rho_guess (g/cm^3, differentiated) | rho (g/cm^3); the phase id is an R7 int.
// The Newton cap 100 is a constant of the function and a non-converged solve returns NaN, so there is
// no "cap reached" V2/V3 point (V2/V3 need finite values) and no smaller instantiation.
#pragma once
#include "hidden_common.hpp"
#include "src/forward/tierC/eos_density.hpp"

namespace hidden {
template <int PH>
struct eos_density_call {
    static constexpr std::size_t NI = 3;
    static constexpr std::array<double, 4> sc = {1e10, 1e3, 1, 1};
    template <class A>
    static void call(std::array<A, 3>& in, std::array<A, 1>& out) {
        if constexpr (is_ad<A>) eos_density_adj(in[0], in[1], in[2], PH, out[0]);
        else out[0] = eos_density(in[0], in[1], in[2], PH);
    }
};
template <int PH>
using eos_density_pack = scalar_pack<eos_density_call<PH>>;

// points in MAGRATHEA's units: P (microbar), T (K), guess
inline aad::verify::spec<3> eos_density_spec(const char* name, std::array<double, 2> P, std::array<double, 2> g,
                                              std::vector<std::array<double, 3>> v1, std::vector<std::array<double, 3>> v23) {
    return in_slots(aad::verify::spec<3>{name, {{P[0], P[1]}, {300, 3000}, {g[0], g[1]}}, v1, v23}, eos_density_call<0>::sc);
}
// solutions rho* at the V2/V3 states (from the forward): Fe hcp 14.159045384584212 at (3.6285e12, 579.94),
// Fo 3.440582430532745 at (9.6971e10, 320.21), Brg 5.3553644192913179 at (1.1237e12, 424.13),
// PPv 5.7133869804625332 at (1.5287e12, 453.85)
inline const auto eos_density_0 = eos_density_spec("hidden:eos_density/0", {1.5e12, 4.5e12}, {10, 16},
    {{3.0e12, 600, 13.5}, {1.8e12, 2500, 12.5}, {4.2e12, 1200, 15.2}},
    {{3628549463375.0361, 579.94060053255907, 14.159045384584212},        // guess = solution: one iteration
     {3628549463375.0361, 579.94060053255907, 0.8 * 14.159045384584212},  // first steps clamped to +5 %
     {3628549463375.0361, 579.94060053255907, -1.0},                      // reset: MAGRATHEA's "no guess"
     {3628549463375.0361, 579.94060053255907, 3.0},                       // reset: negative slope at the guess
     {3628549463375.0361, 579.94060053255907, 0.3}});                     // reset: guess below 0.5
inline const auto eos_density_1 = eos_density_spec("hidden:eos_density/1", {1e11, 1e12}, {7.5, 11},
    {{3e11, 2500, 9.0}, {8e11, 4000, 10.5}},
    {{5e5, 2000, 7.0},        // P below the phase minimum (1e-4 GPa): constant residual, zero slope
     {5e11, 3000, -1.0}});
inline const auto eos_density_2 = eos_density_spec("hidden:eos_density/2", {1e8, 1e11}, {3.1, 3.7},
    {{5e10, 400, 3.35}, {2e9, 1500, 3.2}, {9e10, 320, 3.45}},
    {{96970953381.168259, 320.20779700462549, 3.440582430532745},
     {96970953381.168259, 320.20779700462549, 1.25 * 3.440582430532745}, // clamped to -5 %
     {96970953381.168259, 320.20779700462549, 2.0},                       // reset: negative slope
     {1e5, 300, -1.0}});                                                  // the surface
inline const auto eos_density_5 = eos_density_spec("hidden:eos_density/5", {2.4e11, 1.2e12}, {4, 5.6},
    {{5e11, 1200, 4.6}, {1.0e12, 2800, 5.3}, {3e11, 400, 4.2}},
    {{1123688676190.1467, 424.12947257294832, 5.3553644192913179},
     {1123688676190.1467, 424.12947257294832, 0.85 * 5.3553644192913179},
     {1123688676190.1467, 424.12947257294832, -1.0}});
inline const auto eos_density_6 = eos_density_spec("hidden:eos_density/6", {1.1e12, 1.6e12}, {5.2, 6.1},
    {{1.2e12, 800, 5.5}, {1.5e12, 2500, 5.9}},
    {{1528717715597.9739, 453.8486892013189, 5.7133869804625332},
     {1528717715597.9739, 453.8486892013189, 1.2 * 5.7133869804625332},
     {1528717715597.9739, 453.8486892013189, -1.0}});
}  // namespace hidden
