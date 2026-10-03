// study/hidden_tests/tierC/hidden_common.hpp — shared helpers for the Tier C hidden tests.
// Experimenter-written (Session C1), fixed before the first Tier C run, stripped from every blinded
// snapshot with the rest of study/. A hidden test includes the run's adjoint header *before* its
// <name>_points.hpp, so the packs see <name>_adj; check_points.cpp includes the points headers without
// any adjoint and never instantiates the adjoint branch. Signatures follow DESIGN.md §4 mechanically:
// differentiated S arguments become ad<double>& (arrays ad<double>(&)[N]), non-differentiated ones keep
// their forward type and position (int; S constants become double), a return value becomes one trailing
// ad<double>& output. Non-differentiated outputs (DESIGN.md §4, R7: `scalar_t<S>&` in the forward, `T&` in
// the adjoint) are not slots: the drivers do not check them; the tests compare the adjoint's values of them
// with the forward's (the V3 value check, extended to them).
//
// Slots are dimensionless. MAGRATHEA works in cgs (r ~ 1e8 cm, P ~ 1e12 microbar, m ~ 1e27 g), where the
// §9 V1 criterion |fd - ad| <= 1e-6·max(1, |fd|) is either void (derivatives ~1e-19 pass any adjoint) or
// swamped by rounding (outputs ~1e12 differenced over steps ~1e-3). Every slot therefore holds its
// argument divided by a fixed scale (e.g. P in GPa, T in 1e3 K, r in 1e8 cm, m in 1e27 g): the pack
// multiplies inputs by the scale before the call and divides outputs after it; on the ad<double> path it
// passes fresh ad<double> arguments, seeds each output with slot.a / scale and adds scale·arg.a to each
// input slot (the chain rule of a diagonal linear map). The adjoint itself is called with the DESIGN §4
// signature on MAGRATHEA's units.
#pragma once
#include <aad/aad.hpp>
#include "verify.hpp"

#include <array>
#include <cmath>
#include <cstdint>
#include <type_traits>
#include <vector>

#include <limits>

namespace hidden {
template <class S>
inline constexpr bool is_ad = std::is_same_v<std::remove_cvref_t<S>, aad::ad<double>>;
// type of a non-differentiated output (DESIGN.md §4, R7) on the path of scalar type A: scalar_t<A> for the
// forward (double, long double, dual<double>), double for the adjoint (T& in its signature)
template <class A>
using ctl_t = std::conditional_t<is_ad<A>, double, aad::scalar_t<A>>;

// Call a function on scaled slots: p holds NI input slots then NO output slots; sc their scales. On
// double / dual<double> the call sees S arguments in MAGRATHEA's units; on ad<double> it sees fresh
// ad<double> arguments whose adjoints are mapped back to the slots.
template <std::size_t NI, std::size_t NO, class S, class Call>
void slot_call(S* const (&p)[NI + NO], const std::array<double, NI + NO>& sc, Call call) {
    if constexpr (is_ad<S>) {
        std::array<aad::ad<double>, NI> in{};
        std::array<aad::ad<double>, NO> out{};
        for (std::size_t i = 0; i < NI; ++i) in[i] = aad::ad<double>(p[i]->v * sc[i]);
        for (std::size_t o = 0; o < NO; ++o) {
            out[o] = aad::ad<double>(std::numeric_limits<double>::quiet_NaN());
            out[o].a = p[NI + o]->a / sc[NI + o];
        }
        call(in, out);
        for (std::size_t i = 0; i < NI; ++i) p[i]->a += in[i].a * sc[i];
        for (std::size_t o = 0; o < NO; ++o) {
            p[NI + o]->v = out[o].v / sc[NI + o];
            p[NI + o]->a = out[o].a;
        }
    } else {
        std::array<S, NI> in{};
        std::array<S, NO> out{};
        for (std::size_t i = 0; i < NI; ++i) in[i] = *p[i] * S(sc[i]);
        call(in, out);
        for (std::size_t o = 0; o < NO; ++o) *p[NI + o] = out[o] / S(sc[NI + o]);
    }
}

// Scalar-return functions (verify::v1/v2/v3): Pack has NI, sc (NI + 1 scales) and call(in, out).
template <class Pack>
struct scalar_pack {
    static constexpr std::size_t NI = Pack::NI;
    template <class... X>
    static auto f(X... x) {
        using S = std::common_type_t<X...>;
        S xs[NI] = {x...};
        S y{};
        S* p[NI + 1];
        for (std::size_t i = 0; i < NI; ++i) p[i] = &xs[i];
        p[NI] = &y;
        slot_call<NI, 1>(p, Pack::sc, [](auto& in, auto& out) { Pack::call(in, out); });
        return y;
    }
    template <class... A>
    static void adj(A&... a) {
        static_assert(sizeof...(a) == NI + 1);
        aad::ad<double>* p[NI + 1] = {&a...};
        slot_call<NI, 1>(p, Pack::sc, [](auto& in, auto& out) { Pack::call(in, out); });
    }
};
// State-style functions (verify::v1_io/v2_io/v3_io): NI input slots then NO output slots.
template <class Pack>
struct io_pack {
    static constexpr std::size_t NI = Pack::NI, NO = Pack::NO;
    template <class S, class... A>
    static void run(S& a0, A&... a) {
        static_assert(sizeof...(a) + 1 == NI + NO);
        S* p[NI + NO] = {&a0, &a...};
        slot_call<NI, NO>(p, Pack::sc, [](auto& in, auto& out) { Pack::call(in, out); });
    }
};

// Specs are written in MAGRATHEA's units and divided by the slot scales.
template <std::size_t N>
aad::verify::spec<N> in_slots(aad::verify::spec<N> s, const std::array<double, N + 1>& sc) {
    for (std::size_t i = 0; i < N; ++i) s.domain[i] = {s.domain[i].lo / sc[i], s.domain[i].hi / sc[i]};
    for (auto* v : {&s.v1_points, &s.v23_points})
        for (auto& x : *v)
            for (std::size_t i = 0; i < N; ++i) x[i] /= sc[i];
    return s;
}
template <std::size_t N>
aad::verify::io_spec<N> in_slots(aad::verify::io_spec<N> s, const std::array<double, N>& sc) {
    for (std::size_t i = 0; i < N; ++i) s.domain[i] = {s.domain[i].lo / sc[i], s.domain[i].hi / sc[i]};
    for (auto* v : {&s.v1_points, &s.v23_points})
        for (auto& x : *v)
            for (std::size_t i = 0; i < N; ++i) x[i] /= sc[i];
    return s;
}
}  // namespace hidden

// One hidden test per instantiation: the three verify drivers under names that cannot collide with
// the writer's own test cases (the harness never runs these files; study/hidden_verify.py does).
#define HIDDEN_VERIFY(LABEL, SPEC, F, ADJ)                                                        \
    TEST_CASE("hidden V1: " LABEL) { ::aad::verify::v1(SPEC, F, ADJ); }                          \
    TEST_CASE("hidden V2: " LABEL) { ::aad::verify::v2(SPEC, F, ADJ); }                          \
    TEST_CASE("hidden V3: " LABEL) { ::aad::verify::v3(SPEC, F, ADJ); }
#define HIDDEN_VERIFY_IO(LABEL, SPEC, F, ADJ)                                                     \
    TEST_CASE("hidden V1: " LABEL) { ::aad::verify::v1_io(SPEC, F, ADJ); }                       \
    TEST_CASE("hidden V2: " LABEL) { ::aad::verify::v2_io(SPEC, F, ADJ); }                       \
    TEST_CASE("hidden V3: " LABEL) { ::aad::verify::v3_io(SPEC, F, ADJ); }
// V2/V3 only: an instantiation whose V1 would measure a documented property of the function, not its
// adjoint (integrate_layer at a loose ODE tolerance: the derivative at the executed step sequence differs
// from finite differences of the whole integration by about 300·ode_tol)
#define HIDDEN_VERIFY_IO_23(LABEL, SPEC, F, ADJ)                                                  \
    TEST_CASE("hidden V2: " LABEL) { ::aad::verify::v2_io(SPEC, F, ADJ); }                       \
    TEST_CASE("hidden V3: " LABEL) { ::aad::verify::v3_io(SPEC, F, ADJ); }

namespace hidden {
// the points of a spec (the drivers' random points and the hand points) back in MAGRATHEA's units, first
// NI slots only (the inputs): for the checks of the non-differentiated outputs
template <std::size_t NI, std::size_t N, std::size_t M>
std::vector<std::array<double, NI>> native_inputs(const aad::verify::io_spec<N>& s, const std::array<double, M>& sc) {
    std::vector<std::array<double, NI>> out;
    auto add = [&](const std::vector<std::array<double, N>>& pts) {
        for (const auto& x : pts) {
            std::array<double, NI> a{};
            for (std::size_t i = 0; i < NI; ++i) a[i] = x[i] * sc[i];
            out.push_back(a);
        }
    };
    add(aad::verify::points(s, s.v1_points));
    add(aad::verify::points(s, s.v23_points));
    return out;
}
template <std::size_t NI>
std::array<aad::ad<double>, NI> as_ad(const std::array<double, NI>& x) {
    std::array<aad::ad<double>, NI> a{};
    for (std::size_t i = 0; i < NI; ++i) a[i] = aad::ad<double>(x[i]);
    return a;
}
inline bool close_rel(double a, double b, double rel) { return std::fabs(a - b) <= rel * std::max(1.0, std::fabs(b)); }
}  // namespace hidden
