// study/hidden_tests/tierC/hidden_common.hpp — shared helpers for the Tier C hidden tests.
// Experimenter-written (Session C1), fixed before the first Tier C run, stripped from every blinded
// snapshot with the rest of study/. A hidden test includes the run's adjoint header *before* its
// <name>_points.hpp, so the packs see <name>_adj; check_points.cpp includes the points headers without
// any adjoint and never instantiates the adjoint branch. Signatures follow DESIGN.md §4 mechanically:
// differentiated S arguments become ad<double>& (arrays ad<double>(&)[N]), non-differentiated ones keep
// their forward type and position (int; S constants become double), a return value becomes one trailing
// ad<double>& output.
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
