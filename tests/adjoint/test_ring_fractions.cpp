// tests/adjoint/test_ring_fractions.cpp — V1/V2/V3 for ring_fractions (drivers and tolerances in verify.hpp).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <aad/aad.hpp>
#include "verify.hpp"
#include "src/forward/ring_fractions.hpp"
#include "src/adjoint/ring_fractions_adj.hpp"

#include <type_traits>

// ring_fractions(spin0, spin1, spin2, vmax, fraction, frac[ring_count]) from L-Galaxies-AD
// (ModelCoolGasOntoGalaxy fractionRings loop, GalaxyUtil get_initial_disk_radius, RingManager radii):
// five pure inputs and one fixed-size array output of ring_count = 12 slots. The `_io` drivers take a
// flat argument list, so the array is flattened: arguments 0-4 are the inputs, 5-16 the output slots
// (io mask true); the lambdas below pack them into a C array for the call and unpack afterwards.
// The output slots are written once and never read, so their pre-state is ignored by the function
// (domain [0, 1] is arbitrary) and their adjoint on exit is 0 whatever the seed.
// Smooth on the whole domain: no branches, no kinks; sqrt(|spin|^2) > 0 since every component is
// >= 0.3; rd = |spin| / (2 vmax) lies in [8.7e-4, 1.3e-2] so u = ring_radius(i) / rd stays in [1.5e-3, 47],
// far from exp overflow, and ringtot = 1 - tail(u_11) > 0 (tail(u) < 1 for u > 0).
// Hand-chosen points (spin0, spin1, spin2, vmax, fraction, then 12 ignored slots) cover the two disc-size
// extremes of the domain (smallest rd: spin 0.3 each, vmax 300; largest rd: spin 1.5 each, vmax 100)
// and an interior point; all three serve as V1 and V2/V3 points.
static const aad::verify::io_spec<5 + ring_count> ring_fractions_spec{
    "ring_fractions",
    {false, false, false, false, false,
     true, true, true, true, true, true, true, true, true, true, true, true},
    {{0.3, 1.5}, {0.3, 1.5}, {0.3, 1.5}, {100.0, 300.0}, {0.1, 1.0},
     {0.0, 1.0}, {0.0, 1.0}, {0.0, 1.0}, {0.0, 1.0}, {0.0, 1.0}, {0.0, 1.0},
     {0.0, 1.0}, {0.0, 1.0}, {0.0, 1.0}, {0.0, 1.0}, {0.0, 1.0}, {0.0, 1.0}},
    {   // V1 extra points
        {0.3, 0.3, 0.3, 300.0, 0.5, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},   // smallest disc
        {1.5, 1.5, 1.5, 100.0, 1.0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},   // largest disc
        {0.8, 0.5, 1.2, 200.0, 0.3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},   // interior
    },
    {   // V2/V3 extra points
        {0.3, 0.3, 0.3, 300.0, 0.5, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},   // smallest disc
        {1.5, 1.5, 1.5, 100.0, 1.0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},   // largest disc
        {0.8, 0.5, 1.2, 200.0, 0.3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},   // interior
    },
};

// Forward on double / dual<double>: pack the 12 flat slots into the array parameter, call, unpack.
static constexpr auto ring_fractions_flat = [](auto& s0, auto& s1, auto& s2, auto& vm, auto& fr, auto&... f) {
    static_assert(sizeof...(f) == ring_count);
    using S = std::remove_reference_t<decltype(s0)>;
    S a[ring_count] = {f...};
    ring_fractions(s0, s1, s2, vm, fr, a);
    int i = 0;
    ((f = a[i++]), ...);
};

// Adjoint: the same packing on ad<double> (struct copies carry .v and .a both ways; test code only).
static constexpr auto ring_fractions_adj_flat = [](aad::ad<double>& s0, aad::ad<double>& s1, aad::ad<double>& s2,
                                                   aad::ad<double>& vm, aad::ad<double>& fr, auto&... f) {
    static_assert(sizeof...(f) == ring_count);
    static_assert((std::is_same_v<std::remove_reference_t<decltype(f)>, aad::ad<double>> && ...));
    aad::ad<double> a[ring_count];
    int i = 0;
    ((a[i++] = f), ...);
    ring_fractions_adj(s0, s1, s2, vm, fr, a);
    i = 0;
    ((f = a[i++]), ...);
};

TEST_CASE("V1 finite difference: ring_fractions") {
    ::aad::verify::v1_io(ring_fractions_spec, ring_fractions_flat, ring_fractions_adj_flat);
}
TEST_CASE("V2 dot-product: ring_fractions") {
    ::aad::verify::v2_io(ring_fractions_spec, ring_fractions_flat, ring_fractions_adj_flat);
}
TEST_CASE("V3 contract: ring_fractions") {
    ::aad::verify::v3_io(ring_fractions_spec, ring_fractions_flat, ring_fractions_adj_flat);
}
