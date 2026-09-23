// src/forward/ring_fractions.hpp — the fraction of cooling gas deposited in each of the 12 rings of
// an exponential disc, from L-Galaxies-AD include/ModelCoolGasOntoGalaxy.hpp:141-160 (the
// fractionRings loop), with the disc scale length from include/GalaxyUtil.hpp:152-196
// (get_initial_disk_radius, UseHaloSpinParameter branch: 3|spin|/(2 Vmax), then /3) and the ring
// radii of include/RingManager.hpp:51-54 (alpha * beta^(i+1) / gamma). The annulus weight is the
// difference of the two tail terms, as the source insists (not of the cumulative terms).
// Output array: frac[i] is written once per ring (DESIGN §4 array parameters). Registry hashes the
// marked region only.
#pragma once
#include <aad/aad.hpp>
#include "src/forward/exponential_tail.hpp"

// AAD-FORWARD-BEGIN ring_fractions
inline constexpr int ring_count = 12;                                       // RingManager::numRings
// alpha * beta^(i+1) / gamma = 0.00002 * 2^i, i = 0..11 (0.00002, 0.00004, ..., 0.04096). A function,
// not a namespace-scope array: device code cannot read a host constexpr array through a loop index.
AAD_HD constexpr double ring_radius(int i) { return 0.00002 * double(1 << i); }

template <class S>
AAD_HD void ring_fractions(S spin0, S spin1, S spin2, S vmax, S fraction, S (&frac)[ring_count]) {
    S rd = S(3) * aad::sqrt(spin0 * spin0 + spin1 * spin1 + spin2 * spin2) / S(2) / vmax / S(3);
    S ringtot = S(1) - exponential_tail<S>(S(ring_radius(ring_count - 1)) / rd);
    frac[0] = ((S(1) - exponential_tail<S>(S(ring_radius(0)) / rd)) / ringtot) * fraction;
    for (int i = 1; i < ring_count; ++i) {
        frac[i] = ((exponential_tail<S>(S(ring_radius(i - 1)) / rd) - exponential_tail<S>(S(ring_radius(i)) / rd)) / ringtot) * fraction;
    }
}
// AAD-FORWARD-END ring_fractions
