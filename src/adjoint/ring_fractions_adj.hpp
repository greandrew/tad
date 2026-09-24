// src/adjoint/ring_fractions_adj.hpp — adjoint of src/forward/ring_fractions.hpp::ring_fractions (derived via derive-adjoint).
// Array parameter (DESIGN §4): frac[0..ring_count-1] are pure output slots, each written once and never read.
// Composite: the per-ring tails are exponential_tail on values in the forward sweep, exponential_tail_adj mirrored.
// The forward evaluates exponential_tail(ring_radius(i) / rd) twice per ring (ringtot and frac[i] for the last ring,
// frac[i] and frac[i + 1] otherwise); it is a pure function of its value argument, so each distinct tail is one SSA
// local tail[i] whose adjoint collects both uses before the single exponential_tail_adj call (bitwise identical values).
// ring_radius(i) is an AAD_HD constexpr function (not a host array), so the loop index read is valid on device.
#pragma once
#include <aad/aad.hpp>
#include "src/forward/ring_fractions.hpp"          // ring_count (trip count) and ring_radius(i) are R7 constants
#include "src/forward/exponential_tail.hpp"
#include "src/adjoint/exponential_tail_adj.hpp"

template <class T>
AAD_HD void ring_fractions_adj(aad::ad<T>& spin0, aad::ad<T>& spin1, aad::ad<T>& spin2, aad::ad<T>& vmax,
                               aad::ad<T>& fraction, aad::ad<T> (&frac)[ring_count]) {
    // TBR: rd (stmt 1) live; u[i], tail[i] stored per ring (R5); ringtot (stmt 4) live; frac[i] pure output slots, written once and never read (§4 array parameters), no snapshot
    // ARGS: spin0 private; spin1 private; spin2 private; vmax private; fraction private; frac private
    // ---- forward sweep ----
    aad::ad<T> rd = T(3) * aad::sqrt(spin0 * spin0 + spin1 * spin1 + spin2 * spin2) / T(2) / vmax / T(3);
    aad::ad<T> u[ring_count];
    aad::ad<T> tail[ring_count];
    for (int i = 0; i < ring_count; ++i) {
        u[i]    = T(ring_radius(i)) / rd;
        tail[i] = exponential_tail<T>(u[i].v);
    }
    aad::ad<T> ringtot = T(1) - tail[ring_count - 1];
    frac[0] = ((T(1) - tail[0]) / ringtot) * fraction;
    for (int i = 1; i < ring_count; ++i) {
        frac[i] = ((tail[i - 1] - tail[i]) / ringtot) * fraction;
    }
    // ---- reverse sweep ----
    for (int i = ring_count - 1; i >= 1; --i) {
        adj(frac[i]) = ((tail[i - 1] - tail[i]) / ringtot) * fraction;
    }
    adj(frac[0]) = ((T(1) - tail[0]) / ringtot) * fraction;
    adj(ringtot) = T(1) - tail[ring_count - 1];
    for (int i = ring_count - 1; i >= 0; --i) {
        exponential_tail_adj(u[i], tail[i]);
        adj(u[i]) = T(ring_radius(i)) / rd;
    }
    adj(rd) = T(3) * aad::sqrt(spin0 * spin0 + spin1 * spin1 + spin2 * spin2) / T(2) / vmax / T(3);
}
