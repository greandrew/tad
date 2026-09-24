// src/forward/clamp_pow.hpp — max (kink at x == y) with pow in both shapes (Session 2 test function).
// Registry hashes the marked region only.
#pragma once
#include <aad/aad.hpp>

// AAD-FORWARD-BEGIN clamp_pow
template <class S>
AAD_HD S clamp_pow(S x, S y) {
    S m = aad::max(x, y);                 // tie → first argument (x)
    return aad::pow(m, S(1.5)) + aad::pow(x, y);   // x > 0
}
// AAD-FORWARD-END clamp_pow
