// src/forward/rational.hpp — rational function with a branch on sign (Session 1 test function). Registry hashes the marked region only.
#pragma once
#include <aad/aad.hpp>

// AAD-FORWARD-BEGIN rational
template <class S>
AAD_HD S rational(S x, S y) {
    if (x > S(0)) {
        return (x * y + S(1)) / (x + S(2));
    } else {
        return (x - y) / (S(1) + y * y);
    }
}
// AAD-FORWARD-END rational
